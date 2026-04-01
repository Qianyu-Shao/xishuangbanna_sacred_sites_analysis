library(sf)
library(car)
library(MuMIn)
library(dplyr)
library(ggplot2)
library(car)
library(spatialreg)
library(Matrix)
library(spatialprobit)
library(spdep)
library(VGAM)
library(spmoran)



#看民族属性
#加入橡胶地面积
#看2002-2010 去掉保护地 如无经济数据 不用去na




# 变量预处理
model_data <- final_data_v %>%
  mutate(
    # 森林变化率（因变量）
    net_change_rate_02_10 = net_change_rate_02_10,
    net_change_rate_10_18 = net_change_rate_10_18,
    # 经济控制变量：人均收入 (对数转换)
    log_income = log(net_income_adjusted),
    log_popu = log(popu),
    log_agri_land_pp = log(agri_land_pp),
    forest_cover_original_02_10 = forest_cover_original_02_10,
    forest_cover_original_10_18 = forest_cover_original_10_18,
    # 环境控制变量
    elev = avg_elevation,
    precip = avg_annual_precip,
    temp = avg_temp_celsius,
    female_ratio = female_ratio
  ) %>%
  # 剔除含有缺失值的行，确保模型运行
  filter(!is.na(log_income), !is.na(log_popu), !is.na(log_agri_land_pp))



model_data <- model_data %>%
  mutate(has_sacred = ifelse(density_sf > 0, 1, 0))



#########3导出数据
final_df <- st_drop_geometry(final_data_v)
write.csv(final_df, "/Users/shaoyuchen/Desktop/cleaned_sacred_data.csv", row.names = FALSE)





#########村庄是否有圣境不显著 用spatial tobit
#社会经济变量不影响文化存续
nb_md <- poly2nb(model_data, queen = TRUE)

#将邻接关系转化为空间权重矩阵 (Row-standardized: 每行和为1)
lw_md <- nb2listw(nb_md, style = "W", zero.policy = TRUE)

W_matrix <- listw2mat(lw_md)

library(Matrix)
library(spatialprobit)

# 确保 W 主对角线为 0 (这一步通常在 nb2listw 时已经完成，但为了保险手动清零)
diag(W_matrix) <- 0

# 将普通矩阵转换为稀疏矩阵 (CsparseMatrix 格式)
W_sparse <- as(W_matrix, "CsparseMatrix")

# 使用 spatialprobit 包
# 这里的 y 必须是 0 或 1
fit_sar_probit <- sarprobit(has_sacred ~ log_income + log_popu + log_agri_land_pp + elev + precip, 
                            W = W_sparse, 
                            data = model_data, 
                            ndraw = 1000,   # MCMC 抽样次数
                            burn.in = 200)   # 预热期（丢弃前200次）

summary(fit_sar_probit)





##########只保留有圣境的村

sacred_only_data <- model_data %>% filter(has_sacred == 1)

#######变量转换

sacred_only_data$bc_density <- log(sacred_only_data$density_sf)



########### 1. 运行全模型 (注意设置 na.action)
full_model <- lm(bc_density ~ log_income + log_popu + log_agri_land_pp + elev + precip, 
                 data = sacred_only_data, na.action = "na.fail")

# 2. 生成所有组合的模型并计算 AIC
model_set <- dredge(full_model)

# 3. 计算变量重要性 (Importance)
importance_values <- sw(model_set) 
print(importance_values)

# 4. 模型平均 (提取重要性高的变量系数)
model_avg <- model.avg(model_set, subset = delta < 2) # 只看最优秀的几个模型
summary(model_avg)





#检查多重共线性 (VIF)

vif(full_model) # 理想情况下所有变量 VIF < 5




#########SEM


nb <- poly2nb(sacred_only_data, queen = TRUE)

#将邻接关系转化为空间权重矩阵 (Row-standardized: 每行和为1)
lw <- nb2listw(nb, style = "W", zero.policy = TRUE)

#由于剔除了无圣境村落，剩余样本在地理上呈现出 8 个显著的隔离集群，
#这反映了圣境景观在现代景观干扰下的片段化（Fragmentation）特征。

#可改用knn
coords <- st_coordinates(st_centroid(sacred_only_data))
# 确保每个村庄至少有 3-4 个邻居
ids_knn <- knearneigh(coords, k = 4)
nb_knn <- knn2nb(ids_knn)
lw_sub <- nb2listw(nb_knn, style = "W")

#使用Queen的log likelihood和AIC更优

############ 空间误差模型 (SEM)
fit_sem_de <- errorsarlm(bc_density ~ log_income + log_popu + log_agri_land_pp + elev + precip, 
                      data = sacred_only_data,
                      listw = lw, 
                      zero.policy = TRUE)

summary(fit_sem_de)


# 1. 提取 SEM 残差
sem_resid <- residuals(fit_sem_de)
sem_fitted <- fitted(fit_sem_de)

# 2. 画 Q-Q 图 (检查正态性)
qqnorm(sem_resid)
qqline(sem_resid, col = "red")

# 3. 画 残差 vs 拟合值图 (检查线性和异方差)
plot(sem_fitted, sem_resid, 
     xlab = "Fitted Values", ylab = "Residuals",
     main = "Residuals vs Fitted (SEM)")
abline(h = 0, col = "red")




############diversity



#########box-cox转换
m <- powerTransform(sacred_only_data$diversity)
summary(m) # 如果 lambda 接近 0，说明该用 log；如果接近 -1，说明该用倒数

# 应用转换
sacred_only_data$bc_diversity <- bcPower(sacred_only_data$diversity, m$lambda)
hist(sacred_only_data$bc_diversity, main = "Box-Cox 转换后的分布")


fit_sem_di <- errorsarlm(bc_diversity ~ log_income + log_popu + log_agri_land_pp + elev + precip, 
                      data = sacred_only_data,
                      listw = lw, 
                      zero.policy = TRUE)

summary(fit_sem_di)




#######加入female ratio 不显著
female_filtered <- sacred_only_data %>%
  filter(female_ratio >= 0.2) 


nb_f <- poly2nb(female_filtered, queen = TRUE)

# 3. 将邻接关系转化为空间权重矩阵 (Row-standardized: 每行和为1)
lw_f <- nb2listw(nb_f, style = "W", zero.policy = TRUE)

fit_filtered <- errorsarlm(bc_diversity ~ log_income + log_popu + female_ratio + log_agri_land_pp + elev + precip, 
             data = female_filtered,
             listw = lw_f, 
             zero.policy = TRUE)

summary(fit_filtered)



fit_filtered <- errorsarlm(bc_density ~ log_income + log_popu + female_ratio + log_agri_land_pp + elev + precip, 
                           data = female_filtered,
                           listw = lw_f, 
                           zero.policy = TRUE)

summary(fit_filtered)




#######forest cover change


#####是否有圣境，02-10
fit_sem_02_10_h <- errorsarlm(net_change_rate_02_10 ~ has_sacred + forest_cover_original_02_10 + elev + precip, 
                            data = model_data,
                            listw = lw_md, 
                            zero.policy = TRUE)

summary(fit_sem_02_10_h)


#####圣境密度，02-10
fit_sem_02_10 <- errorsarlm(net_change_rate_02_10 ~ bc_density + forest_cover_original_02_10 + elev + precip, 
                         data = sacred_only_data,
                         listw = lw, 
                         zero.policy = TRUE)

summary(fit_sem_02_10 )



#####是否有圣境，10-18

fit_sem_10_18_h <- errorsarlm(net_change_rate_10_18 ~ has_sacred + forest_cover_original_10_18 + elev + precip, 
                              data = model_data,
                              listw = lw_md, 
                              zero.policy = TRUE)

summary(fit_sem_10_18_h)



#####圣境密度，10-18

fit_sem_10_18 <- errorsarlm(net_change_rate_10_18 ~ bc_density + forest_cover_original_10_18 + elev + precip, 
                            data = sacred_only_data,
                            listw = lw, 
                            zero.policy = TRUE)

summary(fit_sem_10_18)






