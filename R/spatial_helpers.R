

library(sf)
library(terra)
library(dplyr)
library(tidyr)

library(ggplot2)
library(ggspatial)
library(scales)

##############count_point_types


count_point_types <- function(poly_sf, points_sf, col_name) {
  # 1. 检查并统一坐标系 (CRS)
  # 空间计算要求两个图层的坐标系必须完全一致
  if (st_crs(poly_sf) != st_crs(points_sf)) {
    message("正在统一坐标系为多边形图层的 CRS...")
    points_sf <- st_transform(points_sf, st_crs(poly_sf))
  }
  
  # 2. 为多边形添加一个临时唯一 ID，防止原始数据没有 ID 导致合并错误
  poly_sf$temp_poly_id <- 1:nrow(poly_sf)
  
  # 3. 空间连接：将多边形的属性带给落在其中的点
  # join = st_intersects 确保点在多边形内（包括边缘）
  joined_data <- st_join(points_sf, poly_sf, join = st_intersects)
  
  # 4. 数据聚合分析
  # 按多边形 ID 分组，计算指定列的唯一值数量 (n_distinct)
  summary_table <- joined_data %>%
    st_drop_geometry() %>%  # 丢弃几何信息以加快处理速度
    group_by(temp_poly_id) %>%
    summarise(
      unique_types_count = n_distinct(.data[[col_name]], na.rm = TRUE),
      total_points_count = n() # 顺便算一下点总数，可选
    )
  
  # 5. 将结果合并回原始多边形图层
  result <- poly_sf %>%
    left_join(summary_table, by = "temp_poly_id") %>%
    # 处理没有点落在其中的多边形，将 NA 替换为 0
    mutate(unique_types_count = ifelse(is.na(unique_types_count), 0, unique_types_count)) %>%
    dplyr::select(-temp_poly_id) # 移除临时 ID
  
  return(result)
}



################net_forest_change



calc_net_forest_change_safe <- function(r1, r2, poly_sf) {
  # 1. 确保多边形坐标系与第一个栅格一致
  poly_vect <- vect(st_transform(poly_sf, crs(r1)))
  
  # 2. 分别提取两个时期的值 (避开 c(r1, r2) 的合并报错)
  message("正在提取 T1 数据...")
  ext1 <- terra::extract(r1, poly_vect, na.rm = TRUE, touches = TRUE)
  
  message("正在提取 T2 数据...")
  ext2 <- terra::extract(r2, poly_vect, na.rm = TRUE, touches = TRUE)
  
  # 3. 数据整合与计算
  # ext1 和 ext2 的结构都是 [ID, value]
  # 我们通过 ID 把它们合并起来
  
  # 获取每个多边形的总像元数 (从 ext1 获取)
  total_pixels_df <- ext1 %>%
    group_by(ID) %>%
    summarise(total_pixels = n(), .groups = "drop")
  
  # 计算 T1 的森林总数
  t1_sum <- ext1 %>%
    group_by(ID) %>%
    summarise(total_1_t1 = sum(.data[[names(r1)[1]]] == 1, na.rm = TRUE), .groups = "drop")
  
  # 计算 T2 的森林总数
  t2_sum <- ext2 %>%
    group_by(ID) %>%
    summarise(total_1_t2 = sum(.data[[names(r2)[1]]] == 1, na.rm = TRUE), .groups = "drop")
  
  # 4. 汇总计算净变化率
  net_change_results <- total_pixels_df %>%
    left_join(t1_sum, by = "ID") %>%
    left_join(t2_sum, by = "ID") %>%
    mutate(
      net_change_rate = (total_1_t2 - total_1_t1) / total_pixels
    )
  
  # 5. 合并回原始多边形
  poly_sf$temp_id <- 1:nrow(poly_sf)
  final_result <- poly_sf %>%
    left_join(net_change_results, by = c("temp_id" = "ID")) %>%
    mutate(net_change_rate = ifelse(is.na(net_change_rate), 0, net_change_rate)) %>%
    dplyr::select(-temp_id)
  
  return(final_result)
}



##############visualize_spatial_data

visualize_spatial_data <- function(sf_data, col_name, title_name = NULL) {
  
  # 1. 建立变量名到正式中文标题的映射表
  # 这样你传入 "net_change_rate" 时，标题会自动变漂亮
  friendly_names <- c(
    "net_change_rate" = "2010-2018年西双版纳森林覆盖净变化率",
    "kinds_count"      = "各采样点植物种类丰富度统计",
    "loss_rate"        = "森林流失率 (1 to non-1)",
    "species_id"       = "圣境物种分类分布"
  )
  
  # 2. 如果用户没给 title_name，就自动生成
  if (is.null(title_name)) {
    if (col_name %in% names(friendly_names)) {
      display_title <- friendly_names[col_name]
    } else {
      # 如果不在映射表里，就把下划线转为空格，首字母大写
      display_title <- gsub("_", " ", col_name)
      display_title <- paste0("变量分布图: ", display_title)
    }
  } else {
    display_title <- title_name
  }
  
  # 3. 绘图逻辑
  min_val <- min(sf_data[[col_name]], na.rm = TRUE)
  max_val <- max(sf_data[[col_name]], na.rm = TRUE)
  
  p <- ggplot(data = sf_data) +
    geom_sf(aes(fill = .data[[col_name]]), color = "white", size = 0.05) +
    annotation_scale(location = "bl", width_hint = 0.4) +
    annotation_north_arrow(location = "bl", which_north = "true", 
                           pad_x = unit(0.5, "in"), pad_y = unit(0.5, "in"),
                           style = north_arrow_fancy_orienteering) +
    theme_minimal() +
    labs(
      title = display_title,
      subtitle = paste0("数据范围: [", round(min_val, 3), " , ", round(max_val, 3), "]"),
      fill = "指标数值",
      caption = paste("生成时间:", Sys.Date())
    ) +
    theme(
      legend.position = "right",
      panel.grid = element_blank(),
      text = element_text(family = "PingFang SC"), # Mac 中文
      plot.title = element_text(face = "bold", size = 14)
    )
  
  # 4. 颜色逻辑
  if (min_val < 0) {
    p <- p + scale_fill_gradient2(
      low = "#d73027", mid = "#ffffbf", high = "#1a9850", 
      midpoint = 0, labels = label_percent()
    )
  } else {
    p <- p + scale_fill_viridis_c(option = "mako", direction = -1)
  }
  
  return(p)
}




#########提取海拔

calc_topo_stats <- function(shapefile, raster) {
  poly_sf <- shapefile
  srtm_rast <- raster
  
  if (st_crs(poly_sf) != crs(srtm_rast)) {
    poly_sf <- st_transform(poly_sf, crs(srtm_rast))
  }
  
  v_poly <- vect(poly_sf)
  
  # 修改点：使用更稳健的提取方式
  message("正在提取海拔统计数据...")
  
  # 分步提取以确保列名清晰
  # 提取平均值
  avg_vals <- terra::extract(srtm_rast, v_poly, fun = mean, na.rm = TRUE)
  # 提取最小值
  min_vals <- terra::extract(srtm_rast, v_poly, fun = min, na.rm = TRUE)
  # 提取最大值
  max_vals <- terra::extract(srtm_rast, v_poly, fun = max, na.rm = TRUE)
  
  # 注意：extract 返回的第一列是 ID，第二列是数值
  # 我们通过索引 [, 2] 提取数值，避免找不到 'max_elev' 的问题
  poly_sf$avg_elevation <- avg_vals[, 2]
  poly_sf$elev_range    <- max_vals[, 2] - min_vals[, 2]
  
  return(poly_sf)
}






