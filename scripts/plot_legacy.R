


# 基础散点图
ggplot(sacred_only_data, aes(x = bc_density, y = net_change_rate)) +
  geom_point(alpha = 0.5, color = "steelblue") + # 设置透明度防止点重叠
  geom_smooth(method = "lm", color = "red", se = TRUE) + # 添加线性拟合线及置信区间
  labs(title = "圣境密度与净森林变化率的原始散点图",
       x = "圣境密度 (原始值)",
       y = "净森林变化率") +
  theme_minimal()




# 运行绘图
my_map <- visualize_spatial_data(final_data_v, "net_change_rate", "2010-2018年西双版纳森林覆盖净变化率")

# 直接显示
print(my_map)

# 保存为高清图片用于论文 (300 DPI)
ggsave("forest_net_change_map.png", my_map, width = 10, height = 8, dpi = 300)


# 运行绘图
my_map_density_v <- visualize_spatial_data(final_data_v, "density_sf", "西双版纳自然圣境村分布密度")

# 直接显示
print(my_map_density_v)