
library(sf)
library(terra)
library(dplyr)
library(tidyr)

library(ggplot2)
library(ggspatial)
library(scales)

library(readr)
library(readxl)
library(units)

# 1. 读取多边形数据 (MULTIPOLYGON)

village <- st_read("/Users/shaoyuchen/Desktop/thesis/data/vector/village/village.shp")

village_merged <- st_read("/Users/shaoyuchen/Desktop/thesis/data/vector/xsbn_village_merged/xsbn_village_merged.shp")

township <- st_read("/Users/shaoyuchen/Desktop/thesis/data/vector/township/township.shp")

sacred_points <- st_read("/Users/shaoyuchen/Desktop/thesis/data/vector/sacred/自然圣境数据_西双版纳-yuanshi.shp")



lulc_2018 <- rast("/Users/shaoyuchen/Desktop/thesis/data/raster/LULC/bn2018/bn201802")

lulc_2010 <- rast("/Users/shaoyuchen/Desktop/thesis/data/raster/LULC/XSBN_LULC_02_14/xsbn_lu2010_ff.img")

lulc_2002 <- rast("/Users/shaoyuchen/Desktop/thesis/data/raster/LULC/XSBN_LULC_02_14/2002-lucc-ff.img")

srtm <- rast("/Users/shaoyuchen/Desktop/thesis/data/raster/banna_SRTM.tif")



climate_village <- read_csv("/Users/shaoyuchen/Desktop/thesis/data/temp_preci/XSBN_Village_Climate_2000_2010.csv")

social_village <- read_excel("/Users/shaoyuchen/Desktop/thesis/data/eco_data.xlsx", sheet = "village1314_income_adjusted")

#提取海拔

elevation_v <- calc_topo_stats(village, srtm)


##计算圣境类别
sacred_count <- count_point_types(village, sacred_points, "圣境类别")


# 圣境密度 多样性
sacred_count$area_sqm <- st_area(sacred_count)

sacred_count$area_km2 <- drop_units(sacred_count$area_sqm) / 1000000
sacred_count$density_sf <- sacred_count$total_points_count / sacred_count$area_km2

sacred_count <- sacred_count %>%
  mutate(
    # 针对特定列
    total_points_count = replace_na(total_points_count, 0),
    density_sf = replace_na(density_sf, 0)
  )

sacred_count$diversity <- sacred_count$unique_types_count/log(sacred_count$area_km2)


# 森林净变化率
net_forest_change_v_02_10 <- calc_net_forest_change_safe (lulc_2002, lulc_2010, village)
net_forest_change_v_10_18 <- calc_net_forest_change_safe (lulc_2010, lulc_2018, village)

net_forest_change_v_02_10 <- net_forest_change_v_02_10 %>%
  mutate(forest_cover_original_02_10 = total_1_t1 / total_pixels) %>%
  mutate(net_change_rate_02_10 = net_change_rate)

net_forest_change_v_10_18 <- net_forest_change_v_10_18 %>%
  mutate(forest_cover_original_10_18 = total_1_t1 / total_pixels) %>%
  mutate(net_change_rate_10_18 = net_change_rate)

#合并数据
final_data_v <- village %>%
  left_join(elevation_v %>% 
              st_drop_geometry() %>% 
              dplyr::select(OBJECTID, avg_elevation, elev_range), 
            by = "OBJECTID") %>%
  left_join(climate_village %>% 
              st_drop_geometry() %>% 
              dplyr::select(OBJECTID, avg_annual_precip, avg_temp_celsius), 
            by = "OBJECTID") %>%
  left_join(net_forest_change_v_02_10 %>% 
              st_drop_geometry() %>% 
              dplyr::select(OBJECTID, net_change_rate_02_10, forest_cover_original_02_10), 
            by = "OBJECTID") %>%
  left_join(net_forest_change_v_10_18 %>% 
              st_drop_geometry() %>% 
              dplyr::select(OBJECTID, net_change_rate_10_18, forest_cover_original_10_18), 
            by = "OBJECTID") %>%
  left_join(sacred_count %>% 
              st_drop_geometry() %>% 
              dplyr::select(OBJECTID, density_sf, diversity, area_km2), 
            by = "OBJECTID") %>%
  left_join(social_village %>% 
              st_drop_geometry() %>% 
              dplyr::select(OBJECTID, net_income_adjusted, popu, agri_land,female), 
            by = "OBJECTID") 

final_data_v <- final_data_v %>% 
  mutate(popu_density = popu / area_km2) %>%
  mutate(female_ratio = female / popu) %>%
  mutate(agri_land_pp = agri_land / popu)




















