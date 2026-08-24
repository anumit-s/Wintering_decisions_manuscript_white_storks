library(dplyr)
library(sf)
library(geosphere)
library(lubridate)

#win and mig sites, distances ----
all_mig<- readRDS("C:/Users/asaralkar/PhD/R_Stuff/Storks/rds files/hourly data wintering/VSCOR_all_ind_290825/vscor_defmig_comp_010925.rds")

pre_lat<- all_mig %>% 
  filter(mig_period == "Pre-migration") %>% 
  group_by(individual) %>% 
  st_as_sf(
    coords = c("daily_long", "daily_lat"),
    crs = 4326,
    remove = FALSE
  ) %>% 
  st_transform( incrs) %>% 
  group_by(individual) %>%
  summarise(
    n_points = n(),
    geometry = st_centroid(st_union(geometry)),
    .groups = "drop"
  ) %>% 
  st_transform( 4326) %>% 
  dplyr:: select(individual, geometry) %>% 
  rename(br_site = geometry) %>% 
  mutate(age = as.numeric(1),
         br_lat = st_coordinates(br_site)[, 2])


br_lat<- all_mig %>% 
  filter(mig_period == "Breeding_Stay") %>% 
  group_by(individual) %>% 
  st_as_sf(
    coords = c("daily_long", "daily_lat"),
    crs = 4326,
    remove = FALSE
  ) %>% 
  st_transform( incrs) %>% 
  group_by(individual, age) %>%
  summarise(
    n_points = n(),
    geometry = st_centroid(st_union(geometry)),
    .groups = "drop"
  ) %>% 
  st_transform( 4326) %>% 
  dplyr:: select(individual, age, geometry) %>% 
  rename(br_site = geometry) %>% 
  mutate(age = as.numeric(age),
         br_lat = st_coordinates(br_site)[, 2]) %>% 
  filter(age != 1)

win_lat<- all_mig %>% 
  filter(mig_period == "Wintering_Stay") %>% 
  group_by(individual) %>% 
  st_as_sf(
    coords = c("daily_long", "daily_lat"),
    crs = 4326,
    remove = FALSE
  ) %>% 
  st_transform( incrs) %>% 
  group_by(individual, age) %>%
  summarise(
    n_points = n(),
    geometry = st_centroid(st_union(geometry)),
    .groups = "drop"
  ) %>% 
  st_transform( 4326) %>% 
  dplyr:: select(individual, age, geometry) %>% 
  rename(win_site = geometry) %>% 
  mutate(age = as.numeric(age),
         win_lat = st_coordinates(win_site)[, 2])

br_l2<- br_lat %>% 
  rbind(pre_lat)

br_lat2<- as.tibble(br_l2)
win_lat2<- as.tibble(win_lat)

# Perform a regular join by individual and age
ranges_sf <- br_lat2 %>% 
  left_join(win_lat2, by = c("individual", "age")) %>% 
  mutate(mig_displ_km = as.numeric(st_distance(br_site, win_site, by_element = "TRUE"))/1000)

mig_dist<- all_mig %>% 
  filter(mig_event == "Migrating_Fall") %>% 
  arrange(individual, age, date) %>%
  group_by(individual, age) %>%
  mutate(
    # distance from previous point
    step_dist_m = distHaversine(
      cbind(lag(daily_long), lag(daily_lat)),
      cbind(daily_long, daily_lat)
    )
  ) %>%
  summarise(
    total_dist_km = as.numeric(sum(step_dist_m, na.rm = TRUE))/1000,
    .groups = "drop"
  )

ranges_2<- ranges_sf %>% 
  left_join(mig_dist, by = c("individual", "age")) %>% 
  group_by(individual) %>% 
  mutate(prev_win_lat = lag(win_lat))

ranges_2$individual <- gsub("_[0-9]+$", "", ranges_2$individual)

saveRDS(ranges_2, "C:/Users/asaralkar/PhD/R_Stuff/Storks/rds files/hourly data wintering/VSCOR_all_ind_290825/ranges_2_271225.rds")

ranges_calc<- ranges_2 %>% 
  group_by(individual) %>%
  arrange(individual, age) %>% 
  mutate(dist_diff = lag(total_dist_km) - total_dist_km,
         diff_prop = dist_diff/lag(total_dist_km),
         age_prop = age/max(age),
         prop_dist = total_dist_km/lag(total_dist_km),
         shortest_dist = ifelse(total_dist_km == min(total_dist_km), 1, 0)) %>% 
  filter(!individual %in% remove )

a<- readRDS("C:/Users/asaralkar/PhD/R_Stuff/Storks/rds files/hourly data wintering/VSCOR_all_ind_290825/vscor_defmig_comp_010925.rds")

ranges_c<- ranges_calc %>% 
  left_join(a %>% ungroup() %>% mutate(individual = gsub("_[0-9]+$", "", individual)) %>%  dplyr::select(individual, age, grp)) %>% 
  mutate(yr = grp + (age-1))

dw2<- ranges_calc %>% 
  group_by(individual)

saveRDS(dw2, "C:/Users/asaralkar/PhD/R_Stuff/Storks/rds files/hourly data wintering/VSCOR_all_ind_290825/dw2_070126.rds")


rc<- ranges_c %>% 
  left_join(a %>% ungroup() %>%  filter(mig_event == "Stop_Fall") %>% mutate(individual = gsub("_[0-9]+$", "", individual), w_doy = yday(date)) %>%  dplyr::select(individual, age, date, w_doy, mig_event)) %>% 
  distinct() %>% 
  left_join(dw2 %>% dplyr::select(individual, age, stage))

rc2<- rc %>% 
  left_join(a %>% ungroup() %>%  filter(mig_event == "Start_Fall") %>% mutate(individual = gsub("_[0-9]+$", "", individual), m_doy = yday(date)) %>%  dplyr::select(individual, age, m_doy)) %>% 
  distinct() %>% 
  mutate(mig_dur = w_doy-m_doy)

saveRDS(rc2, "C:/Users/asaralkar/PhD/R_Stuff/Storks/rds files/hourly data wintering/VSCOR_all_ind_290825/rc2_140126.rds")


all_win<- all_mig %>% 
  filter(mig_event == "Stop_Fall" | mig_event == "Start_Spring" ) %>% 
  group_by(individual, age) %>% 
  mutate(win_dur = as.numeric(date - lag(date))) %>% 
  filter(!is.na(win_dur)) %>% 
  dplyr::select(individual, age, win_dur) %>% 
  mutate(individual = gsub("_[0-9]+$", "", individual))

saveRDS(all_win, "C:/Users/asaralkar/PhD/R_Stuff/Storks/rds files/hourly data wintering/VSCOR_all_ind_290825/allwin_010426.rds")

rc2_n<- rc2 %>% 
  left_join(all_win, by = c("individual", "age"))

saveRDS(rc2_n, "C:/Users/asaralkar/PhD/R_Stuff/Storks/rds files/hourly data wintering/VSCOR_all_ind_290825/rc2_140126.rds")


#distance between wintering sites ----

dist_m<- dist_tw |> 
  left_join(rc2 |>  dplyr::select(individual, age, win_lat, total_dist_km, win_dur), by = c("individual", "age")) |> 
  mutate(
    win_lat_sc = scale(win_lat)[,1],
    total_dist_km_sc = scale(total_dist_km)[,1]
  ) |> 
  filter(age<=7)

library(ggeffects)


m_tw1 <- glmmTMB(
  dist_km ~ age + win_lat + total_dist_km_sc +
    (1 | individual),
  data = dist_m,
  family = tweedie(link = "log")
)
summary(m_tw1)

saveRDS(m_tw1, "C:/Users/asaralkar/PhD/R_Stuff/Storks/rds files/hourly data wintering/VSCOR_all_ind_290825/chp1_models/m_tw1_240826.rds")
