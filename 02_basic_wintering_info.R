library(dplyr)
library(sf)
library(geosphere)
library(lubridate)
library(glmmTMB)
library(lmerTest)
library(performance)

#win and mig sites, distances ----
all_mig<- readRDS("C:/Users/asaralkar/PhD/R_Stuff/Storks/rds files/hourly data wintering/VSCOR_all_ind_290825/vscor_defmig_comp_010925.rds")

only_mig<- all_mig |> 
  filter(mig_period == "Migrating_Fall") |> 
  group_by(individual, age) |> 
  mutate(day_diff = as.numeric(date - lag(date)))

esquisser(only_mig, viewer = "browser")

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

mig_dist <- all_mig %>% 
  filter(mig_period == "Migrating_Fall") %>% 
  arrange(individual, age, date) %>%
  group_by(individual, age) %>%
  mutate(
    # Distance from previous point
    step_dist_m = distHaversine(
      cbind(lag(daily_long), lag(daily_lat)),
      cbind(daily_long, daily_lat)
    ),
    
    # Difference in days between consecutive observations
    day_diff = as.numeric(as.Date(date) - lag(as.Date(date))),
    
    # Number of missing days between observations
    missing_days = pmax(day_diff - 1, 0)
  ) %>%
  summarise(
    total_dist_km = sum(step_dist_m, na.rm = TRUE) / 1000,
    n_missing_days = sum(missing_days, na.rm = TRUE),
    .groups = "drop"
  )

ranges_2<- ranges_sf %>% 
  left_join(mig_dist, by = c("individual", "age")) %>% 
  group_by(individual) %>% 
  mutate(prev_win_lat = lag(win_lat))

ranges_2$individual <- gsub("_[0-9]+$", "", ranges_2$individual)

saveRDS(ranges_2, "C:/Users/asaralkar/PhD/R_Stuff/Storks/rds files/hourly data wintering/VSCOR_all_ind_290825/ranges_2_271225.rds")

ranges_2<- readRDS("C:/Users/asaralkar/PhD/R_Stuff/Storks/rds files/hourly data wintering/VSCOR_all_ind_290825/ranges_2_271225.rds")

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
dw2<-readRDS("C:/Users/asaralkar/PhD/R_Stuff/Storks/rds files/hourly data wintering/VSCOR_all_ind_290825/dw2_070126.rds")


rc<- ranges_c %>% 
  left_join(a %>% ungroup() %>%  filter(mig_event == "Stop_Fall") %>% mutate(individual = gsub("_[0-9]+$", "", individual), w_doy = yday(date)) %>%  dplyr::select(individual, age, date, w_doy, mig_event)) %>% 
  distinct() %>% 
  left_join(dw2 %>% dplyr::select(individual, age, stage))

rc2<- rc %>% 
  left_join(a %>% ungroup() %>%  filter(mig_event == "Start_Fall") %>% mutate(individual = gsub("_[0-9]+$", "", individual), m_doy = yday(date)) %>%  dplyr::select(individual, age, m_doy)) %>% 
  distinct() %>% 
  mutate(mig_dur = w_doy-m_doy)

saveRDS(rc2, "C:/Users/asaralkar/PhD/R_Stuff/Storks/rds files/hourly data wintering/VSCOR_all_ind_290825/rc2_a_140126.rds")
rc2<- readRDS("C:/Users/asaralkar/PhD/R_Stuff/Storks/rds files/hourly data wintering/VSCOR_all_ind_290825/rc2_a_140126.rds") |> 
  left_join(mig_dist |> mutate(individual = gsub("_[0-9]+$", "", individual)) |>  dplyr::select(individual, age, total_dist_km, n_missing_days), by = c("individual", "age")) |> 
  dplyr::select(-total_dist_km.x) |> 
  rename(total_dist_km = total_dist_km.y)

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

dist_tw<- readRDS("C:/Users/asaralkar/PhD/R_Stuff/Storks/rds files/hourly data wintering/VSCOR_all_ind_290825/cons_win_dist_130226")
rc2<- readRDS("C:/Users/asaralkar/PhD/R_Stuff/Storks/rds files/hourly data wintering/VSCOR_all_ind_290825/rc2_140126.rds")
rc2_fb2<- readRDS("C:/Users/asaralkar/PhD/R_Stuff/Storks/rds files/hourly data wintering/VSCOR_all_ind_290825/rc2_fb2_110526.rds")

rc2_new<- rc2 |>
  filter(!individual %in% rc2_fb2$individual)
#angelo
  
  
dist_m<- dist_tw |> 
  left_join(rc2 |>  dplyr::select(individual, age, win_lat, total_dist_km), by = c("individual", "age")) |> 
  mutate(
    win_lat_sc = scale(win_lat)[,1],
    total_dist_km_sc = scale(total_dist_km)[,1]
  ) |> 
  filter(age<=7) |> 
  group_by(individual) |> 
  mutate(max_age = max(age)) |> 
  filter(individual != "Angelo...7995.A2Z72")

# Model for distance between consecutive wintering sites ---- 
m_dist_cons_win <- glmmTMB(
  dist_km ~ age + win_lat + total_dist_km_sc + max_age +
    (1 | individual),
  data = dist_m,
  family = tweedie(link = "log")
)
summary(m_dist_cons_win)
saveRDS(m_dist_cons_win, "C:/Users/asaralkar/PhD/R_Stuff/Storks/rds files/hourly data wintering/VSCOR_all_ind_290825/chp1_models/Revised/m_dist_cons_win_181126.rds")



# to get a map of br and win locations ----
all_mig<- readRDS("C:/Users/asaralkar/PhD/R_Stuff/Storks/rds files/hourly data wintering/VSCOR_all_ind_290825/vscor_defmig_comp_010925.rds") |> 
  dplyr::select(study, individual) |> 
  group_by(individual) |> 
  slice(1) |> 
  mutate(individual = gsub("_[0-9]+$", "", individual))



rc2_map<- readRDS("C:/Users/asaralkar/PhD/R_Stuff/Storks/rds files/hourly data wintering/VSCOR_all_ind_290825/rc2_140126.rds") |> 
  dplyr::select(individual, age, br_site, win_site) |> 
  filter(age <=7) |> 
  mutate(
    win_lat = st_coordinates(win_site)[, 2],
    win_lon = st_coordinates(win_site)[, 1],
    br_lat = st_coordinates(br_site)[, 2],
    br_lon = st_coordinates(br_site)[, 1]) |> 
  st_drop_geometry(win_site) |> 
  st_drop_geometry(br_site) |> 
  dplyr::select(-br_site, -win_site) |> 
  left_join(all_mig |>  dplyr::select(-age), by = "individual")
#write.csv(rc2_map, "C:/Users/asaralkar/PhD/R_Stuff/Storks/rds files/hourly data wintering/VSCOR_all_ind_290825/rc2_map_231126.csv")

win_map<- rc2_map |> 
  dplyr::select(study, individual, age, win_lat, win_lon)
write.csv(win_map, "C:/Users/asaralkar/PhD/R_Stuff/Storks/rds files/hourly data wintering/VSCOR_all_ind_290825/win_map_231126.csv")

br_map<- rc2_map |> 
  dplyr::select(study, individual, age, br_lat, br_lon)
write.csv(br_map, "C:/Users/asaralkar/PhD/R_Stuff/Storks/rds files/hourly data wintering/VSCOR_all_ind_290825/br_map_231126.csv")




# tagging locations for all individuals ----


#first location recorded for each individual, then plot all

fl<- all_mig |> 
  filter(mig_period == "Pre-migration") %>% 
  group_by(individual) %>%
  arrange(date) |> 
  slice(1) |> 
  mutate(individual = gsub("_[0-9]+$", "", individual)) |> 
  semi_join(rc2_fb2, by = "individual")

write.csv(fl, "C:/Users/asaralkar/PhD/R_Stuff/Storks/rds files/hourly data wintering/VSCOR_all_ind_290825/tagging_map_081226.csv")


#max age == age years, how many of the moroccan birds died before shortening?

rc_means<- rc2_fb2 |> 
  group_by(individual) |> 
  slice(1)

mean(rc_means$max_age)
