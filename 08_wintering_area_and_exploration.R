library(dplyr)
library(glmmTMB)
library(broom.mixed)
library(geosphere)
library(stringr)
library(terra)
library(sf)


#Wintering UD Area ----

files <- list.files("C:/Users/asaralkar/PhD/R_Stuff/Storks/rds files/hourly data wintering/VSCOR_all_ind_290825/win_raster_95_291225", pattern = "\\.tif$", full.names = TRUE)

results <- lapply(files, function(f) {
  
  tryCatch({
    
    fname <- basename(f)
    
    # Extract ID and year
    individual <- str_remove(fname, "_\\d+\\.tif$")
    year <- as.numeric(str_extract(fname, "(?<=_)\\d+(?=\\.tif)"))
    
    # Load raster
    r <- rast(f)
    
    # Remove NA cells
    vals <- values(r, na.rm = TRUE)
    
    # Normalize
    vals <- vals / sum(vals)
    
    # Sort descending
    vals_sorted <- sort(vals, decreasing = TRUE)
    
    # Cumulative probability
    cumprob <- cumsum(vals_sorted)
    
    # Thresholds
    thresh95 <- vals_sorted[which(cumprob >= 0.95)[1]]
    thresh50 <- vals_sorted[which(cumprob >= 0.50)[1]]
    
    # Reclassify raster
    r95 <- r >= thresh95
    r50 <- r >= thresh50
    
    # Polygons
    hr95 <- as.polygons(r95, dissolve = TRUE)
    hr50 <- as.polygons(r50, dissolve = TRUE)
    
    # sf + projection
    hr95_sf <- st_as_sf(hr95) |> st_transform(32632)
    hr50_sf <- st_as_sf(hr50) |> st_transform(32632)
    
    # Area (km²)
    area95 <- sum(st_area(hr95_sf)) / 1e6
    area50 <- sum(st_area(hr50_sf)) / 1e6
    
    data.frame(
      individual = individual,
      year = year,
      area95 = as.numeric(area95),
      area50 = as.numeric(area50)
    )
    
  }, error = function(e) {
    message("Failed on: ", f)
    return(NULL)
  })
})

results_df <- bind_rows(results)


#Wintering area ----

win_areas <- readRDS("C:/Users/asaralkar/PhD/R_Stuff/Storks/rds files/hourly data wintering/VSCOR_all_ind_290825/win_hr_areas_060526.rds")

dists_2_areas <- dists_2 %>% 
  left_join(win_areas %>%  mutate(age = year), by = c("individual", "age"))

saveRDS(dists_2_areas, "C:/Users/asaralkar/PhD/R_Stuff/Storks/rds files/hourly data wintering/VSCOR_all_ind_290825/dists_2_areas_060526.rds")

dists_2_areas<- readRDS("C:/Users/asaralkar/PhD/R_Stuff/Storks/rds files/hourly data wintering/VSCOR_all_ind_290825/dists_2_areas_060526.rds") %>% 
  mutate(reuse = as.factor(reuse)) |> 
  group_by(individual) |> 
  mutate(max_age = max(age))
dists_2_areas$reuse<- relevel(dists_2_areas$reuse, ref = "0")
dists_2_areas$reuse_type<- relevel(dists_2_areas$reuse_type, ref = "no_reuse")


#Model for wintering area across age----

m_winarea <- glmmTMB(
  area95 ~ age + win_lat + max_age +
    (1 | individual),
  data = dists_2_areas |> filter(individual != "Angelo...7995.A2Z72"),
  family = Gamma(link = "log")
)
summary(m_winarea)

saveRDS(m_winarea, "C:/Users/asaralkar/PhD/R_Stuff/Storks/rds files/hourly data wintering/VSCOR_all_ind_290825/chp1_models/Revised/m_winarea_181126.rds")

#Distance travelled during winter across age ----

#all wintering datapoints

expl<- readRDS("C:/Users/asaralkar/PhD/R_Stuff/Storks/rds files/hourly data wintering/VSCOR_all_ind_290825/win_usdf_all_030226_filtered.rds")

gps_winter <- expl %>%
  arrange(individual, age, date) %>% 
  group_by(individual, age, date) %>%
  mutate(
    step_dist = distHaversine(
      cbind(lag(location.long), lag(location.lat)),
      cbind(location.long, location.lat)
    ),
    step_dist = as.numeric(ifelse(is.na(step_dist), 0, step_dist))
  ) %>%
  ungroup()

daily_dist <- gps_winter %>%
  group_by(individual, age, date) %>%
  summarise(
    daily_distance_km = sum(step_dist, na.rm = TRUE) / 1000,
    n_fixes = n(),
    mean_dd = daily_distance_km/n_fixes,
    .groups = "drop"
  ) %>% 
  filter(n_fixes > 7) %>% 
  group_by(individual, age) %>%  
  summarise(mdd_km = mean(daily_distance_km), mmdd= mean(mean_dd),
            c_dailydist =  sum(daily_distance_km))

saveRDS(daily_dist, "C:/Users/asaralkar/PhD/R_Stuff/Storks/rds files/hourly data wintering/VSCOR_all_ind_290825/win_daily_dist_070526.rds")
daily_dist<- readRDS("C:/Users/asaralkar/PhD/R_Stuff/Storks/rds files/hourly data wintering/VSCOR_all_ind_290825/win_daily_dist_070526.rds")

dd2<- daily_dist %>% 
  left_join(rc2_f %>%  dplyr::select(individual, age, surv_weight, win_lat), by = c("individual", "age")) %>% 
  filter(age >=2 & age <=7)

saveRDS(dd2, "C:/Users/asaralkar/PhD/R_Stuff/Storks/rds files/hourly data wintering/VSCOR_all_ind_290825/win_daily_dist_290726.rds")
dd2<- readRDS("C:/Users/asaralkar/PhD/R_Stuff/Storks/rds files/hourly data wintering/VSCOR_all_ind_290825/win_daily_dist_290726.rds") |> 
  group_by(individual) |> 
  mutate(max_age = max(age)) |> 
  left_join(dists_2_areas |>  dplyr::select(individual, age, reuse, reuse_type), by = c("individual", "age"))

#Model for distnce travelled during winter across age ----

m_windist_trav<- glmmTMB(c_dailydist ~ age + win_lat + max_age + 
                           (1|individual),
              family = Gamma(link="log"),
              data = dd2 |>  filter(individual != "Angelo...7995.A2Z72"))
summary(m_windist_trav)

saveRDS(m_windist_trav, "C:/Users/asaralkar/PhD/R_Stuff/Storks/rds files/hourly data wintering/VSCOR_all_ind_290825/chp1_models/Revised/m_windist_trav_181126.rds")
