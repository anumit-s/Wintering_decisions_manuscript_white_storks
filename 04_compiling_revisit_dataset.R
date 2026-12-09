  library(dplyr)
  library(sf)
  library(lubridate)
  library(data.table)
  library(glmmTMB)
  library(ggplot2)
  library(ggeffects)
  library(tidyr)
  library(purrr)
  library(broom.mixed)
  
  incrs <- "+proj=moll +lon_0=0 +x_0=0 +y_0=0 +datum=WGS84 +units=m +no_defs"
  #world <- ne_countries(scale = "medium", returnclass = "sf")
  remove<- c("Alwin....E0341..e.obs.8636.", "Joni...11877.AEF30", "Enaitsirhc...DER.AN444..eobs.4363.", "Olli...DER.A1P74..e.obs.6382.", "Jockel.....DER.AX274..eobs.5527.", "Borni.II.....DER.AX351..eobs.3076.", "Lina.ABA63..ebos.9679.", "Muffine...DER.AN922..eobs.3921.", "Susi.AAY40..eobs.9668.")

dist_table<- readRDS("C:/Users/asaralkar/PhD/R_Stuff/Storks/rds files/hourly data wintering/VSCOR_all_ind_290825/cons_win_dist_140126")

rc2<-readRDS("C:/Users/asaralkar/PhD/R_Stuff/Storks/rds files/hourly data wintering/VSCOR_all_ind_290825/rc2_140126.rds")

d_tab<- rc2 %>% 
  left_join(dist_table, by = c("individual", "age"= "so_age"))

saveRDS(d_tab, "C:/Users/asaralkar/PhD/R_Stuff/Storks/rds files/hourly data wintering/VSCOR_all_ind_290825/d_tab_260226")


av_lc<- readRDS("C:/Users/asaralkar/PhD/R_Stuff/Storks/rds files/hourly data wintering/VSCOR_all_ind_290825/win_lc_95_271225/all_winlc_311225_filtered.rds") %>% 
  filter(!individual %in% remove) %>% 
  semi_join(rc2, by = c("individual", "year" = "age"))


all_win<- readRDS("C:/Users/asaralkar/PhD/R_Stuff/Storks/rds files/hourly data wintering/VSCOR_all_ind_290825/vscor_defmig_comp_010925.rds") %>% 
  filter(mig_period == "Wintering_Stay")
all_win$individual <- gsub("_[0-9]+$", "", all_win$individual)

fd<- readRDS("C:/Users/asaralkar/PhD/R_Stuff/Storks/rds files/hourly data wintering/VSCOR_all_ind_290825/vscor_all_edited_010925.rds")
fd$individual <- gsub("_[0-9]+$", "", fd$individual)  

fd2<- fd %>% 
  semi_join(all_win, by = c("individual", "age", "date")) %>% 
  filter(hour %in% c(7:19))

us_df2<- fd2 %>% 
  filter(!individual %in% remove) %>% 
  semi_join(rc2, by = c("individual", "age")) %>% 
  distinct()

saveRDS(us_df2, "C:/Users/asaralkar/PhD/R_Stuff/Storks/rds files/hourly data wintering/VSCOR_all_ind_290825/win_usdf_all_030226_filtered.rds")


used_df<- readRDS("C:/Users/asaralkar/PhD/R_Stuff/Storks/rds files/hourly data wintering/VSCOR_all_ind_290825/win_usdf_all_030226_filtered.rds") %>%
  st_as_sf(coords = c("location.long", "location.lat"),
           crs = 4326
  )%>%
  dplyr::select(individual, age, timestamp, geometry) %>% 
  st_transform(crs = incrs) %>% 
  mutate(
    x1 = st_coordinates(geometry)[, 1],
    y1 = st_coordinates(geometry)[, 2],
    age = as.numeric(age),
    hr = hour(timestamp)
  ) %>% 
  st_drop_geometry() %>% 
  filter(hr %in% c(7:19))

saveRDS(used_df, "C:/Users/asaralkar/PhD/R_Stuff/Storks/rds files/hourly data wintering/VSCOR_all_ind_290825/used_df_190826.rds")


pixels_df<- av_lc %>%
  st_as_sf(coords = c("x", "y"),
           crs = incrs
  ) %>% 
  mutate(
    a = st_coordinates(geometry)[, 1],
    b = st_coordinates(geometry)[, 2],
    age = as.numeric(year)
  ) %>%
  st_drop_geometry() %>% 
  dplyr::select(-year)

pixels_df<- as.data.frame(pixels_df) %>% 
  ungroup()

used_df<- as.data.frame(used_df) %>% 
  ungroup()

#convert back from sf and do semijoin for all individuals, then try to figure out how to get points that all in each pixel


## 1. Convert to data.table
setDT(used_df)
setDT(pixels_df)

pixels_df[
  , `:=`(
    xmin = a - 50,
    xmax = a + 50,
    ymin = b - 50,
    ymax = b + 50
  )
]

stopifnot(all(c("individual", "age", "x1", "y1") %in% names(used_df)))
stopifnot(all(c("individual", "age", "a",  "b",  "density") %in% names(pixels_df)))

## 3. Set keys for fast non-equi join
setkey(pixels_df, individual, age, xmin, xmax, ymin, ymax)
setkey(used_df,   individual, age, x1, y1)

## 4. Assign pixel density to GPS points
used_with_density <- pixels_df[
  used_df,
  on = .(
    individual,
    age,
    xmin <= x1,
    xmax >  x1,
    ymin <= y1,
    ymax >  y1
  ),
  nomatch = 0,
  .(
    individual,
    age,
    timestamp,
    x1, y1,   # GPS point (used)
    a,  b,    # pixel center
    density,
    lulc_name
  )
]

used_wd<- as.data.frame(used_with_density) %>% 
  dplyr::select(-a, -b, -timestamp) %>% 
  mutate(used = 1) %>% 
  rename(x = x1, y = y1) %>% 
  distinct()

##available points for each used opint

available_pixels <- pixels_df %>%
  rename(x = a, y = b) %>% 
  anti_join(
    used_wd %>% dplyr::select(individual, age, x, y = y),
    by = c("individual", "age", "x", "y")
  )

set.seed(123)  # Set global seed for reproducibility

N <- 5

# Function to sample N available pixels for each used point reproducibly
sample_available_per_point <- function(used_group, available_pixels_df, N, seed = 123) {
  ind <- unique(used_group$individual)
  age <- unique(used_group$age)
  
  # Pool of available pixels for this individual & age
  pool <- available_pixels_df %>%
    filter(individual == ind, age == age)
  
  if (nrow(pool) == 0) return(NULL)
  
  # For each used point, sample N from pool
  sampled_list <- lapply(seq_len(nrow(used_group)), function(i) {
    n_samples <- min(N, nrow(pool))  # cannot sample more than available
    set.seed(seed + i)               # ensures reproducibility per point
    pool %>% slice_sample(n = n_samples)
  })
  
  bind_rows(sampled_list)
}

# Apply per individual & age
available_samples_list <- used_wd %>%
  group_by(individual, age) %>%
  group_split() %>%
  lapply(sample_available_per_point, available_pixels_df = available_pixels, N = N, seed = 123)

# Combine into one data frame
available_samples <- bind_rows(available_samples_list) %>%
  mutate(used = 0) %>% 
  dplyr::select(-xmin, -xmax, -ymin, -ymax)

rsf_df<- rbind(used_wd, available_samples)


table(rsf_df$used)

rsf_df$lulc_name<- as.factor(rsf_df$lulc_name)
rsf_df$lulc_name <- relevel(rsf_df$lulc_name, ref = "Crops")
rsf_df$lulc2 <- as.character(rsf_df$lulc_name)
rare <- c("Bare Ground","Built Area","Flooded Vegetation","Trees","Water")
rsf_df$lulc2[rsf_df$lulc2 %in% rare] <- "Other"
rsf_df$lulc2 <- factor(rsf_df$lulc2)

saveRDS(rsf_df, "C:/Users/asaralkar/PhD/R_Stuff/Storks/rds files/hourly data wintering/VSCOR_all_ind_290825/rsf_df_win_all_030226.rds")

rsf_df2<- readRDS( "C:/Users/asaralkar/PhD/R_Stuff/Storks/rds files/hourly data wintering/VSCOR_all_ind_290825/rsf_df_win_all_030226.rds")


{
  #distance from previous stopovers ----
  mig_1<- readRDS("C:/Users/asaralkar/PhD/R_Stuff/Storks/rds files/hourly data wintering/VSCOR_all_ind_290825/vscor_defmig_comp_010925.rds") %>% 
    filter(mig_event %in%  c("Migration_No_Travel", "Migration_Exploration"))
  mig_1$individual <- gsub("_[0-9]+$", "", mig_1$individual)
  
  fd<- readRDS("C:/Users/asaralkar/PhD/R_Stuff/Storks/rds files/hourly data wintering/VSCOR_all_ind_290825/vscor_all_edited_010925.rds")
  fd$individual <- gsub("_[0-9]+$", "", fd$individual)  
  
  fd2<- fd %>% 
    semi_join(mig_1, by = c("individual", "age", "date"))
  
  mig_df2<- fd2 %>% 
    filter(!individual %in% remove) %>% 
    semi_join(rc2, by = c("individual", "age")) %>% 
    distinct()
  
  #previous winteirng sites ----
  win_1<- readRDS("C:/Users/asaralkar/PhD/R_Stuff/Storks/rds files/hourly data wintering/VSCOR_all_ind_290825/vscor_defmig_comp_010925.rds") %>% 
    filter(mig_period %in%  c("Wintering_Stay"))
  win_1$individual <- gsub("_[0-9]+$", "", win_1$individual)
  
  fd<- readRDS("C:/Users/asaralkar/PhD/R_Stuff/Storks/rds files/hourly data wintering/VSCOR_all_ind_290825/vscor_all_edited_010925.rds")
  fd$individual <- gsub("_[0-9]+$", "", fd$individual)  
  
  fd2<- fd %>% 
    semi_join(win_1, by = c("individual", "age", "date"))
  
  win_df2<- fd2 %>% 
    filter(!individual %in% remove) %>% 
    semi_join(rc2, by = c("individual", "age")) %>% 
    distinct()
  
  
  ##compile all togetehr ----
  win_df<- rsf_df2 
  
  # Convert current wintering points to sf
  win_sf <- st_as_sf(win_df,
                     coords = c("x", "y"),
                     crs = incrs)
  
  # Convert migration points to sf
  mig_sf <- st_as_sf(mig_df2,
                     coords = c("location.long", "location.lat"),
                     crs = 4326)%>% 
    st_transform(crs = incrs)
  
  
  # Convert past wintering points to sf
  prev_win_sf <- st_as_sf(win_df2,
                          coords = c("location.long", "location.lat"),
                          crs = 4326)%>% 
    st_transform(crs = incrs)
  
  # Initialize columns
  win_sf <- win_sf %>% mutate(
    mig_pt = 0L,
    win_pt = 0L
  )
  
  # Loop over individuals
  for (ind in unique(win_sf$individual)) {
    
    curr_win <- win_sf %>% filter(individual == ind)
    prev_mig <- mig_sf %>% filter(individual == ind)
    prev_win <- prev_win_sf %>% filter(individual == ind)
    
    if (nrow(curr_win) == 0) next
    
    # Loop over ages
    for (a in sort(unique(curr_win$age))) {
      
      curr_age_pts <- curr_win %>% filter(age == a)
      
      # explicit row indices of these points in win_sf
      idx <- which(win_sf$individual == ind & win_sf$age == a)
      
      # --- mig_pt: any past migration points before current year ---
      mig_sub <- prev_mig %>% filter(age < a)
      if (nrow(mig_sub) > 0) {
        joined_mig <- st_is_within_distance(curr_age_pts, mig_sub, dist = 10)
        win_sf$mig_pt[idx] <- as.integer(lengths(joined_mig) > 0)
      }
      
      # --- win_pt: any previous year's wintering points ---
      win_sub <- prev_win %>% filter(age < a)
      if (nrow(win_sub) > 0) {
        joined_win <- st_is_within_distance(curr_age_pts, win_sub, dist = 10)
        win_sf$win_pt[idx] <- as.integer(lengths(joined_win) > 0)
      }
      
    }
  }
  
  # Convert back to data.frame if needed
  new_win_df <- st_drop_geometry(win_sf) %>%
    mutate(mig_pt = as.factor(mig_pt),
           win_pt = as.factor(win_pt),
           reused_pt = as.factor(ifelse((mig_pt == 1 | win_pt == 1), 1, 0)))
  
  table(new_win_df$age, new_win_df$mig_pt)
  table(new_win_df$age, new_win_df$win_pt)
  table(new_win_df$age, new_win_df$reused_pt)
  
  
}
#rsf w migpt and win site dist ----

rsf_new<- new_win_df
rsf_new$age_sc <- scale(rsf_new$age, center = TRUE, scale = FALSE)

saveRDS(rsf_new, "C:/Users/asaralkar/PhD/R_Stuff/Storks/rds files/hourly data wintering/VSCOR_all_ind_290825/rsf_new_230226.rds")

surv_prob <- rc2 %>%
  filter(age<=7) %>% 
  group_by(age) %>%
  summarise(n_alive = n_distinct(individual)) %>%
  mutate(surv_weight = max(n_alive)/n_alive)

rsf_w <- rsf_new %>%
  filter(age <= 7) %>%
  left_join(surv_prob, by = "age")

saveRDS(rsf_w, "C:/Users/asaralkar/PhD/R_Stuff/Storks/rds files/hourly data wintering/VSCOR_all_ind_290825/rsf_w_230226.rds")

rsf_w<- readRDS("C:/Users/asaralkar/PhD/R_Stuff/Storks/rds files/hourly data wintering/VSCOR_all_ind_290825/rsf_w_230226.rds")