library(dplyr)
library(sf)
library(terra)

remove<- c("Alwin....E0341..e.obs.8636.", "Joni...11877.AEF30", "Enaitsirhc...DER.AN444..eobs.4363.", "Olli...DER.A1P74..e.obs.6382.", "Jockel.....DER.AX274..eobs.5527.", "Borni.II.....DER.AX351..eobs.3076.", "Lina.ABA63..ebos.9679.", "Muffine...DER.AN922..eobs.3921.", "Susi.AAY40..eobs.9668.")

rc2<-readRDS("C:/Users/asaralkar/PhD/R_Stuff/Storks/rds files/hourly data wintering/VSCOR_all_ind_290825/rc2_140126.rds")


#Distance between wintering sites (any)----
win_folder2 <- "C:/Users/asaralkar/PhD/R_Stuff/Storks/rds files/hourly data wintering/VSCOR_all_ind_290825/win_raster_95_291225"

win_files2 <- list.files(
  win_folder2,
  pattern = "\\.tif$",
  full.names = TRUE
)

win_rasters <- lapply(win_files2, rast)

win_base <- basename(win_files2)
win_age  <- as.numeric(sub(".*_(\\d+)\\.tif$", "\\1", win_base))
win_ind  <- sub("_(\\d+)\\.tif$", "", win_base)

win_polys <- lapply(win_rasters, function(r) as.polygons(r > 0, dissolve = TRUE))
win_sf    <- lapply(win_polys, st_as_sf)

#lookup table for calculations
win_tbl <- data.frame(
  individual = win_ind,
  so_age     = win_age,
  stringsAsFactors = FALSE
)

win_tbl$geom <- win_sf

#calculations
dist_table <- data.frame(
  individual = character(),
  so_age     = integer(),
  prev_age   = integer(),
  dist_km     = numeric()
)

for(ind in unique(win_tbl$individual)){
  
  df_ind <- win_tbl %>%
    filter(individual == ind) %>%
    arrange(so_age)
  
  if(nrow(df_ind) < 2) next
  
  for(i in 2:nrow(df_ind)){
    
    for(j in 1:(i - 1)){
      
      d <- tryCatch({
        as.numeric(st_distance(df_ind$geom[[i]],
                               df_ind$geom[[j]])) #current and any previous year
      }, error = function(e) NA)
      
      dist_table <- rbind(
        dist_table,
        data.frame(
          individual = ind,
          so_age     = df_ind$so_age[i],      # current winter
          prev_age   = df_ind$so_age[j],      # ANY previous winter
          dist_km    = d / 1000
        )
      )
    }
  }
}

saveRDS(dist_table, "C:/Users/asaralkar/PhD/R_Stuff/Storks/rds files/hourly data wintering/VSCOR_all_ind_290825/cons_win_dist_140126")

dist_table<- readRDS("C:/Users/asaralkar/PhD/R_Stuff/Storks/rds files/hourly data wintering/VSCOR_all_ind_290825/cons_win_dist_140126")

dist_new<- dist_table %>% 
  left_join(rc2 %>%  dplyr::select(individual, age, win_site, win_lat), by = c("individual", "so_age" = "age")) %>% 
  filter(!individual %in% remove) %>% 
  group_by(individual, so_age) %>% 
  arrange(dist_km) %>% 
  slice(1) %>% 
  rename(age = so_age)

saveRDS(dist_new, "C:/Users/asaralkar/PhD/R_Stuff/Storks/rds files/hourly data wintering/VSCOR_all_ind_290825/dist_new_allyrs_230326") 


{library(terra)      # rast(), polygons, raster handling
  library(sf)         # st_as_sf(), st_distance()
  library(dplyr)
  library(lmerTest)       # lmer()
  library(ggeffects)  # ggpredict()
  library(ggplot2)
  
  incrs <- "+proj=moll +lon_0=0 +x_0=0 +y_0=0 +datum=WGS84 +units=m +no_defs"
  world <- ne_countries(scale = "medium", returnclass = "sf")
  remove<- c("Alwin....E0341..e.obs.8636.", "Joni...11877.AEF30", "Enaitsirhc...DER.AN444..eobs.4363.", "Olli...DER.A1P74..e.obs.6382.", "Jockel.....DER.AX274..eobs.5527.", "Borni.II.....DER.AX351..eobs.3076.", "Lina.ABA63..ebos.9679.", "Muffine...DER.AN922..eobs.3921.", "Susi.AAY40..eobs.9668.")
}

rc2<-readRDS("C:/Users/asaralkar/PhD/R_Stuff/Storks/rds files/hourly data wintering/VSCOR_all_ind_290825/rc2_140126.rds")




# Distance between consecutive wintering sites ----

win_folder2 <- "C:/Users/asaralkar/PhD/R_Stuff/Storks/rds files/hourly data wintering/VSCOR_all_ind_290825/win_raster_95_291225"

win_files2 <- list.files(
  win_folder2,
  pattern = "\\.tif$",
  full.names = TRUE
)

win_rasters <- lapply(win_files2, rast)

win_base <- basename(win_files2)
win_age  <- as.numeric(sub(".*_(\\d+)\\.tif$", "\\1", win_base))
win_ind  <- sub("_(\\d+)\\.tif$", "", win_base)

win_polys <- lapply(win_rasters, function(r) as.polygons(r > 0, dissolve = TRUE))
win_sf    <- lapply(win_polys, st_as_sf)

#lookup table for calculations
win_tbl <- data.frame(
  individual = win_ind,
  so_age     = win_age,
  stringsAsFactors = FALSE
)

win_tbl$geom <- win_sf

#calculations
dist_table_w <- data.frame(
  individual = character(),
  so_age     = integer(),
  prev_age   = integer(),
  dist_km     = numeric()
)

for(ind in unique(win_tbl$individual)){
  
  df_ind <- win_tbl %>%
    filter(individual == ind) %>%
    arrange(so_age)
  
  if(nrow(df_ind) < 2) next  # skip if only one winter
  
  for(i in 2:(nrow(df_ind))){
    
    d <- tryCatch({
      as.numeric(st_distance(df_ind$geom[[i]],
                             df_ind$geom[[i - 1]])) #only current and year before
    }, error = function(e) NA)
    
    dist_table_w <- rbind(
      dist_table_w,
      data.frame(
        individual = ind,
        so_age     = df_ind$so_age[i],
        prev_age   = df_ind$so_age[i - 1],
        dist_km     = d/1000
      )
    )
  }
}

dist_tw<- dist_table_w %>% 
  filter(!individual %in% remove) %>% 
  rename(age = so_age) %>% 
  semi_join(rc2, by = c("individual", "age")) 


esquisser(dist_tw, viewer = "browser")


surv_prob<- readRDS("C:/Users/asaralkar/PhD/R_Stuff/Storks/rds files/hourly data wintering/VSCOR_all_ind_290825/surv_prob_230226.rds")

dist_tw<- dist_tw %>% 
  left_join(surv_prob %>% dplyr::select(age, surv_weight))

saveRDS(dist_tw, "C:/Users/asaralkar/PhD/R_Stuff/Storks/rds files/hourly data wintering/VSCOR_all_ind_290825/cons_win_dist_130226")
dist_tw<- readRDS("C:/Users/asaralkar/PhD/R_Stuff/Storks/rds files/hourly data wintering/VSCOR_all_ind_290825/cons_win_dist_130226")



#distance between stopovers and winteirng sites----
{
  # SO rasters
  mig_files <- list.files("C:/Users/asaralkar/PhD/R_Stuff/Storks/rds files/hourly data wintering/VSCOR_all_ind_290825/so_raster_95_040226/", pattern = "\\.tif$", full.names = TRUE)
  
  # Load as terra rasters
  mig_rasters <- lapply(mig_files, rast)
  
  # Migration files
  mig_base <- basename(mig_files)
  mig_age <- as.numeric(sub(".*_(\\d+)\\.tif$", "\\1", mig_base))
  mig_ind <- sub("_(\\d+)\\.tif$", "", mig_base)
  mig_info <- tibble(file_path = mig_files, individual = mig_ind, age = mig_age)
  
  # load only filtered rasters
  mig_rasters <- lapply(mig_info$file_path, rast)
  
  
  win_files2 <- list.files("C:/Users/asaralkar/PhD/R_Stuff/Storks/rds files/hourly data wintering/VSCOR_all_ind_290825/win_raster_95_291225/", pattern = "\\.tif$", full.names = TRUE)
  
  win_rasters <- lapply(win_files2, rast)
  
  win_base <- basename(win_files2)
  win_age <- as.numeric(sub(".*_(\\d+)\\.tif$", "\\1", win_base))
  win_ind <- sub("_(\\d+)\\.tif$", "", win_base)
  win_info <- tibble(file_path = win_files2, individual = win_ind, age = win_age)
  
  
  # load only filtered rasters
  win_rasters <- lapply(win_info$file_path, rast)
  
  
  # Migration polygons
  mig_polys <- lapply(mig_rasters, function(r) as.polygons(r > 0, dissolve=TRUE))
  
  # Wintering polygons
  win_polys <- lapply(win_rasters, function(r) as.polygons(r > 0, dissolve=TRUE))
  
  # Convert to sf for distance calculations
  mig_sf <- lapply(mig_polys, st_as_sf)
  win_sf <- lapply(win_polys, st_as_sf)
  
  
  
  # Initialize output
  dist_table_m <- data.frame(
    stork_id = character(),
    winter_age = integer(),
    migration_age = integer(),
    min_distance_m = numeric()
  )
  
  # Loop over wintering polygons
  for(w in seq_along(win_sf)){
    
    stork <- win_ind[w]
    winter_age <- as.numeric(win_age[w])
    
    # indices of migration polys for same stork AND earlier years
    mig_index <- which(mig_ind == stork & as.numeric(mig_age) < winter_age)
    
    if(length(mig_index) == 0){
      warning(paste("No migration years for", stork, "before winter age", winter_age))
      next
    }
    
    win_poly <- win_sf[[w]]
    
    # Loop over all previous migration years
    for(i in mig_index){
      
      migration_age <- as.numeric(mig_age[i])
      dist_m <- NA
      
      tryCatch({
        
        dist_m <- as.numeric(st_distance(mig_sf[[i]], win_poly))
        
      }, error = function(e){
        warning(paste(
          "Skipping", stork,
          "winter", winter_age,
          "migration", migration_age, ":",
          e$message
        ))
        dist_m <- NA
      })
      
      # Append result
      dist_table_m <- rbind(dist_table_m, data.frame(
        stork_id = stork,
        winter_age = winter_age,
        migration_age = migration_age,
        min_distance_m = dist_m
      ))
    }
  }
  
  
  dist_t2<- dist_table_m %>% 
    group_by(stork_id) %>% 
    mutate(min_dist_km = min_distance_m/1000) %>% 
    rename(so_age = migration_age, age = winter_age, individual = stork_id) %>% 
    arrange(individual, age) %>% 
    na.omit() %>% 
    dplyr::select(individual, age, so_age, min_dist_km) %>% 
    group_by(individual, age) %>% 
    arrange(individual, age, so_age, min_dist_km)
  
  saveRDS(dist_t2, "C:/Users/asaralkar/PhD/R_Stuff/Storks/rds files/hourly data wintering/VSCOR_all_ind_290825/dist_t2_100326")
}


dist_t2<- readRDS("C:/Users/asaralkar/PhD/R_Stuff/Storks/rds files/hourly data wintering/VSCOR_all_ind_290825/dist_t2_100326")
saveRDS(dist_t2, "C:/Users/asaralkar/PhD/R_Stuff/Storks/rds files/hourly data wintering/VSCOR_all_ind_290825/dist_t2_sowin_allyrs_230326")