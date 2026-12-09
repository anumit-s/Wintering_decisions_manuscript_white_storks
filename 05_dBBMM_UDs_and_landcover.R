library(terra)
library(sf)
library(adehabitatHR)
library(stringr)
library(dplyr)

# Wintering ----

##get data----

full_data<- readRDS("C:/Users/asaralkar/PhD/R_Stuff/Storks/rds files/hourly data wintering/VSCOR_all_ind_290825/vscor_all_edited_010925.rds")

a<- readRDS("C:/Users/asaralkar/PhD/R_Stuff/Storks/rds files/hourly data wintering/VSCOR_all_ind_290825/vscor_defmig_comp_010925.rds")

a_t2<- a %>% 
  filter(mig_period == "Wintering_Stay") %>% 
  group_by(individual, age) %>% 
  dplyr::select(individual, age, mig_event, date)

fd_win2<- full_data %>% 
  semi_join(a_t2, by = c("individual", "age", "date")) %>%
  filter(hour >=10 & hour <= 17) %>% 
  dplyr::select(individual, age, season, date, hour, timestamp, location.long, location.lat)




cumsf<- fd_win2 %>% 
  st_as_sf(coords = c("location.long", "location.lat"),
           crs = 4326
  )


#folders to save all files

output_folder2 <- "C:/Users/asaralkar/PhD/R_Stuff/Storks/rds files/hourly data wintering/VSCOR_all_ind_290825/win_raster_95_291225"
if (!dir.exists(output_folder2)) {
  dir.create(output_folder2)
}

inds <- unique(cumsf$individual)

years <- unique(cumsf$age)
total <- length(inds) * length(years)
counter <- 0

incrs <- CRS("+proj=moll +lon_0=0 +x_0=0 +y_0=0 +datum=WGS84 +units=m +no_defs")
ext_buffer <- 50000  # 50 km buffer


## run dbbmm loop ----

for (ind in inds) {
  for (yr in years) {
    tryCatch({
      tmp <- cumsf[cumsf$individual == ind & cumsf$age == yr, ]
      if (nrow(tmp) < 5) stop("Too few points")
      if (any(duplicated(tmp$timestamp))) tmp <- tmp[!duplicated(tmp$timestamp), ]
      coords <- st_coordinates(tmp)
      tmp$location.long <- coords[, 1]
      tmp$location.lat <- coords[, 2]
      tmp.i <- move(
        x = tmp$location.long,
        y = tmp$location.lat,
        time = tmp$timestamp,
        proj = CRS("+proj=longlat +ellps=WGS84")
      )
      tmp.i <- spTransform(tmp.i, incrs)
      dbbv <- brownian.motion.variance.dyn(
        tmp.i,
        location.error = 5,
        window.size = 31,
        margin = 11
      )
      dbbv@interest[unlist(timeLag(tmp.i, "hours")) > 12] <- FALSE
      tmp_ext <- extent(tmp.i) + c(-ext_buffer, ext_buffer, -ext_buffer, ext_buffer)
      
      res_m <- 100 #100m
      nrows <- ceiling((ymax(tmp_ext) - ymin(tmp_ext)) / res_m)
      ncols <- ceiling((xmax(tmp_ext) - xmin(tmp_ext)) / res_m)
      ind_raster <- raster(
        nrows = nrows,
        ncols = ncols,
        xmn = xmin(tmp_ext),
        xmx = xmax(tmp_ext),
        ymn = ymin(tmp_ext),
        ymx = ymax(tmp_ext),
        crs = incrs
      )
      values(ind_raster) <- NA
      dbb.corrected <- brownian.bridge.dyn(
        dbbv,
        raster = ind_raster,
        ext = as.vector(tmp_ext),
        location.error = 5
      )
      ud.corrected <- getVolumeUD(dbb.corrected)
      
      ud_m<- ud.corrected
      ud_m <- 1 - ud_m
      ud_m[ud_m < 0.05] <- NA
      
      writeRaster(ud_m, paste0(output_folder2, "/", ind, "_", yr, ".tif"), overwrite = TRUE)
      cat("✅ Finished:", ind, "year", yr, "\n")
      
      # CLEAN UP
      rm(tmp, tmp.i, dbbv, dbb.corrected, ud.corrected, ud_m, ind_raster)
      gc() # free up memory
      unlink(tempdir(), recursive = TRUE) # delete temp files
      raster::removeTmpFiles(h = 0) # clear raster tmp files
    }, error = function(e) {
      cat("❌ Error with", ind, "year", yr, ":", conditionMessage(e), "\n")
      raster::removeTmpFiles(h = 0)
      unlink(tempdir(), recursive = TRUE)
      gc()
    })
  }
}


## LC for all wintering sites ----

#lc maps

lf<- rast("C:/Users/asaralkar/PhD/QGIS/Shapefiles/stitched_281125_w_lf.tif")
lf_b<- rast("C:/Users/asaralkar/PhD/QGIS/Shapefiles/landfills_151225_rasterised.tif")

###loop----

#run all this
{
  input_folder <- "C:/Users/asaralkar/PhD/R_Stuff/Storks/rds files/hourly data wintering/VSCOR_all_ind_290825/win_raster_95_291225"
  output_file <- "C:/Users/asaralkar/PhD/R_Stuff/Storks/rds files/hourly data wintering/VSCOR_all_ind_290825/win_lc_95_271225/all_winlc_271225.rds"
  output_folder <- "C:/Users/asaralkar/PhD/R_Stuff/Storks/rds files/hourly data wintering/VSCOR_all_ind_290825/win_lc_95_271225"
  
  # List all UD raster files
  ud_files <- list.files(input_folder, pattern = "\\.tif$", full.names = TRUE)
  
  incrs <- "+proj=moll +lon_0=0 +x_0=0 +y_0=0 +datum=WGS84 +units=m +no_defs"
  
  lf_moll<- lf
  
  # Initialize empty dataframe
  all_ud_df2 <- data.frame()
  
  # Loop over files
  for(file_path in ud_files) {
    tryCatch({
      # Extract individual and year from filename
      fname <- basename(file_path)
      # extract year / age (number before .tif)
      yr <- as.numeric(sub(".*_([0-9]+)\\.tif$", "\\1", fname))
      # extract individual (everything before _<age>.tif)
      ind <- sub("_([0-9]+)\\.tif$", "", fname)
      
      # Load UD raster
      ud1.1 <- rast(file_path)
      
      # Crop, resample, mask
      lf_crop <- crop(lf_moll, ud1.1)
      lf2 <- terra::resample(lf_crop, ud1.1, method = "near")
      ud1.2 <- mask(lf2, ud1.1)
      
      #new landfills
      if (terra::relate(lf_b, ud1.2, "intersects")) {
        
        lf_new <- terra::crop(lf_b, ud1.2)
        lf3 <- terra::resample(lf_new, ud1.2, method = "near")
        
        win_lu <- terra::ifel(
          !is.na(ud1.2) & !is.na(lf3),
          lf3,
          ud1.2
        )
        
      } else {
        
        win_lu <- ud1.2
        
        #just so that code doesn't throw an error saying objects don't exist:
        lf_new <- lf_b
        lf3<- lf_b
        
      }
      
      writeRaster(win_lu, paste0(output_folder, "/", ind, "_", yr, ".tif"), overwrite = TRUE)
      
      # Convert to dataframe
      ud_df <- as.data.frame(win_lu, xy = TRUE)
      colnames(ud_df) <- c("x", "y", "density")
      
      # Add LULC names and identifiers
      ud_df <- ud_df %>%
        mutate(lulc_name = case_when(
          density == 1  ~ "Water",
          density == 2  ~ "Trees",
          density == 4  ~ "Flooded Vegetation",
          density == 5  ~ "Crops",
          density == 7  ~ "Built Area",
          density == 8  ~ "Bare Ground",
          density == 9  ~ "Snow/Ice",
          density == 10 ~ "Clouds",
          density == 11 ~ "Rangeland",
          density == 20 ~ "Landfill",
          TRUE ~ NA_character_
        ),
        individual = ind,
        year = yr
        )
      
      # Append to cumulative dataframe
      all_ud_df2 <- bind_rows(all_ud_df2, ud_df)
      
      # Remove temporary objects to free memory
      rm(ud1.1, ud1.2, lf_crop, lf_new, lf2, lf3, win_lu, ud_df)
      gc()
      
      cat("✅ Finished processing", fname, "\n")
      
    }, error = function(e) {
      cat("❌ Error with", file_path, ":", conditionMessage(e), "\n")
    })
  }
  
  # Save combined dataframe
  saveRDS(all_ud_df2, output_file)
}



# stopovers ----
full_data<- readRDS("C:/Users/asaralkar/PhD/R_Stuff/Storks/rds files/hourly data wintering/VSCOR_all_ind_290825/vscor_all_edited_010925.rds")

a<- readRDS("C:/Users/asaralkar/PhD/R_Stuff/Storks/rds files/hourly data wintering/VSCOR_all_ind_290825/vscor_defmig_comp_010925.rds")

so_inf<- a %>% 
  filter(mig_event %in% c("Migration_No_Travel", "Migration_Exploration")) %>% 
  dplyr::select(individual, age, date)

so_data <- full_data %>% 
  semi_join(so_inf, by = c("individual", "age", "date")) %>% 
  dplyr::select(individual, age, date, location.long, location.lat, hour, timestamp)

so_data$individual <- gsub("_[0-9]+$", "", so_data$individual)


cumsf<- so_data %>%
  filter(age > 5) %>% 
  st_as_sf(
    coords = c("location.long", "location.lat"),  # x = lon, y = lat
    crs = 4326,                             # WGS84 lon/lat
    remove = FALSE                          # keep original columns
  ) %>% 
  filter(!individual %in% remove ) %>% 
  semi_join(rc2, by = c("individual", "age"))


## try fitting rasters with cropped dimensions----

#folders to save all files

output_folder2 <- "C:/Users/asaralkar/PhD/R_Stuff/Storks/rds files/hourly data wintering/VSCOR_all_ind_290825/so_raster_95_040226"
if (!dir.exists(output_folder2)) {
  dir.create(output_folder2)
}



inds <- unique(cumsf$individual)

years <- unique(cumsf$age)
total <- length(inds) * length(years)
counter <- 0

incrs <- CRS("+proj=moll +lon_0=0 +x_0=0 +y_0=0 +datum=WGS84 +units=m +no_defs")
ext_buffer <- 50000  # 50 km buffer



# Add this inside your nested loops, after each iteration, to free memory and remove temporary files


for (ind in inds) {
  for (yr in years) {
    tryCatch({
      tmp <- cumsf[cumsf$individual == ind & cumsf$age == yr, ]
      if (nrow(tmp) < 5) stop("Too few points")
      if (any(duplicated(tmp$timestamp))) tmp <- tmp[!duplicated(tmp$timestamp), ]
      coords <- st_coordinates(tmp)
      tmp$location.long <- coords[, 1]
      tmp$location.lat <- coords[, 2]
      tmp.i <- move(
        x = tmp$location.long,
        y = tmp$location.lat,
        time = tmp$timestamp,
        proj = CRS("+proj=longlat +ellps=WGS84")
      )
      tmp.i <- spTransform(tmp.i, incrs)
      dbbv <- brownian.motion.variance.dyn(
        tmp.i,
        location.error = 5,
        window.size = 31,
        margin = 11
      )
      dbbv@interest[unlist(timeLag(tmp.i, "hours")) > 12] <- FALSE
      tmp_ext <- extent(tmp.i) + c(-ext_buffer, ext_buffer, -ext_buffer, ext_buffer)
      
      res_m <- 1000 #1km
      nrows <- ceiling((ymax(tmp_ext) - ymin(tmp_ext)) / res_m)
      ncols <- ceiling((xmax(tmp_ext) - xmin(tmp_ext)) / res_m)
      ind_raster <- raster(
        nrows = nrows,
        ncols = ncols,
        xmn = xmin(tmp_ext),
        xmx = xmax(tmp_ext),
        ymn = ymin(tmp_ext),
        ymx = ymax(tmp_ext),
        crs = incrs
      )
      values(ind_raster) <- NA
      dbb.corrected <- brownian.bridge.dyn(
        dbbv,
        raster = ind_raster,
        ext = as.vector(tmp_ext),
        location.error = 5
      )
      ud.corrected <- getVolumeUD(dbb.corrected)
      
      ud_m<- ud.corrected
      ud_m <- 1 - ud_m
      ud_m[ud_m < 0.05] <- NA
      
      writeRaster(ud_m, paste0(output_folder2, "/", ind, "_", yr, ".tif"), overwrite = TRUE)
      cat("✅ Finished:", ind, "year", yr, "\n")
      #CLEAN UP
      rm(tmp, tmp.i, dbbv, dbb.corrected, ud.corrected, ud_m, ind_raster)
      gc() # free up memory
      unlink(tempdir(), recursive = TRUE) # delete temp files
      raster::removeTmpFiles(h = 0) # clear raster tmp files
    }, error = function(e) {
      cat("❌ Error with", ind, "year", yr, ":", conditionMessage(e), "\n")
      raster::removeTmpFiles(h = 0)
      unlink(tempdir(), recursive = TRUE)
      gc()
    })
  }
}