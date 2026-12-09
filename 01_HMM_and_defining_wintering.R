## HMM Functions ----
ordered.state.index.function <- function(fm, state.set) {
  means <- sapply(1:state.set, function(i) attributes(attributes(fm)$response[[i]][[1]])$parameters$coefficients)
  return(order(means))
}

states.func <- function(fm, state.set) {
  s.temp <- attributes(fm)$posterior$state
  o <- ordered.state.index.function(fm, state.set)
  s <- rep(NA, length(s.temp))
  for (i in 1:length(o)) {
    s[which(s.temp == o[i])] <- i
  }
  return(s)
}


run_hmm <- function(data) {
  if (nrow(data) < 5) return(NULL)
  
  move_obj <- move(x = data$location.long, 
                   y = data$location.lat, 
                   time = data$timestamp, 
                   proj = CRS("+proj=longlat +datum=WGS84"), 
                   data = data, 
                   animal = data$individual)
  
  model <- depmix(abs_dld ~ 1, data = data, nstates = 4, family = list(gaussian(), gaussian()))
  fit_model <- try(depmixS4::fit(model, verbose = FALSE), silent = TRUE)
  
  if (inherits(fit_model, "try-error")) return(NULL)
  
  data$state <- states.func(fit_model, 4) 
  
  data <- distinct(data)
  
  return(data)
}

## running hmm ----

inp<- readRDS("C:/Users/asaralkar/PhD/R_Stuff/Storks/rds files/hourly data wintering/VSCOR_all_ind_290825/vscor_all_edited_010925.rds")

ydf <- inp %>%
  filter(!is.na(location.long), !is.na(location.lat), !is.na(date)) %>%
  filter(max(age) > 2) %>%
  dplyr::select(study, grp, age, season, individual, timestamp, date, hour, location.lat, location.long) %>%
  group_by(individual) %>%
  arrange(date, hour, .by_group = TRUE) %>%
  st_as_sf(coords = c("location.long", "location.lat"), crs = 4326) %>%
  group_modify(~{
    coords <- st_coordinates(.x)
    .x$dist_m <- c(NA, distHaversine(coords[-nrow(coords), ], coords[-1, ]))
    return(.x)
  })

saveRDS(ydf ,"C:/Users/asaralkar/PhD/R_Stuff/Storks/rds files/hourly data wintering/VSCOR_all_ind_290825/vscor_prehmm_latdisp_020925.rds")

hmm_prep <- as.data.frame(ydf) %>%
  group_by(individual, date) %>%
  mutate(dist = dist_m/1000,
         location.long = st_coordinates(geometry)[,1],
         location.lat  = st_coordinates(geometry)[,2]) %>%  #dist in km
  st_drop_geometry() %>% 
  summarise(
    study, grp, age, season,
    daily_lat = location.lat[1],
    daily_long = location.long[1],
    daily_dist = sum(dist, na.rm = TRUE),
    .groups = "drop"
  ) %>%
  group_by(individual) %>% 
  arrange(individual, date) %>% 
  mutate(cons_dates = ifelse(
    as.numeric(date - lag(date)) >= 10 & age < 3,   # consecutive day check
    "out",     
    "in")
  )

#remove individuals
rem<- hmm_prep %>% 
  filter(cons_dates == "out")

hmm2<- hmm_prep %>% 
  filter(!individual %in% rem$individual) %>% 
  mutate(date_diff = as.numeric(date - lag(date)),
         daily_lat_disp = daily_lat - lag(daily_lat))

saveRDS(hmm2, "C:/Users/asaralkar/PhD/R_Stuff/Storks/rds files/hourly data wintering/VSCOR_all_ind_290825/vscor_pre_hmmlat_020925.rds")

df1 <- readRDS("C:/Users/asaralkar/PhD/R_Stuff/Storks/rds files/hourly data wintering/VSCOR_all_ind_290825/vscor_pre_hmmlat_020925.rds")
df<- df1 %>%
  distinct() %>% 
  filter(date_diff != 0) %>% 
  group_by(individual) %>% 
  arrange(individual, date) %>% 
  mutate(abs_dld = abs(daily_lat_disp))

saveRDS(df, "C:/Users/asaralkar/PhD/R_Stuff/Storks/rds files/hourly data wintering/VSCOR_all_ind_290825/vscor_toprepfor_winhmm_020925.rds")

individuals <- unique(df$individual)
ages <- unique(df$age)
seasons <- unique(df$season)

{
  results_list <- list()
  
  for (ind in individuals) {
    for (age in ages) {
      for (season in seasons) {
        
        data_subset <- df %>%
          filter(individual == ind, age == age, season == season)
        
        if (nrow(data_subset) >= 5) {
          print(paste("Running HMM for", ind, age, season))
          data_subset <- distinct(data_subset)  
          
          result <- run_hmm_lat(data_subset)
          
          if (!is.null(result)) {
            results_list[[length(results_list) + 1]] <- result
          }
        }
      }
    }
  }
  
  # Combine the results into a single dataframe
  results <- bind_rows(results_list)
  results_cleaned<- distinct(results)
  
  saveRDS(results_cleaned, "C:/Users/asaralkar/PhD/R_Stuff/Storks/rds files/hourly data wintering/VSCOR_all_ind_290825/vscor_hmm_res_daily_latdispl_comp_020925.rds")
}


mig<- results_cleaned %>% 
  mutate(
    daily_behaviour = case_when(
      state == 1 ~ "stationary",
      state == 2 ~ "low travel",
      state == 3 ~ "moderate travel",
      state == 4 ~ "high travel",
      TRUE ~ "why"
    )
  ) 

saveRDS(mig, "C:/Users/asaralkar/PhD/R_Stuff/Storks/rds files/hourly data wintering/VSCOR_all_ind_290825/vscor_hmm_res_daily_latdispl_fin_020925.rds")


#Defining Migration ----

#import dataset
df <- readRDS("C:/Users/asaralkar/PhD/R_Stuff/Storks/rds files/hourly data wintering/VSCOR_all_ind_290825/vscor_hmm_res_daily_latdispl_fin_020925.rds")

#assign "stay" to stationary and low travel entries
df1<- df %>%
  group_by(individual, age, date) %>% 
  slice(1) %>% 
  mutate(travel_type = ifelse(daily_behaviour %in% c("stationary", "low travel"), "stay", "travel"))


##dfx based on latitudinal change
# only above 1 degrees lat is considered as migrating
dfx_1 <- df1 %>%
  group_by(study, individual, age, season) %>%
  arrange(study, individual, age, season) %>% 
  mutate(
    travel_run = with(rle(travel_type == "travel"), rep(seq_along(lengths), lengths)), # Identify travel sequences
  ) %>%
  group_by(study, individual, age, season, travel_run) %>%
  arrange(study, individual, age, season) %>%
  mutate(
    lat_displacement = max(daily_lat, na.rm = TRUE) - min(daily_lat, na.rm = TRUE),  # Latitude range for each travel block
    mig_block = case_when(travel_type == "travel" & daily_behaviour == "high travel" ~ "mig",
                          TRUE~ "nope") # Example: threshold = 1 degree latitude
  ) %>%
  ungroup()

# from dfx_1
dfy_1 <- dfx_1 %>%
  group_by(study, individual, age, season) %>%
  mutate(
    index = row_number(),  # Create a group-wise index
    first_mig = ifelse(any(mig_block == "mig"), min(index[mig_block == "mig"]), NA),
    last_mig  = ifelse(any(mig_block == "mig"), max(index[mig_block == "mig"]), NA),
    
    # Assign "migrating" between first and last mig_block
    mig_status = case_when(
      all(mig_block != "mig") ~ "extended_stay",  # No migration at all
      index >= first_mig & index <= last_mig ~ "migrating",
      TRUE ~ "non-migrating"
    )
  ) %>%
  ungroup() 

saveRDS(dfy_1, "C:/Users/asaralkar/PhD/R_Stuff/Storks/rds files/hourly data wintering/VSCOR_all_ind_290825/vscor_defmig_inc_020925.rds")

dfy_1<- readRDS("C:/Users/asaralkar/PhD/R_Stuff/Storks/rds files/hourly data wintering/VSCOR_all_ind_290825/vscor_defmig_inc_020925.rds")

# def migration and stays
dfz_1<- dfy_1 %>% 
  group_by(study, individual, age, season) %>%
  mutate(mig_period= case_when(age == 1 & season == "Fall" & index < first_mig ~ "Pre-migration",
                               index >= first_mig & index <= last_mig ~ paste0("Migrating_", season, sep=""),
                               index>= last_mig & season =="Fall" ~ "Wintering_Stay",
                               index<= first_mig & season =="Spring" ~ "Wintering_Stay",
                               index>= last_mig & season =="Spring" ~ "Breeding_Stay",
                               index<= first_mig & season =="Fall" & age != 1 ~ "Breeding_Stay",
                               is.na(first_mig) ~ "Extended_Stay",
                               TRUE ~ "WHY"),
         mig_event = case_when(index == first_mig ~ paste0("Start_", season, sep=""),
                               index == last_mig ~ paste0("Stop_", season, sep=""),
                               index >= first_mig & index <= last_mig & travel_type =="stay" ~ "Migration_No_Travel",
                               index >= first_mig & index <= last_mig & travel_type =="travel" & mig_block == "nope" ~ "Migration_Exploration",
                               mig_period == "Wintering_Stay" & travel_type == "travel" ~ "Wintering_Exploration",
                               mig_period == "Breeding_Stay" & travel_type == "travel" ~ "Breeding_Exploration",
                               mig_period == "Pre-migration" & travel_type == "travel" ~ "Pre-migration_Exploration",
                               TRUE ~ mig_period)) %>% 
  dplyr::select(study, grp, individual, age, season, date, daily_lat, daily_long, travel_type, mig_block, mig_status, mig_period, mig_event, daily_behaviour)

saveRDS(dfz_1, "C:/Users/asaralkar/PhD/R_Stuff/Storks/rds files/hourly data wintering/VSCOR_all_ind_290825/vscor_defmig_comp_010925.rds")