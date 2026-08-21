{
  library(ggplot2)
  library(dplyr)
  library(stringr)    
  library(lmerTest)      
  library(ggeffects)
  library(ggplot2)
  library(patchwork)
  library(broom.mixed)
  library(glmmTMB)
  library(esquisse)
  library(sf)
  library(lubridate)
  
  remove<- c("Alwin....E0341..e.obs.8636.", "Joni...11877.AEF30", "Enaitsirhc...DER.AN444..eobs.4363.", "Olli...DER.A1P74..e.obs.6382.", "Jockel.....DER.AX274..eobs.5527.", "Borni.II.....DER.AX351..eobs.3076.", "Lina.ABA63..ebos.9679.", "Muffine...DER.AN922..eobs.3921.", "Susi.AAY40..eobs.9668.")
}

rc2<-readRDS("C:/Users/asaralkar/PhD/R_Stuff/Storks/rds files/hourly data wintering/VSCOR_all_ind_290825/rc2_140126.rds")
dists_w<-readRDS("C:/Users/asaralkar/PhD/R_Stuff/Storks/rds files/hourly data wintering/VSCOR_all_ind_290825/dists_w_ally_230326.rds")
surv_prob<- readRDS("C:/Users/asaralkar/PhD/R_Stuff/Storks/rds files/hourly data wintering/VSCOR_all_ind_290825/surv_prob_230226.rds")

rc2_csv<- rc2 %>% 
  ungroup() %>% 
  dplyr::select(age, win_site) %>% 
  mutate(
    lon = st_coordinates(win_site)[, 1],
    lat = st_coordinates(win_site)[, 2]
  ) %>% 
  st_drop_geometry(win_site) %>% 
  dplyr::select(-win_site)

rc2_csv<- as.data.frame(rc2_csv)

write.csv(rc2_csv, "C:/Users/asaralkar/PhD/R_Stuff/Storks/rds files/hourly data wintering/VSCOR_all_ind_290825/rc2_csv.csv")

rc2_csv<- read.csv("C:/Users/asaralkar/PhD/R_Stuff/Storks/rds files/hourly data wintering/VSCOR_all_ind_290825/rc2_csv.csv")

#ODBA----

rc2_gp <- rc2 %>%
  mutate(individual_simple = str_extract(individual, "^[^\\.]+")) |> 
  dplyr::select(individual, individual_simple, age, grp, win_site, win_lat)
  

all<- readRDS("C:/Users/asaralkar/PhD/R_Stuff/Storks/rds files/hourly data wintering/VSCOR_all_ind_290825/vscor_defmig_comp_010925.rds")
all$individual <- gsub("_[0-9]+$", "", all$individual)

win_ref<- all %>% 
  filter(!individual %in% remove) %>% 
  filter(mig_period =="Wintering_Stay")

wref_ss<- win_ref %>% 
  semi_join(rc2_gp, by = c("individual", "age"))

#compiling odba data ----

  vb<- readRDS("C:/Users/asaralkar/PhD/R_Stuff/Storks/rds files/hourly data wintering/VSCOR_all_ind_290825/vb_odba_final_290626.rds")
  ob<- readRDS("C:/Users/asaralkar/PhD/R_Stuff/Storks/rds files/hourly data wintering/VSCOR_all_ind_290825/ob_odba_final_290626.rds")
  rp<- readRDS("C:/Users/asaralkar/PhD/R_Stuff/Storks/rds files/hourly data wintering/VSCOR_all_ind_290825/rp_odba_final_290626.rds")
  swg<- readRDS("C:/Users/asaralkar/PhD/R_Stuff/Storks/rds files/hourly data wintering/VSCOR_all_ind_290825/swg_odba_final_290626.rds")
  cascb<- readRDS("C:/Users/asaralkar/PhD/R_Stuff/Storks/rds files/hourly data wintering/VSCOR_all_ind_290825/cascb_odba_final_290626.rds")
  
 
  dba_all<- rbind(cascb, swg, rp, vb, ob) %>% 
    left_join(rc2, by = "individual_simple", relationship = "many-to-many") %>% 
    group_by(individual_simple) %>% 
    mutate(timestamp = ymd_hms(timestamp),
           hr = hour(timestamp),
           age = (year(timestamp) - grp) +1 ) %>% 
    filter(hr %in% c(7:19)) %>%  
    ungroup()

{
dba_daily <- dba_all %>%
  arrange(individual_simple, timestamp) %>%
  mutate(date = date(timestamp)) %>% 
  dplyr::select(individual_simple, date, timestamp, ODBA) %>% 
  semi_join(rc2, by = c("individual_simple")) %>% 
  left_join(
    rc2 %>% dplyr::select(individual, individual_simple, grp),
    by = c("individual_simple")
  ) %>% 
  group_by(individual_simple) %>% 
  mutate(age = year(date) - grp) %>% 
  semi_join(wref_ss, by = c("individual", "age","date")) %>% 
  group_by(individual_simple, age) %>%
  mutate(
    timestamp = as.POSIXct(timestamp),
    time_diff_mins = as.numeric(
      difftime(timestamp, lag(timestamp), units = "mins")
    )
  ) %>% 
  group_by(individual_simple, timestamp) %>% 
  slice(1)
  
saveRDS(dba_daily, "C:/Users/asaralkar/PhD/R_Stuff/Storks/rds files/hourly data wintering/VSCOR_all_ind_290825/odba_all_pts190826.rds")  
}

dba_d1<- dba_daily %>%
  arrange(individual_simple, age, timestamp) %>%
  group_by(individual_simple) %>%
  mutate(
    time_bin = floor(as.numeric(difftime(timestamp, min(timestamp), units = "mins")))
  ) %>%
  group_by(individual_simple, time_bin) %>%
  slice(1)  # keep first record per min window


dbd2<- dba_d1 %>% 
  semi_join(rc2, by = c("individual_simple", "age")) %>% 
  group_by(individual_simple, age, date) %>%
  summarise(
    n_entries = n(),
    .groups = "drop"
  )

dbd2b<- dba_d1 %>% 
  semi_join(dbd2 %>%  filter(n_entries >20), by = c("individual_simple", "age", "date")) %>% 
  group_by(individual, age, date) %>% 
  summarise(dly_odba = mean(ODBA), .groups="drop") %>%  
  ungroup()

saveRDS(dba_d1, "C:/Users/asaralkar/PhD/R_Stuff/Storks/rds files/hourly data wintering/VSCOR_all_ind_290825/rp_dba_d1_290626.rds")
saveRDS(dbd2b, "C:/Users/asaralkar/PhD/R_Stuff/Storks/rds files/hourly data wintering/VSCOR_all_ind_290825/rp_dbd2b_290626.rds")

dba_win<- dbd2b %>%
  ungroup() %>% 
  dplyr::select(individual, age, date, dly_odba ) %>%
  left_join(rc2 %>%  dplyr::select(individual,age, win_lat), by = c("individual", "age")) %>% 
  left_join(dists_w %>%  dplyr::select(individual, age, reuse, reuse_type, surv_weight), by = c("individual", "age")) %>%
  mutate(log_d_odba = log(dly_odba),
         reuse = as.factor(reuse)) 

saveRDS(dba_win, "C:/Users/asaralkar/PhD/R_Stuff/Storks/rds files/hourly data wintering/VSCOR_all_ind_290825/rp_dba_win_290626.rds")

dba_win_vb<- readRDS("C:/Users/asaralkar/PhD/R_Stuff/Storks/rds files/hourly data wintering/VSCOR_all_ind_290825/vb_dba_win_290626.rds")
dba_win_ob<- readRDS("C:/Users/asaralkar/PhD/R_Stuff/Storks/rds files/hourly data wintering/VSCOR_all_ind_290825/ob_dba_win_290626.rds")
dba_win_rp<- readRDS("C:/Users/asaralkar/PhD/R_Stuff/Storks/rds files/hourly data wintering/VSCOR_all_ind_290825/rp_dba_win_290626.rds")
dba_win_swg<- readRDS("C:/Users/asaralkar/PhD/R_Stuff/Storks/rds files/hourly data wintering/VSCOR_all_ind_290825/swg_dba_win_290626.rds")
dba_win_cascb<- readRDS("C:/Users/asaralkar/PhD/R_Stuff/Storks/rds files/hourly data wintering/VSCOR_all_ind_290825/cascb_dba_win_290626.rds")

}
  
  dba_win_all<- rbind(dba_win_vb, dba_win_ob, dba_win_rp, dba_win_swg, dba_win_cascb)
  saveRDS(dba_win_all, "C:/Users/asaralkar/PhD/R_Stuff/Storks/rds files/hourly data wintering/VSCOR_all_ind_290825/dba_win_all_290626.rds")
  
  dba_win_all<- readRDS("C:/Users/asaralkar/PhD/R_Stuff/Storks/rds files/hourly data wintering/VSCOR_all_ind_290825/dba_win_all_290626.rds")
  
  dba_win_mean<- dba_win_all %>%
    mutate(reuse = ifelse(is.na(reuse), 0, reuse ),
           reuse = as.factor(ifelse(reuse <=1, 0, 1))) %>% 
    group_by(individual, age, reuse, win_lat) %>%
    reframe(mean_odba = mean(dly_odba),
            log_modba_w = log(mean_odba)) %>%
    left_join(surv_prob %>%  dplyr::select(age, surv_weight), by = "age")
  
  
  saveRDS(dba_win_mean, "C:/Users/asaralkar/PhD/R_Stuff/Storks/rds files/hourly data wintering/VSCOR_all_ind_290825/vscor_dba_win_mean_030726.rds")
  dba_win_mean<- readRDS("C:/Users/asaralkar/PhD/R_Stuff/Storks/rds files/hourly data wintering/VSCOR_all_ind_290825/vscor_dba_win_mean_030726.rds")
  
  
  #mean wintering odba for firs year birds ----
  d1<- dba_win_mean %>% filter(age == 1)
  mean(d1$mean_odba)
  
  # GLMM for mean wintering odba when birds return to wintering sites ----
  
  aaa2.3 <- glmmTMB(
    mean_odba ~ as.factor(reuse) + age + win_lat + (1| individual),
    family = Gamma(link="log"),
    data = dba_win_mean %>% filter(age  %in% c(2:7)) %>%  filter(!is.na(reuse)),
    weights = surv_weight)
  
  summary(aaa2.3)
  
  
  
  effect_sizes_aaa2.3 <- tidy(aaa2.3, effects = "fixed", conf.int = TRUE) %>%
    mutate(
      OR = exp(estimate),
      OR_low = exp(conf.low),
      OR_high = exp(conf.high),
      percent_change = (OR - 1) * 100,
      percent_low = (OR_low - 1) * 100,
      percent_high = (OR_high - 1) * 100
    )
  
  effect_sizes_aaa2.3
  
  saveRDS(aaa2.3, "C:/Users/asaralkar/PhD/R_Stuff/Storks/rds files/hourly data wintering/VSCOR_all_ind_290825/chp1_models/aaa2.3_290726.rds")
  
  aaa2.3<- readRDS("C:/Users/asaralkar/PhD/R_Stuff/Storks/rds files/hourly data wintering/VSCOR_all_ind_290825/chp1_models/aaa2.3_290726.rds")
  
  ##plotting ----
  
  pred_age_w <- ggpredict(aaa2.3, terms = "reuse", bias_correction = T)
  
  group_colors <- c("0" = "purple", "1" = "orange")
  group_fills  <- c("0" = "purple", "1" = "orange")
  
  a1 <- ggplot(
    dba_win_mean %>% filter(age %in% 2:7),
    aes(x = factor(reuse), y = mean_odba)
  ) +
    geom_violin(
      aes(fill = factor(reuse)),
      trim = FALSE,
      alpha = 0.3
    )  +
    geom_pointrange(
      data = pred_age_w,
      aes(
        x = factor(x),
        y = predicted,
        ymin = conf.low,
        ymax = conf.high,
        colour = factor(x)
      ),
      inherit.aes = FALSE,
      size = 0.8
    ) +
    scale_fill_manual(values = group_fills) +
    scale_colour_manual(values = group_colors) +
    # Labels
    labs(
      x = "Return to previous wintering site",
      y = " mean wintering ODBA",
      color = "Return to previous wintering site",
      fill = "Return to previous wintering site"
    ) +
    
    #theme_minimal(base_size = base_size) +
    
    theme(
      plot.title = element_text(size = 20, hjust = 0),
      
      axis.title.x = element_text(size = 20),  # x-axis label
      axis.title.y = element_text(size = 20),  # y-axis label
      
      axis.text.x  = element_text(size = 20),  # x tick labels
      axis.text.y  = element_text(size = 20),  # y tick labels
      
      # Legend
      legend.title = element_text(size = 18),
      legend.text  = element_text(size = 16),
      legend.key.size = unit(1.2, "cm"),   # size of legend keys
      legend.spacing.y = unit(0.3, "cm"),  # spacing between entries
      legend.position = "right",           # optional
      
      #panel.grid.minor = element_blank(),
      #panel.grid.major = element_line(colour = "grey85", linewidth = 0.4),
      axis.line = element_line(colour = "black", linewidth = 0.4),
      panel.background = element_rect(fill = "white", colour = NA),
      plot.background  = element_rect(fill = "white", colour = NA)
    )
  
  a1
  
  # migration odba ----
  
  mig_ref<- all %>% 
    filter(!individual %in% remove) %>% 
    filter(mig_event == "Migrating_Fall")
  
  mref_ss<- mig_ref %>% 
    semi_join(rc2, by = c("individual", "age"))
  
  rc2_gp<- rc2 %>% 
    group_by(individual) %>% 
    slice(1) %>% 
    dplyr::select(individual_simple, grp) 
  
  #Compiling data
  {
    vb<- readRDS("C:/Users/asaralkar/PhD/R_Stuff/Storks/rds files/hourly data wintering/VSCOR_all_ind_290825/vb_odba_final_290626.rds")
    ob<- readRDS("C:/Users/asaralkar/PhD/R_Stuff/Storks/rds files/hourly data wintering/VSCOR_all_ind_290825/ob_odba_final_290626.rds")
    rp<- readRDS("C:/Users/asaralkar/PhD/R_Stuff/Storks/rds files/hourly data wintering/VSCOR_all_ind_290825/rp_odba_final_290626.rds")
    swg<- readRDS("C:/Users/asaralkar/PhD/R_Stuff/Storks/rds files/hourly data wintering/VSCOR_all_ind_290825/swg_odba_final_290626.rds")
    cascb<- readRDS("C:/Users/asaralkar/PhD/R_Stuff/Storks/rds files/hourly data wintering/VSCOR_all_ind_290825/cascb_odba_final_290626.rds")
    
    
    dba_all<- rbind(cascb, swg, rp, vb, ob) %>% 
      left_join(rc2_gp, by = "individual_simple") %>% 
      group_by(individual_simple) %>% 
      mutate(timestamp = ymd_hms(timestamp),
             hr = hour(timestamp),
             age = (year(timestamp) - grp) +1 ) %>% 
      filter(hr %in% c(7:19)) %>%  
      ungroup()
    }
  
  
  {
    dba_daily_m <- dba_all %>%
      arrange(individual_simple, timestamp) %>%
      dplyr::select(individual_simple, age, timestamp, ODBA) %>% 
      mutate(date = date(timestamp)) %>%
      left_join(
        rc2 %>% dplyr::select( individual, individual_simple, age, win_lat),
        by = c("individual_simple", "age")
      ) %>% 
      semi_join(mref_ss, by = c("individual", "age","date")) %>% 
      group_by(individual_simple, age) %>%
      mutate(
        timestamp = as.POSIXct(timestamp),
        time_diff_mins = as.numeric(
          difftime(timestamp, lag(timestamp), units = "mins")
        )
      )
    
    dba_d1_m<- dba_daily_m %>%
      arrange(individual_simple, age, timestamp) %>%
      group_by(individual_simple) %>%
      mutate(
        time_bin = floor(as.numeric(difftime(timestamp, min(timestamp), units = "mins")))
      ) %>%
      group_by(individual_simple, time_bin) %>%
      slice(1)  # keep first record per min window
    
    
    dbd2_m<- dba_d1_m %>% 
      semi_join(rc2, by = c("individual_simple", "age")) %>% 
      group_by(individual_simple, age, date) %>%
      dplyr::summarise(
        n_entries = n(),
        .groups = "drop"
      )
    
    dbd2b_m<- dba_d1_m %>% 
      semi_join(dbd2_m %>%  filter(n_entries >20), by = c("individual_simple", "age", "date")) %>% 
      group_by(individual, age, date) %>% 
      dplyr::summarise(dly_odba = mean(ODBA), .groups="drop") %>%  
      ungroup()
    
    saveRDS(dbd2b_m, "C:/Users/asaralkar/PhD/R_Stuff/Storks/rds files/hourly data wintering/VSCOR_all_ind_290825/vscor_dbd2b_m_240626.rds")
    
    dbd2b_m<- readRDS("C:/Users/asaralkar/PhD/R_Stuff/Storks/rds files/hourly data wintering/VSCOR_all_ind_290825/vscor_dbd2b_m_240626.rds") %>% 
      left_join(rc2 %>%  dplyr::select(individual, age, total_dist_km), by = c("individual", "age") ) %>%
      ungroup() %>% 
      mutate(dist_sc = as.numeric(scale(total_dist_km)))
  }
  
  dba_m<- dbd2b_m %>%
    ungroup() %>% 
    dplyr::select(individual, age, date, total_dist_km, dist_sc, dly_odba ) %>%
    left_join(rc2 %>%  dplyr::select(individual,age, win_lat), by = c("individual", "age")) %>% 
    left_join(dists_w %>%  dplyr::select(individual, age, reuse, reuse_type, surv_weight), by = c("individual", "age")) %>%
    mutate(log_d_odba = log(dly_odba)) 
  
  saveRDS(dba_m, "C:/Users/asaralkar/PhD/R_Stuff/Storks/rds files/hourly data wintering/VSCOR_all_ind_290825/vscor_dba_m_240626.rds")
  
  dba_m<- readRDS("C:/Users/asaralkar/PhD/R_Stuff/Storks/rds files/hourly data wintering/VSCOR_all_ind_290825/vscor_dba_m_240626.rds")
  
  dba_m_mean<- dba_m %>% 
    group_by(individual, age, reuse, total_dist_km, dist_sc, surv_weight) %>% 
    reframe(mean_odba = mean(dly_odba),
            log_modba_m = log(mean_odba)) %>% 
    mutate(reuse = ifelse(is.na(reuse), 0, reuse),
           reuse = as.factor(reuse)) %>% 
    dplyr::select(-surv_weight) %>% 
    left_join(surv_prob %>%  dplyr::select(age, surv_weight), by = "age")
  
  # do win_reusers have different odba wrt others
  
  
  
  #Spring migration ----
  
  smig_ref<- all %>% 
    filter(!individual %in% remove) %>% 
    filter(mig_event == "Migrating_Spring")
  
  smref_ss<- smig_ref %>% 
    semi_join(rc2, by = c("individual", "age"))
  
  rc2_gp<- rc2 %>% 
    group_by(individual) %>% 
    slice(1) %>% 
    dplyr::select(individual_simple, grp) 
  
  
  {
    sdba_daily_m <- dba_all %>%
      arrange(individual_simple, timestamp) %>%
      dplyr::select(individual_simple, age, timestamp, ODBA) %>% 
      mutate(date = date(timestamp)) %>%
      left_join(
        rc2 %>% dplyr::select( individual, individual_simple, age, win_lat),
        by = c("individual_simple", "age")
      ) %>% 
      semi_join(smref_ss, by = c("individual", "age","date")) %>% 
      group_by(individual_simple, age) %>%
      mutate(
        timestamp = as.POSIXct(timestamp),
        time_diff_mins = as.numeric(
          difftime(timestamp, lag(timestamp), units = "mins")
        )
      )
    
    sdba_d1_m<- sdba_daily_m %>%
      arrange(individual_simple, age, timestamp) %>%
      group_by(individual_simple) %>%
      mutate(
        time_bin = floor(as.numeric(difftime(timestamp, min(timestamp), units = "mins")))
      ) %>%
      group_by(individual_simple, time_bin) %>%
      slice(1)  # keep first record per min window
    
    
    sdbd2_m<- sdba_d1_m %>% 
      semi_join(rc2, by = c("individual_simple", "age")) %>% 
      group_by(individual_simple, age, date) %>%
      dplyr::summarise(
        n_entries = n(),
        .groups = "drop"
      )
    
    sdbd2b_m<- sdba_d1_m %>% 
      semi_join(sdbd2_m %>%  filter(n_entries >20), by = c("individual_simple", "age", "date")) %>% 
      group_by(individual, age, date) %>% 
      dplyr::summarise(dly_odba = mean(ODBA), .groups="drop") %>%  
      ungroup()
    
    
    saveRDS(sdbd2b_m, "C:/Users/asaralkar/PhD/R_Stuff/Storks/rds files/hourly data wintering/VSCOR_all_ind_290825/vscor_sdbd2b_m_100726.rds")
    
    sdbd2b_m<- readRDS("C:/Users/asaralkar/PhD/R_Stuff/Storks/rds files/hourly data wintering/VSCOR_all_ind_290825/vscor_sdbd2b_m_100726.rds") %>% 
      left_join(rc2 %>%  dplyr::select(individual, age, total_dist_km), by = c("individual", "age") ) %>%
      ungroup() %>% 
      mutate(dist_sc = as.numeric(scale(total_dist_km)))
    
    sdba_m<- sdbd2b_m %>%
      ungroup() %>% 
      dplyr::select(individual, age, date, total_dist_km, dist_sc, dly_odba ) %>%
      left_join(rc2 %>%  dplyr::select(individual,age, win_lat), by = c("individual", "age")) %>% 
      left_join(dists_w %>%  dplyr::select(individual, age, reuse, reuse_type, surv_weight), by = c("individual", "age")) %>%
      mutate(log_d_odba = log(dly_odba)) 
    
    saveRDS(sdba_m, "C:/Users/asaralkar/PhD/R_Stuff/Storks/rds files/hourly data wintering/VSCOR_all_ind_290825/vscor_sdba_m_240626.rds")
    
    sdba_m<- readRDS("C:/Users/asaralkar/PhD/R_Stuff/Storks/rds files/hourly data wintering/VSCOR_all_ind_290825/vscor_sdba_m_240626.rds")
    
    sdba_m_mean<- sdba_m %>% 
      group_by(individual, age, reuse, total_dist_km, dist_sc, surv_weight) %>% 
      reframe(mean_odba = mean(dly_odba),
              log_modba_m = log(mean_odba)) %>% 
      mutate(reuse = ifelse(is.na(reuse), 0, reuse),
             reuse = as.factor(reuse)) %>% 
      dplyr::select(-surv_weight) %>% 
      left_join(surv_prob %>%  dplyr::select(age, surv_weight), by = "age")
    
    }
  
  
  
  #energetic payoffs: spr + win + fall ----
  
  ep<- dba_win_all %>% dplyr::select(individual, age, date, dly_odba, surv_weight) %>% 
    rbind(dba_m %>%  dplyr::select(individual, age, date, dly_odba, surv_weight)) %>% 
    rbind(sdba_m %>%  dplyr::select(individual, age, date, dly_odba, surv_weight)) %>% 
    group_by(individual, age) %>% 
    summarise(mean_ep = mean(dly_odba)) %>% 
    left_join(dba_win_mean %>%  dplyr::select(-surv_weight) %>%  rename(w_mean_odba = mean_odba, w_log_modba = log_modba_w), by = c("individual", "age")) %>% 
    left_join(sdba_m_mean %>% dplyr::select(-surv_weight) %>%  rename(s_mean_odba = mean_odba, s_total_dist_km = total_dist_km, s_dist_sc = dist_sc, s_log_modba = log_modba_m), by = c("individual", "age", "reuse")) %>% 
    left_join(dba_m_mean %>%  dplyr::select(-surv_weight) %>%  rename(f_mean_odba = mean_odba, f_total_dist_km = total_dist_km, f_dist_sc = dist_sc, f_log_modba = log_modba_m), by = c("individual", "age", "reuse"))
  
  
  dist_conswin<- readRDS("C:/Users/asaralkar/PhD/R_Stuff/Storks/rds files/hourly data wintering/VSCOR_all_ind_290825/cons_win_dist_130226")
  
  dcw<- dist_conswin %>% 
    mutate(win_reuse = ifelse(dist_km <= 10, 1, 0)) #if distance from previous win site is less than 10km, reuse = 1
  
  p_dba_mean<- ep %>% 
    group_by(individual) %>% 
    mutate(p_ep = lag(mean_ep),
           p_winlat = lag(win_lat),
           tot_dist = f_total_dist_km + s_total_dist_km,
           p_dist = lag(tot_dist)) %>% 
    left_join(dcw %>%  dplyr::select(individual, age, win_reuse, surv_weight), by = c("individual", "age")) %>% 
    filter(age %in% c(2:7) & !is.na(win_reuse))
  
  saveRDS(p_dba_mean, "C:/Users/asaralkar/PhD/R_Stuff/Storks/rds files/hourly data wintering/VSCOR_all_ind_290825/p_dba_mean_270726")
  p_dba_mean<-readRDS("C:/Users/asaralkar/PhD/R_Stuff/Storks/rds files/hourly data wintering/VSCOR_all_ind_290825/p_dba_mean_270726")
  
  
  #try standardizing factors
  
  g4r.a<- glmmTMB(win_reuse ~  scale(p_ep) + age + p_winlat + p_dist + (1|individual),
                  data = p_dba_mean %>%  filter(age %in% c(2:7)) %>% filter(!is.na(win_reuse))  ,
                  family = binomial,
                  weights = surv_weight)
  summary(g4r.a)
  
  saveRDS(g4r.a, "C:/Users/asaralkar/PhD/R_Stuff/Storks/rds files/hourly data wintering/VSCOR_all_ind_290825/chp1_models/g4r.a_270726.rds")
  g4r.a<- readRDS("C:/Users/asaralkar/PhD/R_Stuff/Storks/rds files/hourly data wintering/VSCOR_all_ind_290825/chp1_models/g4r.a_270726.rds")
  
  effect_sizes_g4r.a <- tidy(g4r.a, effects = "fixed", conf.int = TRUE) %>%
    mutate(
      OR = exp(estimate),
      OR_low = exp(conf.low),
      OR_high = exp(conf.high),
      percent_change = (OR - 1) * 100,
      percent_low = (OR_low - 1) * 100,
      percent_high = (OR_high - 1) * 100
    )  
  
  effect_sizes_g4r.a 
  
  
  ##Plotting ----
  
  pred_odba <- ggpredict(
    g4r.a,
    terms = "p_ep[all]"
  )
  
  # Standard settings
  base_size   <- 11
  line_col    <- "orange"   # muted blue
  ribbon_fill <- "orange"   # pale CI
  point_col   <- "grey55"
  
  rp1 <- ggplot(pred_odba, aes(x = x, y = predicted)) +
    
    # Raw jittered points
    geom_jitter(data = p_dba_mean,
                aes(x = p_ep, y = win_reuse),
                width = 0.003,
                height = 0.05,
                alpha = 0.35,
                size = 1.8,
                colour = point_col) +
    # Prediction line
    geom_line(linewidth = 1.1, color = line_col) +
    
    # Confidence ribbon
    geom_ribbon(
      aes(ymin = conf.low, ymax = conf.high),
      fill = ribbon_fill,
      alpha = 0.30,
      color = NA
    ) +
    
    # Labels
    labs(
      x = "Mean wintering ODBA from previous year (g)",
      y = "Probability of returning to previous wintering site"
    ) +
    
    #theme_minimal(base_size = base_size) +
    
    theme(
      plot.title = element_text(size = 20, hjust = 0),
      
      axis.title.x = element_text(size = 20),  # x-axis label
      axis.title.y = element_text(size = 20),  # y-axis label
      
      axis.text.x  = element_text(size = 20),  # x tick labels
      axis.text.y  = element_text(size = 20),  # y tick labels
      
      # Legend
      legend.title = element_text(size = 18),
      legend.text  = element_text(size = 16),
      legend.key.size = unit(1.2, "cm"),   # size of legend keys
      legend.spacing.y = unit(0.3, "cm"),  # spacing between entries
      legend.position = "right",           # optional
      
      #panel.grid.minor = element_blank(),
      #panel.grid.major = element_line(colour = "grey85", linewidth = 0.4),
      axis.line = element_line(colour = "black", linewidth = 0.4),
      panel.background = element_rect(fill = "white", colour = NA),
      plot.background  = element_rect(fill = "white", colour = NA)
    )
  rp1 
  
  