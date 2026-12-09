library(dplyr)
library(glmmTMB)
library(broom.mixed)
library(ggeffects)
library(ggplot2)

#prerequisites ----
remove<- c("Alwin....E0341..e.obs.8636.", "Joni...11877.AEF30", "Enaitsirhc...DER.AN444..eobs.4363.", "Olli...DER.A1P74..e.obs.6382.", "Jockel.....DER.AX274..eobs.5527.", "Borni.II.....DER.AX351..eobs.3076.", "Lina.ABA63..ebos.9679.", "Muffine...DER.AN922..eobs.3921.", "Susi.AAY40..eobs.9668.")

dist_tw<- readRDS("C:/Users/asaralkar/PhD/R_Stuff/Storks/rds files/hourly data wintering/VSCOR_all_ind_290825/dist_new_allyrs_230326") #all win
dist_t2<- readRDS("C:/Users/asaralkar/PhD/R_Stuff/Storks/rds files/hourly data wintering/VSCOR_all_ind_290825/dist_t2_sowin_allyrs_230326")


rc2<-readRDS("C:/Users/asaralkar/PhD/R_Stuff/Storks/rds files/hourly data wintering/VSCOR_all_ind_290825/rc2_140126.rds")
surv_prob<-readRDS("C:/Users/asaralkar/PhD/R_Stuff/Storks/rds files/hourly data wintering/VSCOR_all_ind_290825/surv_prob_230226.rds")

#compute reuse: wintering and stopover together ----

dist_new<- dist_tw %>% 
  left_join(rc2 %>%  dplyr::select(individual, age, win_site, win_lat), by = c("individual", "age")) %>% 
  filter(!individual %in% remove) %>% 
  group_by(individual, age) %>%
  arrange(dist_km) %>% 
  slice(1) %>% 
  dplyr::select( -prev_age)

dist_t2_new<- dist_t2 %>% 
  group_by(individual, age) %>% 
  arrange(individual, age, min_dist_km) %>% 
  slice(1) %>% 
  dplyr::select(-so_age)

dists<- dist_new %>% 
  left_join(dist_t2_new, by = c("individual", "age")) %>% 
  dplyr::select(individual, age, min_dist_km, dist_km) %>% 
  mutate(reuse = ifelse((min_dist_km <= 10 | dist_km <= 10), 1, 0)) %>% 
  filter(!is.na(reuse)) %>% 
  rename(win_dist = dist_km,
         so_dist = min_dist_km) %>% 
  mutate(reuse_type = as.factor(case_when( win_dist >10 & so_dist >10 ~ "no_reuse",
                                           win_dist <=10   ~ "win_reuse",
                                           so_dist <=10 & win_dist>0  ~ "so_reuse",
                                           TRUE ~ "Oops")))

saveRDS(dists, "C:/Users/asaralkar/PhD/R_Stuff/Storks/rds files/hourly data wintering/VSCOR_all_ind_290825/dists_allyr_230326.rds")


#2a. reuse and age ----

dists_w<- dists %>% 
  #left_join(surv_prob, by = "age") %>% 
  left_join(rc2 %>%  dplyr::select(individual, age, win_lat)) %>% 
  distinct() %>% 
  filter(age<= 7) |> 
  group_by(individual) |> 
  mutate(max_age = max(age))

saveRDS(dists_w, "C:/Users/asaralkar/PhD/R_Stuff/Storks/rds files/hourly data wintering/VSCOR_all_ind_290825/dists_w_ally_230326.rds")
dists_w<- readRDS("C:/Users/asaralkar/PhD/R_Stuff/Storks/rds files/hourly data wintering/VSCOR_all_ind_290825/dists_w_ally_230326.rds")

#Model for odds of returning to any familiar site ----

m_reuse_so_ws<- glmmTMB(reuse ~ age + win_lat + max_age + 
                 (1| individual),
               data = dists_w %>% filter(age<=7)%>%  filter(!is.na(win_lat)) |>  filter(individual != "Angelo...7995.A2Z72"),
               family = binomial
)
summary(m_reuse_so_ws)

saveRDS(m_reuse_so_ws, "C:/Users/asaralkar/PhD/R_Stuff/Storks/rds files/hourly data wintering/VSCOR_all_ind_290825/chp1_models/Revised/m_reuse_so_ws_181126.rds")


#Probability of returning to stopovers instead of winteinrg sites across age ----

dists_2<- dists_w %>% 
  mutate(win_reuse = ifelse(reuse_type == "win_reuse", 1, 0),
         so_reuse = ifelse(reuse_type == "so_reuse", 1, 0))%>% 
  left_join(rc2 %>%  dplyr::select(individual, age, win_lat)) %>% 
  filter(age<= 7)

saveRDS(dists_2, "C:/Users/asaralkar/PhD/R_Stuff/Storks/rds files/hourly data wintering/VSCOR_all_ind_290825/dists_2_ally_230326.rds")

dists_2<- readRDS("C:/Users/asaralkar/PhD/R_Stuff/Storks/rds files/hourly data wintering/VSCOR_all_ind_290825/dists_2_ally_230326.rds")

#Model for odds of returning to stopovers instead of wintering sites ----
m_reuse_so<- glmmTMB(so_reuse ~ age + win_lat + max_age +
                       (1|individual),
                data = dists_2 %>% filter(reuse_type != "no_reuse")%>%  filter(!is.na(win_lat)),
                family = binomial)
summary(m_reuse_so)

saveRDS(m_reuse_so, "C:/Users/asaralkar/PhD/R_Stuff/Storks/rds files/hourly data wintering/VSCOR_all_ind_290825/chp1_models/Revised/m_reuse_so_181126.rds")
