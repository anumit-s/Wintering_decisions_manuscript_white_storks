  library(dplyr)
  library(glmmTMB)
  library(ggeffects)
  library(ggplot2)
  library(patchwork)
  library(broom.mixed)
  library(forcats)
  library(terra)
  library(tmap)
  library(sf)

rc2<-readRDS("C:/Users/asaralkar/PhD/R_Stuff/Storks/rds files/hourly data wintering/VSCOR_all_ind_290825/rc2_140126.rds")

dists_2<- readRDS("C:/Users/asaralkar/PhD/R_Stuff/Storks/rds files/hourly data wintering/VSCOR_all_ind_290825/dists_2_ally_230326.rds")

rsf_w<-readRDS("C:/Users/asaralkar/PhD/R_Stuff/Storks/rds files/hourly data wintering/VSCOR_all_ind_290825/rsf_w_allyr_230326.rds")


# 3. reuse rsf----

rsf_reused<- rsf_w %>%
  semi_join(dists_2 %>%  filter(reuse_type != "no_reuse"), by = c("individual", "age")) %>% 
  left_join(dists_2 %>%  dplyr::select(individual, age, reuse_type) %>%  distinct(), by = c("individual", "age"))

saveRDS(rsf_reused, "C:/Users/asaralkar/PhD/R_Stuff/Storks/rds files/hourly data wintering/VSCOR_all_ind_290825/rsf_reused_allyr_230326.rds")
rsf_reused<- readRDS("C:/Users/asaralkar/PhD/R_Stuff/Storks/rds files/hourly data wintering/VSCOR_all_ind_290825/rsf_reused_allyr_230326.rds")


#Revisitation ----

#How likely are birds to frquent sites that they visited in past years

rev<- rsf_reused %>% 
  filter(used == 1) %>% 
  filter(age %in%  c(2:7))

saveRDS(rev, "C:/Users/asaralkar/PhD/R_Stuff/Storks/rds files/hourly data wintering/VSCOR_all_ind_290825/rsf_rev_090426.rds")
rev<-readRDS("C:/Users/asaralkar/PhD/R_Stuff/Storks/rds files/hourly data wintering/VSCOR_all_ind_290825/rsf_rev_090426.rds") |> 
  group_by(individual) |> 
  mutate(max_age = max(age))

#Model for odds of revisiting familiar locations across age and habitat types ----

m_revisit<- glmmTMB(reused_pt ~ lulc2 + age + max_age +
                      (1+ age|individual),
                 data = rev %>% 
                   filter(!is.na(reused_pt)),
                 family = binomial(link = "logit")
)

summary(m_revisit)

saveRDS(m_revisit, "C:/Users/asaralkar/PhD/R_Stuff/Storks/rds files/hourly data wintering/VSCOR_all_ind_290825/chp1_models/Revised/m_revisit_181126.rds")
