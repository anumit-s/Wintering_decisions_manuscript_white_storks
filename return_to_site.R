library(dplyr)
library(glmmTMB)
library(broom.mixed)
library(ggeffects)
library(ggplot2)

#prerequisites ----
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


#2a. reuse and age glmm ----

dists_w<- dists %>% 
  left_join(surv_prob, by = "age") %>% 
  left_join(rc2 %>%  dplyr::select(individual, age, win_lat)) %>% 
  distinct() %>% 
  filter(age<= 7)

saveRDS(dists_w, "C:/Users/asaralkar/PhD/R_Stuff/Storks/rds files/hourly data wintering/VSCOR_all_ind_290825/dists_w_ally_230326.rds")
dists_w<- readRDS("C:/Users/asaralkar/PhD/R_Stuff/Storks/rds files/hourly data wintering/VSCOR_all_ind_290825/dists_w_ally_230326.rds")


g4.1<- glmmTMB(reuse ~ age + win_lat + (1| individual),
               data = dists_w %>% filter(age<=7)%>%  filter(!is.na(win_lat)),
               family = binomial,
               weights = surv_weight
)
summary(g4.1)

saveRDS(g4.1, "C:/Users/asaralkar/PhD/R_Stuff/Storks/rds files/hourly data wintering/VSCOR_all_ind_290825/chp1_models/g4.1_ally_230326.rds")
g4.1<-readRDS("C:/Users/asaralkar/PhD/R_Stuff/Storks/rds files/hourly data wintering/VSCOR_all_ind_290825/chp1_models/g4.1_ally_230326.rds")

effect_sizes_g4.1 <- tidy(g4.1, effects = "fixed", conf.int = TRUE) %>%
  mutate(
    OR = exp(estimate),
    OR_low = exp(conf.low),
    OR_high = exp(conf.high),
    percent_change = (OR - 1) * 100,
    percent_low = (OR_low - 1) * 100,
    percent_high = (OR_high - 1) * 100
  )

effect_sizes_g4.1


##Plotting ----

# Predicted probabilities from g4.1a
pred_e0 <- ggpredict(
  g4.1,
  terms = c("age [2:7]"),
  bias_correction = TRUE
)

base_size   <- 11
line_col    <- "#2C7FB8"   # muted blue
ribbon_fill <- "#A6CEE3"   # pale CI
point_col   <- "grey55"

B2 <- ggplot(dists_w %>% filter(age <= 7), aes(x = age, y = reuse)) +
  
  # Raw observations
  geom_jitter(width = 0.18,
              height = 0.05,
              alpha = 0.35,
              size = 1.8,
              colour = point_col) +
  
  # Confidence ribbon
  geom_ribbon(data = pred_e0,
              aes(x = x, ymin = conf.low, ymax = conf.high),
              fill = ribbon_fill,
              alpha = 0.35,
              inherit.aes = FALSE) +
  
  # Prediction line
  geom_line(data = pred_e0,
            aes(x = x, y = predicted),
            linewidth = 1.1,
            colour = line_col,
            inherit.aes = FALSE) +
  
  labs(
    x = "Age (years)",
    y = "Probability of reusing known sites",
    title = "B"
  ) +
  
  theme_minimal(base_size = base_size) +
  
  theme(
    plot.title = element_text(size = 12, hjust = 0),
    axis.title = element_text(face = "plain"),
    panel.grid.minor = element_blank(),
    panel.grid.major = element_line(colour = "grey85", linewidth = 0.4),
    axis.line = element_line(colour = "black", linewidth = 0.4),
    panel.background = element_rect(fill = "white", colour = NA),
    plot.background  = element_rect(fill = "white", colour = NA)
  )
B2


#Probability of returning to stopovers instead of winteinrg sites across age ----

dists_2<- dists_w %>% 
  mutate(win_reuse = ifelse(reuse_type == "win_reuse", 1, 0),
         so_reuse = ifelse(reuse_type == "so_reuse", 1, 0))%>% 
  left_join(rc2 %>%  dplyr::select(individual, age, win_lat)) %>% 
  filter(age<= 7)

saveRDS(dists_2, "C:/Users/asaralkar/PhD/R_Stuff/Storks/rds files/hourly data wintering/VSCOR_all_ind_290825/dists_2_ally_230326.rds")

dists_2<- readRDS("C:/Users/asaralkar/PhD/R_Stuff/Storks/rds files/hourly data wintering/VSCOR_all_ind_290825/dists_2_ally_230326.rds")

g4r.1<- glmmTMB(so_reuse ~ age + win_lat + (1|individual),
                data = dists_2 %>%  filter(age<=7) %>% filter(reuse_type != "no_reuse")%>%  filter(!is.na(win_lat)),
                family = binomial,
                weights = surv_weight)
summary(g4r.1)

saveRDS(g4r.1, "C:/Users/asaralkar/PhD/R_Stuff/Storks/rds files/hourly data wintering/VSCOR_all_ind_290825/chp1_models/g4r.1_allyr_230326.rds")
g4r.1<- readRDS("C:/Users/asaralkar/PhD/R_Stuff/Storks/rds files/hourly data wintering/VSCOR_all_ind_290825/chp1_models/g4r.1_allyr_230326.rds")

effect_sizes_g4r.1 <- tidy(g4r.1, effects = "fixed", conf.int = TRUE) %>%
  mutate(
    OR = exp(estimate),
    OR_low = exp(conf.low),
    OR_high = exp(conf.high),
    percent_change = (OR - 1) * 100,
    percent_low = (OR_low - 1) * 100,
    percent_high = (OR_high - 1) * 100
  )

effect_sizes_g4r.1

##Plotting ----

pred_b3 <- ggpredict(g4r.1, terms = "age [2:7]", bias_correction = TRUE)


base_size   <- 11
line_col    <- "#2C7FB8"   # muted blue
ribbon_fill <- "#A6CEE3"   # pale CI
point_col   <- "grey55"

B3 <- ggplot(dists_2 %>% filter(age <= 7), aes(x = age, y = so_reuse)) +
  
  # Raw observations
  geom_jitter(width = 0.18,
              height = 0.05,
              alpha = 0.35,
              size = 1.8,
              colour = point_col) +
  
  # Confidence ribbon
  geom_ribbon(data = pred_b3,
              aes(x = x, ymin = conf.low, ymax = conf.high),
              fill = ribbon_fill,
              alpha = 0.35,
              inherit.aes = FALSE) +
  
  # Prediction line
  geom_line(data = pred_b3,
            aes(x = x, y = predicted),
            linewidth = 1.1,
            colour = line_col,
            inherit.aes = FALSE) +
  
  labs(
    x = "Age (years)",
    y = "Probability of overwintering at stopover sites",
    title = "C"
  ) +
  
  theme_minimal(base_size = base_size) +
  
  theme(
    plot.title = element_text(size = 12, hjust = 0),
    axis.title = element_text(face = "plain"),
    panel.grid.minor = element_blank(),
    panel.grid.major = element_line(colour = "grey85", linewidth = 0.4),
    axis.line = element_line(colour = "black", linewidth = 0.4),
    panel.background = element_rect(fill = "white", colour = NA),
    plot.background  = element_rect(fill = "white", colour = NA)
  )
B3