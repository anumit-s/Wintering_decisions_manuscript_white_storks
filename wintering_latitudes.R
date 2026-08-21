library(dplyr)
library(lmerTest)
library(broom.mixed)
library(ggeffects)
library(ggplot2)
library(tidyr)
library(broom.mixed)
library(purrr)
library(nlme)

#prerequisites:
rc2<-readRDS("C:/Users/asaralkar/PhD/R_Stuff/Storks/rds files/hourly data wintering/VSCOR_all_ind_290825/rc2_140126.rds")


#Weights to account for decrease in number of individuals with age ----

surv_prob <- rc2 %>%
  filter(age<=7) %>% 
  group_by(age) %>%
  summarise(n_alive = n_distinct(individual)) %>%
  mutate(surv_weight = max(n_alive)/n_alive)

saveRDS(surv_prob, "C:/Users/asaralkar/PhD/R_Stuff/Storks/rds files/hourly data wintering/VSCOR_all_ind_290825/surv_prob_230226.rds")

rc2_f<- rc2 %>%  filter(age<=7) %>% 
  left_join(surv_prob, by = "age")

saveRDS(rc2_f, "C:/Users/asaralkar/PhD/R_Stuff/Storks/rds files/hourly data wintering/VSCOR_all_ind_290825/rc2_f_230226.rds")
rc2_f<- readRDS("C:/Users/asaralkar/PhD/R_Stuff/Storks/rds files/hourly data wintering/VSCOR_all_ind_290825/rc2_f_230226.rds")


#Basic stat info
lat_summary <- rc2_f %>%
  group_by(age) %>%
  summarise(
    n = sum(!is.na(win_lat)),
    mean_lat = mean(win_lat, na.rm = TRUE),
    sd_lat   = sd(win_lat, na.rm = TRUE),
    se_lat   = sd_lat / sqrt(n)
  ) %>%
  ungroup()


#LMM for distance migrated ----

d4.0<- lmer(
  total_dist_km ~ age + I(age^2) + (1| individual),
  data = rc2_f,
  weights = surv_weight
)
summary(d4.0)

saveRDS(d4.0, "C:/Users/asaralkar/PhD/R_Stuff/Storks/rds files/hourly data wintering/VSCOR_all_ind_290825/chp1_models/d4_0_230226.rds")
d4.0<- readRDS("C:/Users/asaralkar/PhD/R_Stuff/Storks/rds files/hourly data wintering/VSCOR_all_ind_290825/chp1_models/d4_0_230226.rds")

effect_sizes_d4.0 <- tidy(d4.0, effects = "fixed", conf.int = TRUE) %>%
  mutate(
    OR = exp(estimate),
    OR_low = exp(conf.low),
    OR_high = exp(conf.high),
    percent_change = (OR - 1) * 100,
    percent_low = (OR_low - 1) * 100,
    percent_high = (OR_high - 1) * 100
  )

effect_sizes_d4.0


# LMM for wintering latitude across age ----

d4<- lmer(
  win_lat ~ age + I(age^2) + (1 | individual),
  data = rc2_f,
  weights = surv_weight
)
summary(d4)

saveRDS(d4, "C:/Users/asaralkar/PhD/R_Stuff/Storks/rds files/hourly data wintering/VSCOR_all_ind_290825/chp1_models/d4_230226.rds")
d4<-readRDS("C:/Users/asaralkar/PhD/R_Stuff/Storks/rds files/hourly data wintering/VSCOR_all_ind_290825/chp1_models/d4_230226.rds")

effect_sizes_d4 <- tidy(d4, effects = "fixed", conf.int = TRUE) %>%
  mutate(
    OR = exp(estimate),
    OR_low = exp(conf.low),
    OR_high = exp(conf.high),
    percent_change = (OR - 1) * 100,
    percent_low = (OR_low - 1) * 100,
    percent_high = (OR_high - 1) * 100
  )

effect_sizes_d4


##Plotting ----
pred_wl <- ggpredict(d4, terms = "age [all]")


base_size   <- 11
line_col    <- "#2C7FB8"   # muted blue
ribbon_fill <- "#A6CEE3"   # pale CI
point_col   <- "grey55"

A1 <- ggplot(rc2_f, aes(x = age, y = win_lat)) +
  
  # Raw observations
  geom_jitter(width = 0.18,
              alpha = 0.35,
              size = 1.8,
              colour = point_col) +
  
  # Confidence ribbon
  geom_ribbon(data = pred_wl,
              aes(x = x, ymin = conf.low, ymax = conf.high),
              fill = ribbon_fill,
              alpha = 0.35,
              inherit.aes = FALSE) +
  
  # Prediction line
  geom_line(data = pred_wl,
            aes(x = x, y = predicted),
            linewidth = 1.1,
            colour = line_col,
            inherit.aes = FALSE) +
  
  # Force y-axis to include 0
  scale_y_continuous(
    limits = c(0, NA),
    expand = expansion(mult = c(0, 0.15))
  ) +
  
  labs(
    x = "Age (years)",
    y = "Wintering latitude (°)",
    title = "A"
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

A1



#selective disappearance and within-individual differences ----

rc2_f<- readRDS("C:/Users/asaralkar/PhD/R_Stuff/Storks/rds files/hourly data wintering/VSCOR_all_ind_290825/rc2_f_230226.rds")

rc2_fb<- rc2_f %>%
  dplyr::select(individual, age, win_lat) %>% 
  group_by(individual) %>% 
  mutate(lat_dev = lag(win_lat)- win_lat,
         mean_age = mean(age),
         age_dev = age - mean_age)

rc2_fb2 <- rc2_fb %>%
  filter(
    !is.na(win_lat),
    !is.na(age),
    !is.na(individual)
  )

saveRDS(rc2_fb2, "C:/Users/asaralkar/PhD/R_Stuff/Storks/rds files/hourly data wintering/VSCOR_all_ind_290825/rc2_fb2_110526.rds")
rc2_fb2<- readRDS("C:/Users/asaralkar/PhD/R_Stuff/Storks/rds files/hourly data wintering/VSCOR_all_ind_290825/rc2_fb2_110526.rds")

m_het <- lme(
  win_lat ~ age + I(age^2),
  random  = ~ 1 | individual,
  weights = varExp(form = ~ age),
  data    = rc2_fb2,
  method  = "REML"
)

m_hom <- lme(
  win_lat ~ age + I(age^2),
  random = ~ 1 | individual,
  data   = rc2_fb2,
  method = "REML"
)
summary(m_het)
summary(m_hom)

anova(m_hom, m_het)  
