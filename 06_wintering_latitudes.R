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
  #left_join(surv_prob, by = "age") |> 
  group_by(individual) |> 
  mutate(max_age = max(age))

saveRDS(rc2_f, "C:/Users/asaralkar/PhD/R_Stuff/Storks/rds files/hourly data wintering/VSCOR_all_ind_290825/rc2_f_230226.rds")
rc2_f<- readRDS("C:/Users/asaralkar/PhD/R_Stuff/Storks/rds files/hourly data wintering/VSCOR_all_ind_290825/rc2_f_230226.rds") |> 
  ungroup() |> 
  mutate(
    age_z = as.numeric(scale(age)),
    age_z2 = age_z^2,
    iy = paste0(individual, "_", age)
  ) |> 
  filter(!iy %in% c("Mogli...DER.AW534..e.obs.6386._7", "Kassanova.A6W33..eobs.8007._6") )
  
rc2_fb<- rc2_f %>%
  dplyr::select(individual, age, win_lat, max_age, total_dist_km, mig_displ_km, n_missing_days) %>% 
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
rc2_fb2<- readRDS("C:/Users/asaralkar/PhD/R_Stuff/Storks/rds files/hourly data wintering/VSCOR_all_ind_290825/rc2_fb2_110526.rds") |> 
  mutate(
    age_z = as.numeric(scale(age)),
    age_z2 = age_z^2,
    iy = paste0(individual, "_", age),
    str_route = mig_displ_km/total_dist_km
  ) |> 
  filter(!iy %in% c("Mogli...DER.AW534..e.obs.6386._7", "Kassanova.A6W33..eobs.8007._6", "Angelo...7995.A2Z72_2") )

esquisse::esquisser(rc2_fb2, viewer = "browser")


#Basic stat info
lat_summary <- rc2_fb2 %>%
  group_by(age) %>%
  summarise(
    n = sum(!is.na(win_lat)),
    mean_lat = mean(win_lat, na.rm = TRUE),
    sd_lat   = sd(win_lat, na.rm = TRUE),
    se_lat   = sd_lat / sqrt(n)
  ) %>%
  ungroup()


#Model for distance migrated ----

m_dist_mig <- glmmTMB(
  total_dist_km ~
    age_z + I(age_z^2) +
    max_age + n_missing_days +
    (1 | individual) ,
  family = tweedie(link = "log"),
  data = rc2_fb2
)

summary(m_dist_mig)

saveRDS(m_dist_mig, "C:/Users/asaralkar/PhD/R_Stuff/Storks/rds files/hourly data wintering/VSCOR_all_ind_290825/chp1_models/Revised/m_dist_mig_181126.rds")

# Model for wintering latitude across age ----

m_het <- lme(
  win_lat ~ age_z + I(age_z^2) + max_age,
  random  = ~ 1 | individual,
  weights = varComb(varExp(form = ~ age), varIdent(form = ~1|as.factor(max_age))),
  data    = rc2_fb2,
  method  = "REML"
)
summary(m_het)

saveRDS(m_het, "C:/Users/asaralkar/PhD/R_Stuff/Storks/rds files/hourly data wintering/VSCOR_all_ind_290825/chp1_models/Revised/m_het_181126.rds")
m_het<- readRDS("C:/Users/asaralkar/PhD/R_Stuff/Storks/rds files/hourly data wintering/VSCOR_all_ind_290825/chp1_models/Revised/m_het_181126.rds")

m_hom <- lme(
  win_lat ~ age_z + I(age_z^2) + max_age,
  random = ~ 1 | individual,
  data   = rc2_fb2,
  method = "REML"
)
summary(m_hom)

saveRDS(m_hom, "C:/Users/asaralkar/PhD/R_Stuff/Storks/rds files/hourly data wintering/VSCOR_all_ind_290825/chp1_models/Revised/m_hom_181126.rds")
#m_hom<- readRDS("C:/Users/asaralkar/PhD/R_Stuff/Storks/rds files/hourly data wintering/VSCOR_all_ind_290825/chp1_models/Revised/m_hom_181126.rds")

m_an<- anova(m_hom, m_het)  
m_an
saveRDS(m_an, "C:/Users/asaralkar/PhD/R_Stuff/Storks/rds files/hourly data wintering/VSCOR_all_ind_290825/chp1_models/Revised/m_an_181126.rds")


#modifications for m_het:

# no max_age

m_het_age <- update(
  m_het,
  weights = varExp(form = ~ age)
)
summary(m_het_age)

anova(m_het_age, m_het)
#m_het is better


#is selective disappearance the reason behind decreasing variability?
# Without max_age-dependent residual variance
coef(
  m_het_age$modelStruct$varStruct,
  unconstrained = FALSE
)

# With max_age-dependent residual variance
coef(
  m_het$modelStruct$varStruct,
  unconstrained = FALSE
)



#plot for wintering latitudes across age:

ggplot(rc2_fb2) +
  aes(
    x = age,
    y = win_lat,
    colour = individual
  ) +
  geom_point(
    size = 4
  ) +
  geom_line(linewidth = 1.5) +
  scale_color_hue(direction = 1) +
  scale_y_continuous(
    limits = c(0, 55),
    breaks = seq(0, 55, 10)
  ) +
  labs(
    x = "Age (years)",
    y = "Wintering latitude (degrees N)"
  ) +
  theme_classic(base_size = 14) +
  theme(
    legend.position = "none",
    axis.title = element_text(face = "plain", size = 18),
    axis.text = element_text(size = 14),
    axis.line = element_line(colour = "black", linewidth = 1),
    panel.background = element_rect(fill = "white", colour = NA),
    plot.background  = element_rect(fill = "white", colour = NA)
  )


rc2_plot <- rc2_fb2 |>
  ungroup() |>
  mutate(
    ind_num = match(individual, unique(individual)),
    facet_group = paste("Group", ceiling(ind_num / 20)),
    colour_id = factor((ind_num - 1) %% 20 + 1)
  )
pal <- Polychrome::palette36.colors(20)

rc2_plot |>
  group_by(facet_group) |>
  summarise(
    n_individuals = n_distinct(individual)
  )


ggplot(rc2_plot) +
  aes(
    x = age,
    y = win_lat,
    colour = colour_id,
    #shape = facet_group,
    group = individual
  ) +
  geom_point(size = 4) +
  geom_line(linewidth = 1.5) +
  scale_colour_manual(values = unname(pal)) +
  scale_x_continuous(breaks = 1:7) +
  scale_y_continuous(
    limits = c(0, 55),
    breaks = seq(0, 55, 10)
  ) +
  facet_wrap(~ facet_group, ncol = 3) +
  labs(
    x = "Age (years)",
    y = "Wintering latitude (degrees N)"
  ) +
  theme_classic(base_size = 14) +
  theme(
    legend.position = "none",
    axis.title = element_text(face = "plain", size = 18),
    axis.text = element_text(size = 14),
    axis.line = element_line(colour = "black", linewidth = 1),
    panel.background = element_rect(fill = "white", colour = NA),
    plot.background = element_rect(fill = "white", colour = NA),
    strip.background = element_blank(),
    strip.text = element_text(size = 16),
    panel.spacing = unit(1.5, "lines")
  )
