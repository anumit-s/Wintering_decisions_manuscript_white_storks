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
rev<-readRDS("C:/Users/asaralkar/PhD/R_Stuff/Storks/rds files/hourly data wintering/VSCOR_all_ind_290825/rsf_rev_090426.rds")

#GLMM for probability of revisiting familiar locations across age and habitat types

re1.2a<- glmmTMB(reused_pt ~ lulc2 + age + (1+ age|individual),
                 data = rev %>% 
                   filter(age %in%  c(2:7)) %>% 
                   filter(!is.na(reused_pt)),
                 family = binomial(link = "logit"),
                 weights = surv_weight
)

summary(re1.2a)

saveRDS(re1.2a, "C:/Users/asaralkar/PhD/R_Stuff/Storks/rds files/hourly data wintering/VSCOR_all_ind_290825/chp1_models/re1.2a_allyr_230326.rds")
re1.2a<- readRDS("C:/Users/asaralkar/PhD/R_Stuff/Storks/rds files/hourly data wintering/VSCOR_all_ind_290825/chp1_models/re1.2a_allyr_230326.rds")

effect_sizes_re1.2a <- tidy(re1.2a, effects = "fixed", conf.int = TRUE) %>%
  mutate(
    OR = exp(estimate),
    OR_low = exp(conf.low),
    OR_high = exp(conf.high),
    percent_change = (OR - 1) * 100,
    percent_low = (OR_low - 1) * 100,
    percent_high = (OR_high - 1) * 100
  )

effect_sizes_re1.2a


##Plotting ----

# Generate predicted probabilities across age for each land-cover
pred_n <- ggpredict(re1.2a, terms = "age [2:7]")

set.seed(42)
# Sample raw data for plotting jitter (if needed)
sampled_data_rev <- rev %>% 
  filter(age  %in%  c(2:7)) %>%
  group_by(age) %>% 
  slice_sample(n = 20) %>%    # sample 50 points per age/group
  ungroup() %>% 
  mutate(reused_pt = as.numeric(reused_pt),
         reused_pt = ifelse(reused_pt == 1, 0 ,1))


#Plot age

base_size   <- 11
point_col = "grey40"
line_col = "purple"

Enew <- ggplot(pred_n, aes(x = x, y = predicted)) +
  
  # Raw jittered points
  geom_jitter(data = sampled_data_rev,
              aes(x = age, y = reused_pt),
              width = 0.18,
              height = 0.05,
              alpha = 0.35,
              size = 1.8,
              colour = point_col) +
  # Prediction line
  geom_line(linewidth = 1.1, color = line_col) +
  
  # Confidence ribbon
  geom_ribbon(
    aes(ymin = conf.low, ymax = conf.high),
    fill = line_col,
    alpha = 0.25,
    color = NA
  ) +
  
  scale_y_continuous(
    limits = c(0, 1),
    expand = expansion(mult = c(0, 0.02))
  ) +
  
  # Labels
  labs(
    x = "Age",
    y = "Probability of revisiting known locations",
    title = "B"
  ) +
  
  #theme_minimal(base_size = base_size) +
  
  theme(
    plot.title = element_text(size = 20, hjust = 0),
    
    axis.title.x = element_text(size = 20),  # x-axis label
    axis.title.y = element_text(size = 20),  # y-axis label
    
    axis.text.x  = element_text(size = 20),  # x tick labels
    axis.text.y  = element_text(size = 20),  # y tick labels
    
    #panel.grid.minor = element_blank(),
    #panel.grid.major = element_line(colour = "grey85", linewidth = 0.4),
    axis.line = element_line(colour = "black", linewidth = 0.4),
    panel.background = element_rect(fill = "white", colour = NA),
    plot.background  = element_rect(fill = "white", colour = NA)
  )

Enew



# Generate predicted probabilities across age for each land-cover
preds <- ggpredict(re1.2a, terms = "lulc2", 
                   bias_correction = TRUE)


# Plot lulc2

base_size   <- 11

landcover_colors <- c(
  Rangeland = "#35B779",   # green
  Other     = "gray20",   # blue
  Landfill = "#440154",   # dark purple
  Crops    = "#FDE725"    # yellow
)

E1 <- ggplot(
  preds,
  aes(
    x = factor(x, levels = c("Crops", "Landfill",  "Other", "Rangeland")),
    y = predicted
  )
) +
  
  # Raw jittered points
  geom_jitter(
    data = sampled_data_rev,
    aes(
      x = factor(lulc2,
                 levels = c("Crops", "Landfill", "Other", "Rangeland")),
      y = reused_pt,
      colour = lulc2
    ),
    width = 0.18,
    height = 0.05,
    alpha = 0.35,
    size = 1.8
  ) +
  
  geom_point(
    aes(colour = x),
    size = 3
  ) +
  
  geom_errorbar(
    aes(
      ymin = conf.low,
      ymax = conf.high,
      colour = x
    ),
    width = 0.15
  )+
  
  # Labels
  labs(
    x = "Landcover type",
    y = "Probability of revisiting known locations",
    color = "Landcover type",
    title = "C"
  ) +
  
  scale_color_manual(values = landcover_colors) +
  scale_fill_manual(values = landcover_colors) +
  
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
E1