#packages ----
library(dplyr)
library(tibble)
library(glmmTMB)
library(performance)
library(flextable)
library(nlme)
library(ggplot2)
library(broom.mixed)
library(ggeffects)
library(ggdist)



#load models
m_dist_cons_win<- readRDS("C:/Users/asaralkar/PhD/R_Stuff/Storks/rds files/hourly data wintering/VSCOR_all_ind_290825/chp1_models/Revised/m_dist_cons_win_181126.rds")
m_dist_mig<- readRDS( "C:/Users/asaralkar/PhD/R_Stuff/Storks/rds files/hourly data wintering/VSCOR_all_ind_290825/chp1_models/Revised/m_dist_mig_181126.rds")
m_winlat<- readRDS( "C:/Users/asaralkar/PhD/R_Stuff/Storks/rds files/hourly data wintering/VSCOR_all_ind_290825/chp1_models/Revised/m_winlat_181126.rds")
m_het<- readRDS( "C:/Users/asaralkar/PhD/R_Stuff/Storks/rds files/hourly data wintering/VSCOR_all_ind_290825/chp1_models/Revised/m_het_181126.rds")
m_hom<- readRDS( "C:/Users/asaralkar/PhD/R_Stuff/Storks/rds files/hourly data wintering/VSCOR_all_ind_290825/chp1_models/Revised/m_hom_181126.rds")
m_reuse_so_ws<- readRDS( "C:/Users/asaralkar/PhD/R_Stuff/Storks/rds files/hourly data wintering/VSCOR_all_ind_290825/chp1_models/Revised/m_reuse_so_ws_181126.rds")
m_reuse_so<- readRDS( "C:/Users/asaralkar/PhD/R_Stuff/Storks/rds files/hourly data wintering/VSCOR_all_ind_290825/chp1_models/Revised/m_reuse_so_181126.rds")
m_revisit<- readRDS( "C:/Users/asaralkar/PhD/R_Stuff/Storks/rds files/hourly data wintering/VSCOR_all_ind_290825/chp1_models/Revised/m_revisit_181126.rds")
m_winODBA<- readRDS( "C:/Users/asaralkar/PhD/R_Stuff/Storks/rds files/hourly data wintering/VSCOR_all_ind_290825/chp1_models/Revised/m_winODBA_181126.rds")
m_payoffs<- readRDS("C:/Users/asaralkar/PhD/R_Stuff/Storks/rds files/hourly data wintering/VSCOR_all_ind_290825/chp1_models/Revised/m_payoffs_181126.rds")


# 1. m_consdistwin ----


newdat <- data.frame(
  age = 1:7,
  win_lat = mean(dist_m$win_lat, na.rm = TRUE),
  total_dist_km_sc = 0,
  max_age = mean(dist_m$max_age, na.rm = TRUE)
)

# Predictions and standard errors on the link scale
pred <- predict(
  m_dist_cons_win,
  newdata = newdat,
  type = "link",
  se.fit = TRUE,
  re.form = NA
)

newdat <- newdat %>%
  mutate(
    pred_km = exp(pred$fit),
    
    lower_ci = exp(pred$fit - 1.96 * pred$se.fit),
    upper_ci = exp(pred$fit + 1.96 * pred$se.fit),
    
    change_km = pred_km - lag(pred_km),
    
    pct_change = 100 * (
      pred_km / lag(pred_km) - 1
    )
  )

print(newdat)

#diff between y1 and y5
newdat %>%
  summarise(
    dist_age1 = pred_km[age == 1],
    dist_age7 = pred_km[age == 7],
    
    absolute_change_km = dist_age7 - dist_age1,
    
    percentage_change = 100 * (
      dist_age7 / dist_age1 - 1
    )
  )

#'changes from 543.27 in year 1 to 38.26 in year 7.

##table ----

model <- m_dist_cons_win

# 1. Fixed effects

coef_mat <- summary(model)$coefficients$cond

fixed_tab <- as.data.frame(coef_mat) %>%
  rownames_to_column("Parameter") %>%
  rename(
    beta = Estimate,
    SE = `Std. Error`,
    z = `z value`,
    p = `Pr(>|z|)`
  ) %>%
  mutate(
    lower = beta - 1.96 * SE,
    upper = beta + 1.96 * SE,
    
    effect = exp(beta),
    effect_lower = exp(lower),
    effect_upper = exp(upper),
    
    Parameter = dplyr::recode(
      Parameter,
      "(Intercept)" = "Intercept",
      "age" = "Age",
      "win_lat" = "Wintering latitude",
      "total_dist_km_sc" = "Total distance (scaled)",
      "max_age" = "Maximum observed age"
    ),
    
    Estimate = sprintf("%.3f", beta),
    SE = sprintf("%.3f", SE),
    
    `exp(beta) [95% CI]` = if_else(
      Parameter == "Intercept",
      "—",
      sprintf(
        "%.3f [%.3f, %.3f]",
        effect, effect_lower, effect_upper
      )
    ),
    
    `p-value` = if_else(
      p < 0.001,
      "<0.001",
      sprintf("%.3f", p)
    )
  ) %>%
  dplyr::select(
    Parameter,
    Estimate,
    SE,
    `exp(beta) [95% CI]`,
    `p-value`
  )


# 2. Random effects

vc <- VarCorr(model)$cond$individual

re_var <- as.numeric(vc[1, 1])
re_sd <- sqrt(re_var)

random_tab <- tibble(
  Parameter = c(
    "Random effects",
    "Individual intercept variance",
    "Individual intercept SD"
  ),
  Estimate = c(
    "",
    sprintf("%.3f", re_var),
    sprintf("%.3f", re_sd)
  ),
  SE = "",
  `exp(beta) [95% CI]` = "",
  `p-value` = ""
)


# 3. Marginal and conditional R-squared

r2 <- performance::r2_nakagawa(model)

r2_m <- as.numeric(r2$R2_marginal)
r2_c <- as.numeric(r2$R2_conditional)


# 4. Sample sizes and model information

mf <- model.frame(model)

n_obs <- nobs(model)
n_ind <- n_distinct(mf$individual)

model_tab <- tibble(
  Parameter = c(
    "Model information",
    "Observations",
    "Individuals",
    "Marginal R2",
    "Conditional R2",
    "AIC",
    "BIC",
    "Tweedie dispersion"
  ),
  
  Estimate = c(
    "",
    as.character(n_obs),
    as.character(n_ind),
    sprintf("%.3f", r2_m),
    sprintf("%.3f", r2_c),
    sprintf("%.1f", AIC(model)),
    sprintf("%.1f", BIC(model)),
    sprintf("%.2f", sigma(model))
  ),
  
  SE = "",
  `exp(beta) [95% CI]` = "",
  `p-value` = ""
)


# 5. Combine into one publication table

publication_table <- bind_rows(
  fixed_tab,
  random_tab,
  model_tab
)

print(publication_table, n = Inf)


# 6. Format and export to Word

ft <- flextable(publication_table) %>%
  theme_booktabs() %>%
  bold(
    i = ~ Parameter %in% c(
      "Random effects",
      "Model information"
    )
  ) %>%
  autofit() %>%
  add_footer_lines(
    "Tweedie GLMM with log link. Exponentiated coefficients represent multiplicative changes in expected distance. Confidence intervals are approximate 95% Wald intervals. Marginal and conditional R2 were calculated using Nakagawa's method."
  )

save_as_docx(
  ft,
  path = "C:/Users/asaralkar/PhD/R_Stuff/Storks/rds files/hourly data wintering/VSCOR_all_ind_290825/chp1_models/Revised/Tables/m_conswindist201126.docx"
)

ft




# 2. m_dist_mig ----

## table (m_dist_mig) ----

library(dplyr)
library(broom.mixed)
library(flextable)
library(performance)
library(glmmTMB)

# 1. Fixed effects
fix <- broom.mixed::tidy(
  m_dist_mig,
  effects = "fixed",
  component = "cond",
  conf.int = TRUE,
  conf.method = "Wald"
) %>%
  mutate(
    Parameter = dplyr::recode(
      term,
      "(Intercept)" = "Intercept",
      "age_z" = "Age (standardised)",
      "I(age_z^2)" = "Age² (standardised age squared)",
      "max_age" = "Maximum age",
      "n_missing_days" = "Number of missing days"
    ),
    Estimate = sprintf("%.3f", estimate),
    SE = sprintf("%.3f", std.error),
    `95% CI` = sprintf(
      "[%.3f, %.3f]",
      conf.low, conf.high
    ),
    `Multiplicative effect (95% CI)` = sprintf(
      "%.2f [%.2f, %.2f]",
      exp(estimate),
      exp(conf.low),
      exp(conf.high)
    ),
    `p-value` = ifelse(
      p.value < 0.001,
      "<0.001",
      sprintf("%.3f", p.value)
    )
  ) %>%
  dplyr::select(
    Parameter,
    Estimate,
    SE,
    `95% CI`,
    `Multiplicative effect (95% CI)`,
    `p-value`
  )


# 2. Random effects and dispersion
vc <- VarCorr(m_dist_mig)$cond$individual

# Individual intercept SD
sd_ind <- sqrt(vc[1, 1])

# Tweedie dispersion parameter
phi <- sigma(m_dist_mig)

# Tweedie power parameter
power <- as.numeric(
  glmmTMB::family_params(m_dist_mig)
)

random <- tibble(
  Parameter = c(
    "Individual intercept SD (log scale)",
    "Tweedie dispersion parameter",
    "Tweedie power parameter"
  ),
  Estimate = sprintf(
    "%.3f",
    c(sd_ind, phi, power)
  ),
  SE = "",
  `95% CI` = "",
  `Multiplicative effect (95% CI)` = "",
  `p-value` = ""
)


# 3. Model statistics
r2 <- performance::r2_nakagawa(m_dist_mig)

stats <- tibble(
  Parameter = c(
    "Marginal R²",
    "Conditional R²",
    "Observations",
    "Individuals",
    "AIC",
    "BIC",
    "Log-likelihood"
  ),
  Estimate = c(
    sprintf("%.3f", r2$R2_marginal),
    sprintf("%.3f", r2$R2_conditional),
    as.character(nobs(m_dist_mig)),
    as.character(
      length(unique(
        model.frame(m_dist_mig)$individual
      ))
    ),
    sprintf("%.1f", AIC(m_dist_mig)),
    sprintf("%.1f", BIC(m_dist_mig)),
    sprintf("%.1f", as.numeric(logLik(m_dist_mig)))
  ),
  SE = "",
  `95% CI` = "",
  `Multiplicative effect (95% CI)` = "",
  `p-value` = ""
)


# 4. Section headers
section <- function(label) {
  tibble(
    Parameter = label,
    Estimate = "",
    SE = "",
    `95% CI` = "",
    `Multiplicative effect (95% CI)` = "",
    `p-value` = ""
  )
}


# 5. Combine
tab <- bind_rows(
  section("Fixed effects"),
  fix,
  section("Random effects and dispersion"),
  random,
  section("Model statistics"),
  stats
)


# 6. Publication-ready table
ft <- flextable(tab) %>%
  theme_booktabs() %>%
  bold(
    i = which(tab$Parameter %in% c(
      "Fixed effects",
      "Random effects and dispersion",
      "Model statistics"
    )),
    j = 1,
    bold = TRUE
  ) %>%
  autofit() %>%
  add_footer_lines(
    paste(
      "Tweedie GLMM with log link.",
      "Response variable: total migration distance (km).",
      "Age was standardised prior to model fitting.",
      "Multiplicative effects are exponentiated coefficients.",
      "The effect of age depends jointly on the linear",
      "and quadratic age terms.",
      "95% confidence intervals are Wald intervals.",
      "Individual intercept SD is on the log scale.",
      "The Tweedie dispersion and power parameters",
      "describe the mean-variance relationship."
    )
  )


# View table
ft


# 7. Export to Word
save_as_docx(
  ft,
  path = "C:/Users/asaralkar/PhD/R_Stuff/Storks/rds files/hourly data wintering/VSCOR_all_ind_290825/chp1_models/Revised/Tables/m_dist_mig_301126.docx"
)

# 3. m_hom ----


##table ----


model <- m_hom

# Fixed effects
coef_tab <- as.data.frame(summary(model)$tTable) %>%
  rownames_to_column("Parameter") %>%
  mutate(
    lower = Value - 1.96 * `Std.Error`,
    upper = Value + 1.96 * `Std.Error`,
    
    Parameter = dplyr::recode(
      Parameter,
      "(Intercept)" = "Intercept",
      "age_z" = "Age (standardised)",
      "I(age_z^2)" = "Age squared",
      "max_age" = "Maximum observed age"
    ),
    
    Estimate = sprintf("%.3f", Value),
    SE = sprintf("%.3f", `Std.Error`),
    
    `95% CI` = sprintf(
      "[%.3f, %.3f]",
      lower, upper
    ),
    
    `p-value` = if_else(
      `p-value` < 0.001,
      "<0.001",
      sprintf("%.3f", `p-value`)
    )
  ) %>%
  dplyr::select(
    Parameter,
    Estimate,
    SE,
    `95% CI`,
    `p-value`
  )

# Random effects
vc <- VarCorr(model)

random_tab <- tibble(
  Parameter = c(
    "Random effects",
    "Individual intercept SD",
    "Residual SD"
  ),
  Estimate = c(
    "",
    sprintf("%.3f", as.numeric(vc[1, "StdDev"])),
    sprintf("%.3f", as.numeric(vc[2, "StdDev"]))
  ),
  SE = "",
  `95% CI` = "",
  `p-value` = ""
)

# R-squared
r2 <- performance::r2_nakagawa(model)

# Model information
model_tab <- tibble(
  Parameter = c(
    "Model information",
    "Observations",
    "Individuals",
    "Marginal R2",
    "Conditional R2",
    "AIC",
    "BIC"
  ),
  
  Estimate = c(
    "",
    as.character(nobs(model)),
    as.character(length(unique(getData(model)$individual))),
    sprintf("%.3f", r2$R2_marginal),
    sprintf("%.3f", r2$R2_conditional),
    sprintf("%.1f", AIC(model)),
    sprintf("%.1f", BIC(model))
  ),
  
  SE = "",
  `95% CI` = "",
  `p-value` = ""
)

# Combine
publication_table <- bind_rows(
  coef_tab,
  random_tab,
  model_tab
)

print(publication_table, n = Inf)

# Export to Word
ft <- flextable(publication_table) %>%
  theme_booktabs() %>%
  autofit() |> 
  add_footer_lines(
    "Linear mixed-effects model fitted using REML. Response: wintering latitude (degrees north). Age was standardised. Confidence intervals are 95% t-based Wald intervals.")

save_as_docx(
  ft,
  path = "C:/Users/asaralkar/PhD/R_Stuff/Storks/rds files/hourly data wintering/VSCOR_all_ind_290825/chp1_models/Revised/Tables/m_winlat_201126.docx"
)

ft


##plot ----

# Recover the relationship between age and age_z
age_scaling <- lm(age_z ~ age, data = rc2_fb2)

# Prediction dataset
plotdat <- data.frame(
  age = seq(1, 7, 0.1),
  max_age = 7
)

plotdat$age_z <- predict(
  age_scaling,
  newdata = plotdat
)

# Fixed-effects design matrix
X <- model.matrix(
  ~ age_z + I(age_z^2) + max_age,
  data = plotdat
)

# Fixed effects and covariance matrix
beta <- fixef(m_hom)
V <- vcov(m_hom)

# Predicted means
plotdat$pred_lat <- as.vector(X %*% beta)

# Standard errors
plotdat$se <- sqrt(
  rowSums((X %*% V) * X)
)

# 95% confidence intervals
plotdat <- plotdat %>%
  mutate(
    lower_ci = pred_lat - 1.96 * se,
    upper_ci = pred_lat + 1.96 * se
  )

# Plot
p_winlat_hom <- ggplot() +
  
  geom_point(
    data = rc2_fb2,
    aes(x = age, y = win_lat),
    alpha = 0.20,
    colour = "grey40",
    position = position_jitter(
      width = 0.08,
      height = 0
    )
  ) +
  
  geom_ribbon(
    data = plotdat,
    aes(
      x = age,
      ymin = lower_ci,
      ymax = upper_ci
    ),
    fill = "#4477AA",
    alpha = 0.20
  ) +
  
  geom_line(
    data = plotdat,
    aes(
      x = age,
      y = pred_lat
    ),
    colour = "#225588",
    linewidth = 1.2
  ) +
  
  scale_x_continuous(
    breaks = 1:7
  ) +
  
  labs(
    x = "Age (years)",
    y = "Wintering latitude (°N)"
  ) +
  
  theme_classic(base_size = 13)

p_winlat_hom


# 4. m_het ----

#table ----

model <- m_het

# 1. Fixed effects

fixed_tab <- as.data.frame(summary(model)$tTable) %>%
  rownames_to_column("Parameter") %>%
  mutate(
    lower = Value - qt(0.975, DF) * `Std.Error`,
    upper = Value + qt(0.975, DF) * `Std.Error`,
    
    Parameter = dplyr::recode(
      Parameter,
      "(Intercept)" = "Intercept",
      "age_z" = "Age (standardised)",
      "I(age_z^2)" = "Age squared",
      "max_age" = "Maximum observed age"
    ),
    
    Estimate = sprintf("%.3f", Value),
    SE = sprintf("%.3f", `Std.Error`),
    
    `95% CI` = sprintf(
      "[%.3f, %.3f]",
      lower, upper
    ),
    
    `p-value` = if_else(
      `p-value` < 0.001,
      "<0.001",
      sprintf("%.3f", `p-value`)
    )
  ) %>%
  dplyr::select(
    Parameter,
    Estimate,
    SE,
    `95% CI`,
    `p-value`
  )


# 2. Random effects

vc <- VarCorr(model)

random_tab <- tibble(
  Parameter = c(
    "Random effects",
    "Individual intercept variance",
    "Individual intercept SD",
    "Baseline residual SD"
  ),
  
  Estimate = c(
    "",
    sprintf("%.3f", as.numeric(vc[1, "Variance"])),
    sprintf("%.3f", as.numeric(vc[1, "StdDev"])),
    sprintf("%.3f", sigma(model))
  ),
  
  SE = "",
  `95% CI` = "",
  `p-value` = ""
)


# 3. Heteroscedastic variance parameters

variance_parameters <- coef(
  model$modelStruct$varStruct,
  unconstrained = FALSE
)

variance_tab <- tibble(
  Parameter = c(
    "Residual variance structure",
    paste0(
      "Variance parameter: ",
      names(variance_parameters)
    )
  ),
  
  Estimate = c(
    "",
    sprintf("%.3f", variance_parameters)
  ),
  
  SE = "",
  `95% CI` = "",
  `p-value` = ""
)


# 4. Marginal and conditional R-squared

r2 <- tryCatch(
  performance::r2_nakagawa(model),
  error = function(e) {
    warning(conditionMessage(e))
    NULL
  }
)

r2_m <- if (is.null(r2)) {
  NA_real_
} else {
  as.numeric(r2$R2_marginal)
}

r2_c <- if (is.null(r2)) {
  NA_real_
} else {
  as.numeric(r2$R2_conditional)
}


# 5. Model information

model_tab <- tibble(
  Parameter = c(
    "Model information",
    "Observations",
    "Individuals",
    "Marginal R2",
    "Conditional R2",
    "AIC",
    "BIC",
    "Log-likelihood"
  ),
  
  Estimate = c(
    "",
    as.character(nobs(model)),
    as.character(model$dims$ngrps[1]),
    sprintf("%.3f", r2_m),
    sprintf("%.3f", r2_c),
    sprintf("%.1f", AIC(model)),
    sprintf("%.1f", BIC(model)),
    sprintf("%.1f", as.numeric(logLik(model)))
  ),
  
  SE = "",
  `95% CI` = "",
  `p-value` = ""
)


# 6. Combine all results

publication_table <- bind_rows(
  fixed_tab,
  random_tab,
  variance_tab,
  model_tab
)

print(publication_table, n = Inf)


# 7. Format table for publication

ft <- flextable(publication_table) %>%
  theme_booktabs() %>%
  bold(
    i = ~ Parameter %in% c(
      "Random effects",
      "Residual variance structure",
      "Model information"
    )
  ) %>%
  autofit() %>%
  add_footer_lines(
    paste(
      "Linear mixed-effects model fitted using REML.",
      "Response: wintering latitude (degrees north).",
      "Age was standardised.",
      "Residual variance was modelled as a function of",
      "age and maximum observed age.",
      "Confidence intervals are 95% t-based Wald intervals."
    )
  )

ft

# 8. Export table to Word

save_as_docx(
  ft,
  path = "C:/Users/asaralkar/PhD/R_Stuff/Storks/rds files/hourly data wintering/VSCOR_all_ind_290825/chp1_models/Revised/Tables/m_het_201126.docx"
)

## plot ----

# Extract original data
mod_data <- getData(m_het)

# Check the age standardisation
mean(mod_data$age, na.rm = TRUE)
sd(mod_data$age, na.rm = TRUE)

# Use the original mean and SD used to create age_z
age_mean <- mean(mod_data$age, na.rm = TRUE)
age_sd <- sd(mod_data$age, na.rm = TRUE)

# Create prediction data
pred <- data.frame(
  age = seq(
    min(mod_data$age, na.rm = TRUE),
    max(mod_data$age, na.rm = TRUE),
    length.out = 200
  ),
  max_age = mean(mod_data$max_age, na.rm = TRUE)
)

# Standardise age
pred$age_z <- (pred$age - age_mean) / age_sd

# Fixed-effect model matrix
X <- model.matrix(
  ~ age_z + I(age_z^2) + max_age,
  data = pred
)

# Fixed effects and covariance matrix
beta <- fixef(m_het)
V <- vcov(m_het)

# Predicted wintering latitude
pred$predicted <- as.numeric(X %*% beta)

# Standard errors of predictions
pred$se <- sqrt(
  diag(X %*% V %*% t(X))
)

# 95% confidence intervals (normal approximation)
pred <- pred %>%
  mutate(
    conf.low = predicted - 1.96 * se,
    conf.high = predicted + 1.96 * se
  )

p_winlat <- ggplot(
  pred,
  aes(x = age, y = predicted)
) +
  # 95% confidence interval
  geom_ribbon(
    aes(
      ymin = conf.low,
      ymax = conf.high
    ),
    fill = "#4477AA",
    alpha = 0.2
  ) +
  # Model prediction
  geom_line(
    colour = "#225588",
    linewidth = 1.2
  ) +
  # Raw observations
  geom_jitter(
    data = mod_data,
    aes(x = age, y = win_lat),
    inherit.aes = FALSE,
    width = 0.12,
    height = 0,
    alpha = 0.35,
    size = 1.8,
    colour = "grey30"
  ) +
  scale_x_continuous(
    breaks = seq(
      floor(min(mod_data$age, na.rm = TRUE)),
      ceiling(max(mod_data$age, na.rm = TRUE)),
      by = 1
    )
  ) +
  scale_y_continuous(
    limits = c(0, NA),
    expand = expansion(mult = c(0, 0.15))
  ) +
  labs(
    x = "Age (years)",
    y = "Wintering latitude (°N)"
  ) +
  theme_classic(base_size = 14) +
  theme(
    axis.title = element_text(face = "plain", size = 18),
    axis.text = element_text(size = 14),
    axis.line = element_line(colour = "black", linewidth = 1),
    panel.background = element_rect(fill = "white", colour = NA),
    plot.background  = element_rect(fill = "white", colour = NA)
  )

p_winlat


##plot variability across age ----

set.seed(123)

# 1. Extract model data and parameters

dat <- nlme::getData(m_het)

# Extract exponential variance parameter
get_delta <- function(model) {
  unname(
    coef(
      model$modelStruct$varStruct[[1]],
      unconstrained = FALSE
    )[1]
  )
}

delta <- get_delta(m_het)

# Baseline residual SD
sigma0 <- sigma(m_het)

# Random-intercept SD
sd_ind <- as.numeric(
  nlme::VarCorr(m_het)[1, "StdDev"]
)

# 2. Create age-dependent residual SD predictions

ages <- seq(1, 7, length.out = 200)

# max_age = 7 is the reference group
# Its varIdent multiplier equals 1

sd_original <- sigma0 * exp(delta * ages)

# 3. Calculate residual SD for the observed data
#    (needed for parametric simulation)

# Extract maximum-age multipliers
group_coef <- coef(
  m_het$modelStruct$varStruct[[2]],
  unconstrained = FALSE
)

multipliers <- c(
  "7" = 1,
  group_coef
)

# Check all maximum-age groups are represented
stopifnot(
  all(as.character(dat$max_age) %in% names(multipliers))
)

# Observation-specific residual SD
resid_sd_obs <- sigma0 *
  exp(delta * dat$age) *
  unname(multipliers[as.character(dat$max_age)])

# Fixed-effect fitted values
mu <- as.numeric(
  predict(m_het, newdata = dat, level = 0)
)

# Individual IDs
ids <- unique(as.character(dat$individual))

id_index <- match(
  as.character(dat$individual),
  ids
)

# 4. Parametric bootstrap

B <- 500

# Store fitted SD curves
boot_sd <- matrix(
  NA_real_,
  nrow = B,
  ncol = length(ages)
)

# Store delta estimates
boot_delta <- rep(NA_real_, B)

for (b in seq_len(B)) {
  
  # Simulate random intercepts
  random_intercepts <- rnorm(
    length(ids),
    mean = 0,
    sd = sd_ind
  )
  
  # Simulate residual errors
  errors <- rnorm(
    nrow(dat),
    mean = 0,
    sd = resid_sd_obs
  )
  
  # Simulated wintering latitude
  simdat <- dat
  
  simdat$win_lat <- mu +
    random_intercepts[id_index] +
    errors
  
  # Refit model and track convergence warnings
  had_warning <- FALSE
  
  fit_b <- tryCatch(
    withCallingHandlers(
      update(
        m_het,
        data = simdat,
        method = "REML"
      ),
      warning = function(w) {
        had_warning <<- TRUE
        invokeRestart("muffleWarning")
      }
    ),
    error = function(e) NULL
  )
  
  # Retain only refits without errors or warnings
  if (!is.null(fit_b) && !had_warning) {
    
    delta_b <- get_delta(fit_b)
    sigma_b <- sigma(fit_b)
    
    if (
      is.finite(delta_b) &&
      is.finite(sigma_b) &&
      sigma_b > 0
    ) {
      
      boot_sd[b, ] <- sigma_b *
        exp(delta_b * ages)
      
      boot_delta[b] <- delta_b
    }
  }
}

# Check successful bootstrap iterations
n_success <- sum(is.finite(boot_delta))

cat(
  "Successful bootstrap iterations:",
  n_success, "out of", B, "\n"
)

if (n_success < 50) {
  stop("Too few successful bootstrap refits.")
}

# 5. Calculate 95% bootstrap confidence intervals

ci <- apply(
  boot_sd,
  2,
  quantile,
  probs = c(0.025, 0.975),
  na.rm = TRUE
)

sd_plot <- data.frame(
  age = ages,
  resid_sd = sd_original,
  conf.low = ci[1, ],
  conf.high = ci[2, ]
)

# 6. Plot residual SD with 95% confidence intervals

p <- ggplot(
  sd_plot,
  aes(x = age, y = resid_sd)
) +
  
  geom_ribbon(
    aes(
      ymin = conf.low,
      ymax = conf.high
    ),
    fill = "#4477AA",
    alpha = 0.2
  ) +
  
  geom_line(
    colour = "#225588",
    linewidth = 1.2
  ) +
  
  scale_x_continuous(
    breaks = 1:7
  ) +
  scale_y_continuous(
    limits = c(0, NA),
    expand = expansion(mult = c(0, 0.15))
  ) +
  
  labs(
    x = "Age (years)",
    y = "Residual SD in wintering latitude (°)"
  ) +
  
  theme_classic(base_size = 14) +
  theme(
    axis.title = element_text(face = "plain", size = 18),
    axis.text = element_text(size = 14),
    axis.line = element_line(colour = "black", linewidth = 1),
    panel.background = element_rect(fill = "white", colour = NA),
    plot.background  = element_rect(fill = "white", colour = NA)
  )

p

# 7. Estimate annual reduction with 95% CI

annual_reduction <- 100 * (1 - exp(delta))

boot_reduction <- 100 * (
  1 - exp(boot_delta[is.finite(boot_delta)])
)

reduction_ci <- quantile(
  boot_reduction,
  probs = c(0.025, 0.975)
)

data.frame(
  annual_reduction_pct = annual_reduction,
  CI_lower = unname(reduction_ci[1]),
  CI_upper = unname(reduction_ci[2])
)


# 5. m_reuse_so_ws ----

##table ----

# 1. Fixed effects
fix <- broom.mixed::tidy(
  m_reuse_so_ws,
  effects = "fixed",
  conf.int = TRUE
) %>%
  mutate(
    Parameter = dplyr::recode(
      term,
      "(Intercept)" = "Intercept",
      "age" = "Age",
      "win_lat" = "Wintering latitude",
      "max_age" = "Maximum age"
    ),
    Estimate = sprintf("%.3f", estimate),
    SE = sprintf("%.3f", std.error),
    `95% CI` = sprintf(
      "[%.3f, %.3f]", conf.low, conf.high
    ),
    `Odds ratio (95% CI)` = sprintf(
      "%.2f [%.2f, %.2f]",
      exp(estimate),
      exp(conf.low),
      exp(conf.high)
    ),
    `p-value` = ifelse(
      p.value < 0.001,
      "<0.001",
      sprintf("%.3f", p.value)
    )
  ) %>%
  dplyr::select(
    Parameter, Estimate, SE,
    `95% CI`, `Odds ratio (95% CI)`, `p-value`
  )

# 2. Random effects
# Extract random-intercept variance
vc <- VarCorr(m_reuse_so_ws)$cond$individual

# Create random-effects table
random <- tibble(
  Parameter = "Individual intercept SD",
  Estimate = sprintf("%.3f", sqrt(vc[1, 1])),
  SE = "",
  `95% CI` = "",
  `Odds ratio (95% CI)` = "",
  `p-value` = ""
)

# 3. Model statistics
r2 <- performance::r2_nakagawa(m_reuse_so_ws)

stats <- tibble(
  Parameter = c(
    "Marginal R²",
    "Conditional R²",
    "Observations",
    "Individuals",
    "AIC",
    "BIC",
    "Log-likelihood"
  ),
  Estimate = c(
    sprintf("%.3f", r2$R2_marginal),
    sprintf("%.3f", r2$R2_conditional),
    as.character(nobs(m_reuse_so_ws)),
    as.character(length(
      unique(model.frame(m_reuse_so_ws)$individual)
    )),
    sprintf("%.1f", AIC(m_reuse_so_ws)),
    sprintf("%.1f", BIC(m_reuse_so_ws)),
    sprintf("%.1f", as.numeric(logLik(m_reuse_so_ws)))
  ),
  SE = "",
  `95% CI` = "",
  `Odds ratio (95% CI)` = "",
  `p-value` = ""
)

# 4. Section headers
section <- function(label) {
  tibble(
    Parameter = label,
    Estimate = "",
    SE = "",
    `95% CI` = "",
    `Odds ratio (95% CI)` = "",
    `p-value` = ""
  )
}

# 5. Combine
tab <- bind_rows(
  section("Fixed effects"),
  fix,
  section("Random effects"),
  random,
  section("Model statistics"),
  stats
)

# 6. Publication-ready table
ft <- flextable(tab) %>%
  theme_booktabs() %>%
  bold(
    i = which(tab$Parameter %in% c(
      "Fixed effects",
      "Random effects",
      "Model statistics"
    )),
    j = 1,
    bold = TRUE
  ) %>%
  autofit() %>%
  add_footer_lines(
    "Binomial GLMM with logit link. Odds ratios are exponentiated fixed-effect coefficients. 95% confidence intervals are Wald intervals."
  )

ft

# 7. Export to Word
save_as_docx(
  ft,
  path = "C:/Users/asaralkar/PhD/R_Stuff/Storks/rds files/hourly data wintering/VSCOR_all_ind_290825/chp1_models/Revised/Tables/m_reuse_so_ws_201126.docx"
)


##plot ----

# Use the actual data included in the model
mod_data <- model.frame(m_reuse_so_ws)

# Generate predictions
pred <- ggpredict(
  m_reuse_so_ws,
  terms = "age [1:7]",
  condition = c(
    win_lat = mean(mod_data$win_lat, na.rm = TRUE),
    max_age = mean(mod_data$max_age, na.rm = TRUE)
  ),
  type = "fixed"
)

pred <- as.data.frame(pred)


p_reuse <- ggplot(
  pred,
  aes(x = x, y = predicted)
) +
  # 95% confidence interval
  geom_ribbon(
    aes(ymin = conf.low, ymax = conf.high),
    fill = "#4477AA",
    alpha = 0.2
  ) +
  # Model predictions
  geom_line(
    colour = "#225588",
    linewidth = 1.2
  ) +
  # Raw observations
  geom_jitter(
    data = mod_data,
    aes(
      x = age,
      y = as.numeric(as.character(reuse))
    ),
    inherit.aes = FALSE,
    width = 0.15,
    height = 0.04,
    alpha = 0.3,
    size = 1.5,
    colour = "grey30"
  ) +
  scale_x_continuous(
    breaks = 1:7
  ) +
  scale_y_continuous(
    limits = c(0, 1),
    breaks = seq(0, 1, 0.2)
  ) +
  labs(
    x = "Age (years)",
    y = "Probability of returning to any familiar site"
  ) +
  theme_classic(base_size = 14) +
  theme(
    axis.title = element_text(face = "plain", size = 18),
    axis.text = element_text(size = 14),
    axis.line = element_line(colour = "black", linewidth = 1),
    panel.background = element_rect(fill = "white", colour = NA),
    plot.background  = element_rect(fill = "white", colour = NA)
  )

p_reuse



# 6. m_reuse_so ----

##table ----

# 1. Fixed effects
fix <- broom.mixed::tidy(
  m_reuse_so,
  effects = "fixed",
  conf.int = TRUE
) %>%
  mutate(
    Parameter = dplyr::recode(
      term,
      "(Intercept)" = "Intercept",
      "age" = "Age",
      "win_lat" = "Wintering latitude",
      "max_age" = "Maximum age"
    ),
    Estimate = sprintf("%.3f", estimate),
    SE = sprintf("%.3f", std.error),
    `95% CI` = sprintf(
      "[%.3f, %.3f]",
      conf.low, conf.high
    ),
    `Odds ratio (95% CI)` = sprintf(
      "%.2f [%.2f, %.2f]",
      exp(estimate),
      exp(conf.low),
      exp(conf.high)
    ),
    `p-value` = ifelse(
      p.value < 0.001,
      "<0.001",
      sprintf("%.3f", p.value)
    )
  ) %>%
  dplyr::select(
    Parameter,
    Estimate,
    SE,
    `95% CI`,
    `Odds ratio (95% CI)`,
    `p-value`
  )

# 2. Random effects
vc <- VarCorr(m_reuse_so)$cond$individual

# Create random-effects table
random <- tibble(
  Parameter = "Individual intercept SD",
  Estimate = sprintf("%.3f", sqrt(vc[1, 1])),
  SE = "",
  `95% CI` = "",
  `Odds ratio (95% CI)` = "",
  `p-value` = ""
)

# 3. Model statistics
r2 <- performance::r2_nakagawa(m_reuse_so)

stats <- tibble(
  Parameter = c(
    "Marginal R²",
    "Conditional R²",
    "Observations",
    "Individuals",
    "AIC",
    "BIC",
    "Log-likelihood"
  ),
  Estimate = c(
    sprintf("%.3f", r2$R2_marginal),
    sprintf("%.3f", r2$R2_conditional),
    as.character(nobs(m_reuse_so)),
    as.character(nlevels(
      model.frame(m_reuse_so)$individual
    )),
    sprintf("%.1f", AIC(m_reuse_so)),
    sprintf("%.1f", BIC(m_reuse_so)),
    sprintf("%.1f", as.numeric(logLik(m_reuse_so)))
  ),
  SE = "",
  `95% CI` = "",
  `Odds ratio (95% CI)` = "",
  `p-value` = ""
)

# 4. Section headers
section <- function(label) {
  tibble(
    Parameter = label,
    Estimate = "",
    SE = "",
    `95% CI` = "",
    `Odds ratio (95% CI)` = "",
    `p-value` = ""
  )
}

# 5. Combine all sections
tab <- bind_rows(
  section("Fixed effects"),
  fix,
  section("Random effects"),
  random,
  section("Model statistics"),
  stats
)

# 6. Create formatted flextable
ft <- flextable(tab) %>%
  theme_booktabs() %>%
  bold(
    i = which(tab$Parameter %in% c(
      "Fixed effects",
      "Random effects",
      "Model statistics"
    )),
    j = 1,
    bold = TRUE
  ) %>%
  autofit() %>%
  add_footer_lines(
    "Binomial GLMM with logit link. Odds ratios are exponentiated fixed-effect coefficients. Confidence intervals are Wald 95% intervals. Residual SD is the theoretical logistic SD on the latent scale."
  )

# View table
ft

# 7. Export to Word
save_as_docx(
  "Stopover reuse" = ft,
  path = "C:/Users/asaralkar/PhD/R_Stuff/Storks/rds files/hourly data wintering/VSCOR_all_ind_290825/chp1_models/Revised/Tables/m_reuse_so_201126.docx"
)


##plot ----

## 3. Prediction plot with raw observations

mod_data <- model.frame(m_reuse_so)

pred_age <- as.data.frame(
  ggpredict(
    m_reuse_so,
    terms = "age [all]",
    condition = c(
      win_lat = mean(mod_data$win_lat, na.rm = TRUE),
      max_age = mean(mod_data$max_age, na.rm = TRUE)
    ),
    type = "fixed"
  )
)

p_reuse_so <- ggplot(
  pred_age,
  aes(x = x, y = predicted)
) +
  geom_ribbon(
    aes(ymin = conf.low, ymax = conf.high),
    fill = "#4477AA",
    alpha = 0.2
  ) +
  geom_line(
    colour = "#225588",
    linewidth = 1.2
  ) +
  geom_jitter(
    data = mod_data,
    aes(
      x = age,
      y = as.numeric(as.character(so_reuse))
    ),
    inherit.aes = FALSE,
    width = 0.15,
    height = 0.04,
    alpha = 0.3,
    size = 1.5,
    colour = "grey30"
  ) +
  scale_y_continuous(
    limits = c(0, 1),
    breaks = seq(0, 1, 0.2)
  ) +
  labs(
    x = "Age (years)",
    y = "Probability of stopover reuse"
  ) +
  theme_classic(base_size = 14)

p_reuse_so



# 7. m_winarea ----

## table ----

# 1. Fixed effects
fix <- broom.mixed::tidy(
  m_winarea,
  effects = "fixed",
  conf.int = TRUE
) %>%
  mutate(
    Parameter = dplyr::recode(
      term,
      "(Intercept)" = "Intercept",
      "age" = "Age",
      "win_lat" = "Wintering latitude",
      "max_age" = "Maximum age"
    ),
    Estimate = sprintf("%.3f", estimate),
    SE = sprintf("%.3f", std.error),
    `95% CI` = sprintf(
      "[%.3f, %.3f]",
      conf.low, conf.high
    ),
    `Multiplicative effect (95% CI)` = sprintf(
      "%.2f [%.2f, %.2f]",
      exp(estimate),
      exp(conf.low),
      exp(conf.high)
    ),
    `p-value` = ifelse(
      p.value < 0.001,
      "<0.001",
      sprintf("%.3f", p.value)
    )
  ) %>%
  dplyr::select(
    Parameter,
    Estimate,
    SE,
    `95% CI`,
    `Multiplicative effect (95% CI)`,
    `p-value`
  )

# 2. Random effects and residual SD
vc <- VarCorr(m_winarea)$cond$individual

sd_ind <- sqrt(vc[1, 1])

# Gamma dispersion: sigma^2 = phi
# Relative residual SD on the response scale = sqrt(phi)
sd_resid <- sqrt(sigma(m_winarea)^2)

random <- tibble(
  Parameter = c(
    "Individual intercept SD (log scale)",
    "Residual SD (relative, response scale)"
  ),
  Estimate = sprintf(
    "%.3f",
    c(sd_ind, sd_resid)
  ),
  SE = "",
  `95% CI` = "",
  `Multiplicative effect (95% CI)` = "",
  `p-value` = ""
)

# 3. Model statistics
r2 <- performance::r2_nakagawa(m_winarea)

stats <- tibble(
  Parameter = c(
    "Marginal R²",
    "Conditional R²",
    "Observations",
    "Individuals",
    "AIC",
    "BIC",
    "Log-likelihood"
  ),
  Estimate = c(
    sprintf("%.3f", r2$R2_marginal),
    sprintf("%.3f", r2$R2_conditional),
    as.character(nobs(m_winarea)),
    as.character(nlevels(
      model.frame(m_winarea)$individual
    )),
    sprintf("%.1f", AIC(m_winarea)),
    sprintf("%.1f", BIC(m_winarea)),
    sprintf("%.1f", as.numeric(logLik(m_winarea)))
  ),
  SE = "",
  `95% CI` = "",
  `Multiplicative effect (95% CI)` = "",
  `p-value` = ""
)

# 4. Section headers
section <- function(label) {
  tibble(
    Parameter = label,
    Estimate = "",
    SE = "",
    `95% CI` = "",
    `Multiplicative effect (95% CI)` = "",
    `p-value` = ""
  )
}

# 5. Combine
tab <- bind_rows(
  section("Fixed effects"),
  fix,
  section("Random effects"),
  random,
  section("Model statistics"),
  stats
)

# 6. Publication-ready table
ft <- flextable(tab) %>%
  theme_booktabs() %>%
  bold(
    i = which(tab$Parameter %in% c(
      "Fixed effects",
      "Random effects",
      "Model statistics"
    )),
    j = 1,
    bold = TRUE
  ) %>%
  autofit() %>%
  add_footer_lines(
    paste(
      "Gamma GLMM with log link.",
      "Multiplicative effects are exponentiated coefficients.",
      "95% confidence intervals are Wald intervals.",
      "Individual intercept SD is on the log scale.",
      "Residual SD is sqrt(Gamma dispersion), representing",
      "relative residual variation on the response scale."
    )
  )

# View table
ft

# 7. Export to Word
save_as_docx(
  "Wintering area (95% UD)" = ft,
  path = "C:/Users/asaralkar/PhD/R_Stuff/Storks/rds files/hourly data wintering/VSCOR_all_ind_290825/chp1_models/Revised/Tables/m_winarea_201126.docx"
)


# 8. m_windist_trav ----


## table ----

# 1. Fixed effects
fix <- broom.mixed::tidy(
  m_windist_trav,
  effects = "fixed",
  conf.int = TRUE
) %>%
  mutate(
    Parameter = dplyr::recode(
      term,
      "(Intercept)" = "Intercept",
      "age" = "Age",
      "win_lat" = "Wintering latitude",
      "max_age" = "Maximum age"
    ),
    Estimate = sprintf("%.3f", estimate),
    SE = sprintf("%.3f", std.error),
    `95% CI` = sprintf(
      "[%.3f, %.3f]",
      conf.low, conf.high
    ),
    `Multiplicative effect (95% CI)` = sprintf(
      "%.2f [%.2f, %.2f]",
      exp(estimate),
      exp(conf.low),
      exp(conf.high)
    ),
    `p-value` = ifelse(
      p.value < 0.001,
      "<0.001",
      sprintf("%.3f", p.value)
    )
  ) %>%
  dplyr::select(
    Parameter,
    Estimate,
    SE,
    `95% CI`,
    `Multiplicative effect (95% CI)`,
    `p-value`
  )

# 2. Random effects and residual SD
vc <- VarCorr(m_windist_trav)$cond$individual

sd_ind <- sqrt(vc[1, 1])

# Gamma dispersion parameter (phi)
phi <- sigma(m_windist_trav)^2

# Relative residual SD on the response scale
sd_resid <- sqrt(phi)

random <- tibble(
  Parameter = c(
    "Individual intercept SD (log scale)",
    "Residual SD (relative, response scale)"
  ),
  Estimate = c(
    sprintf("%.6f", sd_ind),
    sprintf("%.3f", sd_resid)
  ),
  SE = "",
  `95% CI` = "",
  `Multiplicative effect (95% CI)` = "",
  `p-value` = ""
)

# 3. Model statistics
r2 <- performance::r2_nakagawa(m_windist_trav)

stats <- tibble(
  Parameter = c(
    "Marginal R²",
    "Conditional R²",
    "Observations",
    "Individuals",
    "AIC",
    "BIC",
    "Log-likelihood"
  ),
  Estimate = c(
    sprintf("%.3f", r2$R2_marginal),
    sprintf("%.3f", r2$R2_conditional),
    as.character(nobs(m_windist_trav)),
    "59",
    sprintf("%.1f", AIC(m_windist_trav)),
    sprintf("%.1f", BIC(m_windist_trav)),
    sprintf("%.1f", as.numeric(logLik(m_windist_trav)))
  ),
  SE = "",
  `95% CI` = "",
  `Multiplicative effect (95% CI)` = "",
  `p-value` = ""
)

# 4. Section headers
section <- function(label) {
  tibble(
    Parameter = label,
    Estimate = "",
    SE = "",
    `95% CI` = "",
    `Multiplicative effect (95% CI)` = "",
    `p-value` = ""
  )
}

# 5. Combine all sections
tab <- bind_rows(
  section("Fixed effects"),
  fix,
  section("Random effects"),
  random,
  section("Model statistics"),
  stats
)

# 6. Publication-ready table
ft <- flextable(tab) %>%
  theme_booktabs() %>%
  bold(
    i = which(tab$Parameter %in% c(
      "Fixed effects",
      "Random effects",
      "Model statistics"
    )),
    j = 1,
    bold = TRUE
  ) %>%
  autofit() %>%
  add_footer_lines(
    paste(
      "Gamma GLMM with log link.",
      "Multiplicative effects are exponentiated coefficients.",
      "95% confidence intervals are Wald intervals.",
      "Individual intercept SD is on the log scale.",
      "Residual SD is sqrt(Gamma dispersion), representing",
      "relative residual variation on the response scale."
    )
  )

# View table
ft

# 7. Export to Word
save_as_docx(ft,
             path = "C:/Users/asaralkar/PhD/R_Stuff/Storks/rds files/hourly data wintering/VSCOR_all_ind_290825/chp1_models/Revised/Tables/m_windist_trav_201126.docx"
)


# 9. m_revisit ----

# 1. Fixed effects
fix <- broom.mixed::tidy(
  m_revisit,
  effects = "fixed",
  conf.int = TRUE
) %>%
  mutate(
    Parameter = dplyr::recode(
      term,
      "(Intercept)" = "Intercept",
      "lulc2Landfill" = "Landfill",
      "lulc2Other" = "Other",
      "lulc2Rangeland" = "Rangeland",
      "age" = "Age",
      "max_age" = "Maximum age"
    ),
    Estimate = sprintf("%.3f", estimate),
    SE = sprintf("%.3f", std.error),
    `95% CI` = sprintf(
      "[%.3f, %.3f]",
      conf.low, conf.high
    ),
    `Odds ratio (95% CI)` = sprintf(
      "%.2f [%.2f, %.2f]",
      exp(estimate),
      exp(conf.low),
      exp(conf.high)
    ),
    `p-value` = ifelse(
      p.value < 0.001,
      "<0.001",
      sprintf("%.3f", p.value)
    )
  ) %>%
  dplyr::select(
    Parameter,
    Estimate,
    SE,
    `95% CI`,
    `Odds ratio (95% CI)`,
    `p-value`
  )

# 2. Random effects
vc <- VarCorr(m_revisit)$cond$individual

sd_intercept <- sqrt(vc[1, 1])
sd_age <- sqrt(vc[2, 2])

cor_int_age <- vc[1, 2] /
  sqrt(vc[1, 1] * vc[2, 2])

# Theoretical residual SD for binomial-logit model
sd_resid <- pi / sqrt(3)

random <- tibble(
  Parameter = c(
    "Individual intercept SD",
    "Individual age slope SD",
    "Intercept–age slope correlation",
    "Residual SD (latent scale)"
  ),
  Estimate = sprintf(
    "%.3f",
    c(
      sd_intercept,
      sd_age,
      cor_int_age,
      sd_resid
    )
  ),
  SE = "",
  `95% CI` = "",
  `Odds ratio (95% CI)` = "",
  `p-value` = ""
)

# 3. Model statistics
r2 <- performance::r2_nakagawa(m_revisit)

stats <- tibble(
  Parameter = c(
    "Marginal R²",
    "Conditional R²",
    "Observations",
    "Individuals",
    "AIC",
    "BIC",
    "Log-likelihood"
  ),
  Estimate = c(
    sprintf("%.3f", r2$R2_marginal),
    sprintf("%.3f", r2$R2_conditional),
    as.character(nobs(m_revisit)),
    as.character(nlevels(
      model.frame(m_revisit)$individual
    )),
    sprintf("%.1f", AIC(m_revisit)),
    sprintf("%.1f", BIC(m_revisit)),
    sprintf("%.1f", as.numeric(logLik(m_revisit)))
  ),
  SE = "",
  `95% CI` = "",
  `Odds ratio (95% CI)` = "",
  `p-value` = ""
)

# 4. Section headers
section <- function(label) {
  tibble(
    Parameter = label,
    Estimate = "",
    SE = "",
    `95% CI` = "",
    `Odds ratio (95% CI)` = "",
    `p-value` = ""
  )
}

# 5. Combine
tab <- bind_rows(
  section("Fixed effects"),
  fix,
  section("Random effects"),
  random,
  section("Model statistics"),
  stats
)

# 6. Publication-ready table
ft <- flextable(tab) %>%
  theme_booktabs() %>%
  bold(
    i = which(tab$Parameter %in% c(
      "Fixed effects",
      "Random effects",
      "Model statistics"
    )),
    j = 1,
    bold = TRUE
  ) %>%
  autofit() %>%
  add_footer_lines(
    paste(
      "Binomial GLMM with logit link.",
      "Reference land-cover category: Crops.",
      "Odds ratios are exponentiated fixed-effect coefficients.",
      "95% confidence intervals are Wald intervals.",
      "Residual SD is the theoretical logistic SD",
      "on the latent scale."
    )
  )

# View table
ft

# 7. Export to Word
save_as_docx(ft,
  path = "C:/Users/asaralkar/PhD/R_Stuff/Storks/rds files/hourly data wintering/VSCOR_all_ind_290825/chp1_models/Revised/Tables/m_revisit_201126.docx"
)


## plot ----
#across age

set.seed(123)

# Extract data used in the model
mod_data <- model.frame(m_revisit)

# Sample 50 random observations per age
mod_data_sample <- mod_data %>%
  group_by(age) %>%
  slice_sample(n = 100) %>%
  ungroup()

# Generate population-level predictions
pred_age <- as.data.frame(
  ggpredict(
    m_revisit,
    terms = c("age [all]"),
    condition = c(
      max_age = mean(mod_data$max_age, na.rm = TRUE)
    ),
    type = "fixed"
  )
)

# Plot
p_revisit_age <- ggplot(
  pred_age,
  aes(
    x = x,
    y = predicted,
    #colour = group,
    #fill = group
  )
) +
  # 95% confidence intervals
  geom_ribbon(
    aes(ymin = conf.low, ymax = conf.high),
    alpha = 0.15,
    colour = NA
  ) +
  # Model predictions
  geom_line(
    linewidth = 1.2
  ) +
  # Raw observations
  geom_jitter(
    data = mod_data_sample,
    aes(
      x = age,
      y = as.numeric(as.character(reused_pt)),
      #colour = lulc2
    ),
    inherit.aes = FALSE,
    width = 0.15,
    height = 0.04,
    alpha = 0.4,
    size = 1.5
  ) +
  scale_y_continuous(
    limits = c(0, 1),
    breaks = seq(0, 1, 0.2)
  ) +
  labs(
    x = "Age (years)",
    y = "Probability of revisiting familiar locations",
    #colour = "Land cover",
    #fill = "Land cover"
  ) +
  theme_classic(base_size = 14) +
  theme(
    #legend.position = "right",
    axis.title = element_text(face = "plain", size = 18),
    axis.text = element_text(size = 14),
    axis.line = element_line(colour = "black", linewidth = 1),
    panel.background = element_rect(fill = "white", colour = NA),
    plot.background  = element_rect(fill = "white", colour = NA)
  )

p_revisit_age


#across lulc2

# Generate population-level predictions
pred_lulc <- as.data.frame(
  ggpredict(
    m_revisit,
    terms = "lulc2",
    condition = c(
      age = mean(mod_data$age, na.rm = TRUE),
      max_age = mean(mod_data$max_age, na.rm = TRUE)
    ),
    type = "fixed"
  )
)

# Plot
p_lulc <- ggplot(
  pred_lulc,
  aes(x = x, y = predicted)
) +
  # 95% confidence intervals
  geom_errorbar(
    aes(
      ymin = conf.low,
      ymax = conf.high,
      colour = x
    ),
    width = 0.15,
    linewidth = 0.8,
    #colour = "#225588"
  ) +
  # Predicted probabilities
  geom_point(
    size = 3.5,
    aes(colour = x)
  ) +
  geom_jitter(
    data = mod_data_sample,
    aes(
      x = lulc2,
      y = as.numeric(as.character(reused_pt)),
      colour = lulc2
    ),
    inherit.aes = FALSE,
    width = 0.15,
    height = 0.03,
    alpha = 0.35,
    size = 1.5,
  ) +
  scale_y_continuous(
    limits = c(0, 1),
    breaks = seq(0, 1, 0.2)
  ) +
  labs(
    x = "Land cover category",
    y = "Probability of revisiting familiar locations"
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

p_lulc


# 10.m_winODBA ----

##table ----

# 1. Fixed effects
fix <- broom.mixed::tidy(
  m_winODBA,
  effects = "fixed",
  conf.int = TRUE
) %>%
  mutate(
    Parameter = dplyr::recode(
      term,
      "(Intercept)" = "Intercept",
      "as.factor(reuse)1" = "Reuse (yes vs. no)",
      "age" = "Age",
      "win_lat" = "Wintering latitude",
      "max_age" = "Maximum age"
    ),
    Estimate = sprintf("%.3f", estimate),
    SE = sprintf("%.3f", std.error),
    `95% CI` = sprintf(
      "[%.3f, %.3f]",
      conf.low, conf.high
    ),
    `Multiplicative effect (95% CI)` = sprintf(
      "%.2f [%.2f, %.2f]",
      exp(estimate),
      exp(conf.low),
      exp(conf.high)
    ),
    `p-value` = ifelse(
      p.value < 0.001,
      "<0.001",
      sprintf("%.3f", p.value)
    )
  ) %>%
  dplyr::select(
    Parameter,
    Estimate,
    SE,
    `95% CI`,
    `Multiplicative effect (95% CI)`,
    `p-value`
  )

# 2. Random effects
vc <- VarCorr(m_winODBA)$cond$individual

sd_ind <- sqrt(vc[1, 1])

# Gamma dispersion parameter
phi <- sigma(m_winODBA)^2
sd_resid <- sqrt(phi)

random <- tibble(
  Parameter = c(
    "Individual intercept SD (log scale)",
    "Residual SD (relative, response scale)"
  ),
  Estimate = sprintf(
    "%.3f",
    c(sd_ind, sd_resid)
  ),
  SE = "",
  `95% CI` = "",
  `Multiplicative effect (95% CI)` = "",
  `p-value` = ""
)

# 3. Model statistics
r2 <- performance::r2_nakagawa(m_winODBA)

stats <- tibble(
  Parameter = c(
    "Marginal R²",
    "Conditional R²",
    "Observations",
    "Individuals",
    "AIC",
    "BIC",
    "Log-likelihood"
  ),
  Estimate = c(
    sprintf("%.3f", r2$R2_marginal),
    sprintf("%.3f", r2$R2_conditional),
    as.character(nobs(m_winODBA)),
    as.character(nlevels(
      model.frame(m_winODBA)$individual
    )),
    sprintf("%.1f", AIC(m_winODBA)),
    sprintf("%.1f", BIC(m_winODBA)),
    sprintf("%.1f", as.numeric(logLik(m_winODBA)))
  ),
  SE = "",
  `95% CI` = "",
  `Multiplicative effect (95% CI)` = "",
  `p-value` = ""
)

# 4. Section headers
section <- function(label) {
  tibble(
    Parameter = label,
    Estimate = "",
    SE = "",
    `95% CI` = "",
    `Multiplicative effect (95% CI)` = "",
    `p-value` = ""
  )
}

# 5. Combine
tab <- bind_rows(
  section("Fixed effects"),
  fix,
  section("Random effects"),
  random,
  section("Model statistics"),
  stats
)

# 6. Publication-ready table
ft <- flextable(tab) %>%
  theme_booktabs() %>%
  bold(
    i = which(tab$Parameter %in% c(
      "Fixed effects",
      "Random effects",
      "Model statistics"
    )),
    j = 1,
    bold = TRUE
  ) %>%
  autofit() %>%
  add_footer_lines(
    paste(
      "Gamma GLMM with log link.",
      "Reference reuse category: No reuse.",
      "Multiplicative effects are exponentiated coefficients.",
      "95% confidence intervals are Wald intervals.",
      "Individual intercept SD is on the log scale.",
      "Residual SD is sqrt(Gamma dispersion), representing",
      "relative residual variation on the response scale."
    )
  )

# View table
ft

# Export to Word
save_as_docx(ft,
  path = "C:/Users/asaralkar/PhD/R_Stuff/Storks/rds files/hourly data wintering/VSCOR_all_ind_290825/chp1_models/Revised/Tables/m_winODBA_201126.docx"
)


##plot ----

mod_data <- model.frame(m_winODBA)

# Convert reuse to a factor for plotting
mod_data <- mod_data %>%
  mutate(
    reuse_group = factor(
      reuse,
      levels = c(0, 1),
      labels = c("No reuse", "Reuse")
    )
  )

# Model predictions
pred_reuse <- as.data.frame(
  ggpredict(
    m_winODBA,
    terms = "reuse",
    condition = c(
      age = mean(mod_data$age, na.rm = TRUE),
      win_lat = mean(mod_data$win_lat, na.rm = TRUE),
      max_age = mean(mod_data$max_age, na.rm = TRUE)
    ),
    type = "fixed"
  )
)

pred_reuse$x <- factor(
  pred_reuse$x,
  levels = c("0", "1"),
  labels = c("No reuse", "Reuse")
)


# violin plot
p_wodba_reuse <- ggplot(
  mod_data,
  aes(x = reuse_group, y = mean_odba)
) +
  # Half-violin distribution
  geom_violin(
    aes(fill = reuse_group),
    adjust = 0.7,
    width = 0.6,
    alpha = 0.4
  ) +
  
  # Model 95% confidence intervals
  geom_errorbar(
    data = pred_reuse,
    aes(
      x = x,
      ymin = conf.low,
      ymax = conf.high
    ),
    inherit.aes = FALSE,
    width = 0.05,
    linewidth = 0.8,
    colour = "#225588"
  ) +
  # Model-predicted means
  geom_point(
    data = pred_reuse,
    aes(x = x, y = predicted),
    inherit.aes = FALSE,
    size = 3,
    colour = "#225588"
  ) +
  scale_y_continuous(
    limits = c(0, NA),
    expand = expansion(mult = c(0, 0.15))
  ) +
  scale_fill_manual(
    values = c(
      "No reuse" = "#A6CEE3",
      "Reuse" = "#4477AA"
    )
  ) +
  labs(
    x = "Wintering site reuse",
    y = "Mean wintering ODBA (g)"
  ) +
  theme_classic(base_size = 14) +
  theme_classic(base_size = 14) +
  theme(
    legend.position = "none",
    axis.title = element_text(face = "plain", size = 18),
    axis.text = element_text(size = 14),
    axis.line = element_line(colour = "black", linewidth = 1),
    panel.background = element_rect(fill = "white", colour = NA),
    plot.background  = element_rect(fill = "white", colour = NA)
  )

p_wodba_reuse



# 11. m_payoffs ----

##table ----


# 1. Fixed effects
fix <- broom.mixed::tidy(
  m_payoffs,
  effects = "fixed",
  conf.int = TRUE
) %>%
  mutate(
    Parameter = dplyr::recode(
      term,
      "(Intercept)" = "Intercept",
      "p_ep_sc" = "Previous energy expenditure (scaled)",
      "age" = "Age",
      "p_winlat" = "Previous wintering latitude",
      "p_dist" = "Previous distance",
      "max_age" = "Maximum age"
    ),
    Estimate = sprintf("%.3f", estimate),
    SE = sprintf("%.3f", std.error),
    `95% CI` = sprintf(
      "[%.3f, %.3f]",
      conf.low, conf.high
    ),
    `Odds ratio (95% CI)` = sprintf(
      "%.2f [%.2f, %.2f]",
      exp(estimate),
      exp(conf.low),
      exp(conf.high)
    ),
    `p-value` = ifelse(
      p.value < 0.001,
      "<0.001",
      sprintf("%.3f", p.value)
    )
  ) %>%
  dplyr::select(
    Parameter,
    Estimate,
    SE,
    `95% CI`,
    `Odds ratio (95% CI)`,
    `p-value`
  )

# 2. Random effects
vc <- VarCorr(m_payoffs)$cond$individual

sd_ind <- sqrt(vc[1, 1])

# Theoretical residual SD for binomial-logit model
sd_resid <- pi / sqrt(3)

random <- tibble(
  Parameter = c(
    "Individual intercept SD",
    "Residual SD (latent scale)"
  ),
  Estimate = sprintf(
    "%.3f",
    c(sd_ind, sd_resid)
  ),
  SE = "",
  `95% CI` = "",
  `Odds ratio (95% CI)` = "",
  `p-value` = ""
)

# 3. Model statistics
r2 <- performance::r2_nakagawa(m_payoffs)

stats <- tibble(
  Parameter = c(
    "Marginal R²",
    "Conditional R²",
    "Observations",
    "Individuals",
    "AIC",
    "BIC",
    "Log-likelihood"
  ),
  Estimate = c(
    sprintf("%.3f", r2$R2_marginal),
    sprintf("%.3f", r2$R2_conditional),
    as.character(nobs(m_payoffs)),
    as.character(nlevels(
      model.frame(m_payoffs)$individual
    )),
    sprintf("%.1f", AIC(m_payoffs)),
    sprintf("%.1f", BIC(m_payoffs)),
    sprintf("%.1f", as.numeric(logLik(m_payoffs)))
  ),
  SE = "",
  `95% CI` = "",
  `Odds ratio (95% CI)` = "",
  `p-value` = ""
)

# 4. Section headers
section <- function(label) {
  tibble(
    Parameter = label,
    Estimate = "",
    SE = "",
    `95% CI` = "",
    `Odds ratio (95% CI)` = "",
    `p-value` = ""
  )
}

# 5. Combine
tab <- bind_rows(
  section("Fixed effects"),
  fix,
  section("Random effects"),
  random,
  section("Model statistics"),
  stats
)

# 6. Publication-ready table
ft <- flextable(tab) %>%
  theme_booktabs() %>%
  bold(
    i = which(tab$Parameter %in% c(
      "Fixed effects",
      "Random effects",
      "Model statistics"
    )),
    j = 1,
    bold = TRUE
  ) %>%
  autofit() %>%
  add_footer_lines(
    paste(
      "Binomial GLMM with logit link.",
      "Odds ratios are exponentiated fixed-effect coefficients.",
      "95% confidence intervals are Wald intervals.",
      "Previous energy expenditure was standardised.",
      "Residual SD is the theoretical logistic SD",
      "on the latent scale."
    )
  )

# View table
ft

# Export to Word
save_as_docx(ft,
  path = "C:/Users/asaralkar/PhD/R_Stuff/Storks/rds files/hourly data wintering/VSCOR_all_ind_290825/chp1_models/Revised/Tables/m_payoffs_201126.docx"
)


##plot ----

mod_data <- model.frame(m_payoffs)

# Recover original data for plotting
plot_data <- p_dba_mean %>%
  filter(!is.na(win_reuse)) %>%
  mutate(
    p_ep_z = as.numeric(p_ep_sc))

# Calculate mean and SD of original p_ep
ep_mean <- mean(plot_data$p_ep, na.rm = TRUE)
ep_sd <- sd(plot_data$p_ep, na.rm = TRUE)


# Generate predictions
pred_ep <- as.data.frame(
  ggpredict(
    m_payoffs,
    terms = "p_ep_sc [all]",
    condition = c(
      age = mean(mod_data$age, na.rm = TRUE),
      p_winlat = mean(mod_data$p_winlat, na.rm = TRUE),
      p_dist = mean(mod_data$p_dist, na.rm = TRUE),
      max_age = mean(mod_data$max_age, na.rm = TRUE)
    ),
    type = "fixed"
  )
)

# Back-transform predicted values
pred_ep <- pred_ep %>%
  mutate(
    p_ep_original = x * ep_sd + ep_mean
  )

p_ep <- ggplot(
  pred_ep,
  aes(x = p_ep_original, y = predicted)
) +
  # 95% confidence interval
  geom_ribbon(
    aes(ymin = conf.low, ymax = conf.high),
    fill = "#4477AA",
    alpha = 0.2
  ) +
  # Model predictions
  geom_line(
    colour = "#225588",
    linewidth = 1.2
  ) +
  # Raw observations (original scale)
  geom_jitter(
    data = plot_data,
    aes(
      x = p_ep,
      y = win_reuse
    ),
    inherit.aes = FALSE,
    width = 0,
    height = 0.04,
    alpha = 0.35,
    size = 1.5,
    colour = "grey30"
  ) +
  scale_y_continuous(
    limits = c(0, 1),
    breaks = seq(0, 1, 0.2)
  ) +
  labs(
    x = "Energy expenditure (migrations + wintering) in previous year (g)",
    y = "Probability of returning to previous wintering site"
  ) +
  theme_classic(base_size = 14) +
  theme(
    axis.title = element_text(face = "plain", size = 18),
    axis.text = element_text(size = 14),
    axis.line = element_line(colour = "black", linewidth = 1),
    panel.background = element_rect(fill = "white", colour = NA),
    plot.background  = element_rect(fill = "white", colour = NA)
  )

p_ep



# 12. m_an ----

# Create model comparison table
tab <- tibble(
  Model = c("Homoscedastic", "Heteroscedastic"),
  df = c(6, 12),
  AIC = c(1544.640, 1507.516),
  BIC = c(1565.745, 1549.726),
  logLik = c(-766.3200, -741.7582),
  Comparison = c("—", "1 vs 2"),
  `Likelihood ratio` = c(NA, 49.12365),
  `p-value` = c("—", "<0.0001")
) %>%
  mutate(
    AIC = sprintf("%.2f", AIC),
    BIC = sprintf("%.2f", BIC),
    logLik = sprintf("%.2f", logLik),
    `Likelihood ratio` = ifelse(
      is.na(`Likelihood ratio`),
      "—",
      sprintf("%.2f", `Likelihood ratio`)
    )
  )

# Create flextable
ft <- flextable(tab) %>%
  theme_booktabs() %>%
  bold(i = 2, bold = TRUE) %>%
  flextable::align(
    j = 2:ncol(tab),
    align = "center",
    part = "all"
  ) %>%
  autofit() %>%
  add_footer_lines(
    "Models compared using a likelihood-ratio test. The heteroscedastic model provides a significantly better fit."
  )

# Display
ft

# Export to Word
save_as_docx(ft,
  path = "C:/Users/asaralkar/PhD/R_Stuff/Storks/rds files/hourly data wintering/VSCOR_all_ind_290825/chp1_models/Revised/Tables/m_an_261126.docx"
)