# ==============================================================================
# Method 1: Road Level Grouping (Model 1) — FULL SCRIPT (Evaluation + Diagnostics)
#
# IMPORTANT DATA LOGIC FOR CHM/dCHM MODELS:
#   - Field-measured FWD exists on parent "field_data" rows (NEW_ID = road point)
#   - CHM/dCHM exists only on child "offset" rows
#   - Therefore:
#       1) Propagate FWD.avg from field_data -> all rows sharing the same NEW_ID
#       2) Exclude parent field_data rows from modelling
#       3) Fit/predict using OFFSET rows ONLY (they contain dCHM)
#
# Method 1 validation goal:
#   - Predict FWD on completely NEW ROADS never measured
#   - Use LOGO-CV (Leave-One-Road-Out) by Road_ID
#   - Use marginal predictions (fixed effects only): level = 0
#
# Plot preferences (kept consistent with your latest style):
#   1) Residual plots WITHOUT whiskers (no stat_summary_bin)
#   2) Remove ALL plot texts (no title/subtitle/caption/legend); keep x/y labels only
#   3) Greyscale only (grey/black/white)
#   4) theme_bw default sizes
#
# ==============================================================================

# ==============================================================================
# Step 1: Setup and Data Loading
# ==============================================================================
rm(list = ls())

library(nlme)
library(dplyr)
library(ggplot2)

dat <- read.csv("all10.csv")

# ==============================================================================
# Step 2: Feature Engineering (Road grouping + dCHM)
# ==============================================================================
dat <- dat %>%
  mutate(
    NEW_ID_chr       = as.character(NEW_ID),
    NEW_road_created = sub("\\..*$", "", NEW_ID_chr),
    Road_ID          = as.factor(as.numeric(NEW_road_created)),
    dCHM             = X2020.2024_chm1 - X2008.2019_chm1
  )

# ==============================================================================
# Step 3: Propagate FWD.avg from parent field_data rows -> all rows with same NEW_ID
# ==============================================================================
fwd_lookup <- dat %>%
  filter(Point_type == "field_data") %>%
  group_by(NEW_ID) %>%
  summarise(
    FWD_from_field = {
      vals <- FWD.avg[!is.na(FWD.avg)]
      if (length(vals) == 0) NA_real_ else vals[1]
    },
    n_field_rows = n(),
    .groups = "drop"
  )

cat("\n===================== FWD PROPAGATION CHECKS =====================\n")
cat("Unique NEW_ID in full table:", length(unique(dat$NEW_ID)), "\n")
cat("Unique NEW_ID in field_data rows:", length(unique(dat$NEW_ID[dat$Point_type == "field_data"])), "\n")
cat("Field_data NEW_ID with missing FWD:", sum(is.na(fwd_lookup$FWD_from_field)), "\n")
cat("Field_data NEW_ID with >1 field row (should be rare/none):", sum(fwd_lookup$n_field_rows > 1), "\n")
cat("===============================================================\n")

dat <- dat %>%
  left_join(fwd_lookup %>% select(NEW_ID, FWD_from_field), by = "NEW_ID") %>%
  mutate(
    FWD.avg = ifelse(is.na(FWD.avg), FWD_from_field, FWD.avg)
  ) %>%
  select(-FWD_from_field)

# ==============================================================================
# Step 4: Filter Data for Model 1 (OFFSET ONLY; must have dCHM + DTW + TWI)
# ==============================================================================
dat_model1 <- dat %>%
  filter(
    Point_type != "field_data",
    !is.na(FWD.avg),
    !is.na(dCHM),
    !is.na(dtw_0.5mean),
    !is.na(twi_16mmean),
    !is.na(Road_ID),
    !is.na(NEW_ID)
  ) %>%
  droplevels()

cat("\n===================== DATA SUMMARY (MODEL 1, OFFSET ONLY) =====================\n")
cat("N observations:", nrow(dat_model1), "\n")
cat("N roads (Road_ID levels):", nlevels(dat_model1$Road_ID), "\n")
cat("Avg obs/road:", round(nrow(dat_model1) / nlevels(dat_model1$Road_ID), 2), "\n")
cat("Unique NEW_ID (road points represented):", length(unique(dat_model1$NEW_ID)), "\n")
cat("Offset rows per NEW_ID (summary):\n")
print(summary(as.numeric(table(dat_model1$NEW_ID))))
cat("===========================================================================\n")

# ==============================================================================
# Step 5: Fit Mixed-Effects Model (Model 1)
# ==============================================================================
model_formula <- FWD.avg ~ dCHM + dtw_0.5mean + twi_16mmean

m1 <- lme(
  fixed  = model_formula,
  random = ~ 1 | Road_ID,
  data   = dat_model1,
  method = "REML"
)

cat("\nModel 1 Summary (REML):\n")
print(summary(m1))

m1_ml <- update(m1, method = "ML")

# ==============================================================================
# Step 6: Mixed-Model Evaluation Workflow (AIC/BIC, LRT, Variance, ICC, R²m/R²c)
# ==============================================================================
ic_tbl <- data.frame(
  Model  = c("m1_REML", "m1_ML"),
  AIC    = c(AIC(m1), AIC(m1_ml)),
  BIC    = c(BIC(m1), BIC(m1_ml)),
  logLik = c(as.numeric(logLik(m1)), as.numeric(logLik(m1_ml)))
)

cat("\nInformation Criteria:\n")
print(ic_tbl)

m0_ml_fixed_only <- gls(
  model_formula,
  data   = dat_model1,
  method = "ML"
)

lrt_random <- anova(m0_ml_fixed_only, m1_ml)

cat("\nLikelihood Ratio Test (Fixed-only GLS vs Mixed with random intercept; ML):\n")
print(lrt_random)

vc <- VarCorr(m1)
road_var <- as.numeric(vc[1, "Variance"])
res_var  <- as.numeric(vc[nrow(vc), "Variance"])
icc <- road_var / (road_var + res_var)

cat("\nVariance Components (REML):\n")
cat("  Road_ID (random intercept) variance:", round(road_var, 4), "\n")
cat("  Residual variance:", round(res_var, 4), "\n")
cat("  ICC (Road-level):", round(icc, 4), "\n")

fitted_fixed_only <- predict(m1, level = 0)
var_fixed <- var(fitted_fixed_only, na.rm = TRUE)

R2_marginal <- var_fixed / (var_fixed + road_var + res_var)
R2_conditional <- (var_fixed + road_var) / (var_fixed + road_var + res_var)

cat("\nExplained Variance (Nakagawa-style R² for LMM):\n")
cat("  Var(fixed)   :", round(var_fixed, 4), "\n")
cat("  Var(random)  :", round(road_var, 4), "\n")
cat("  Var(residual):", round(res_var, 4), "\n")
cat("  R²_marginal  :", round(R2_marginal, 3), "\n")
cat("  R²_conditional:", round(R2_conditional, 3), "\n")

# ==============================================================================
# Step 7: Assumption Diagnostics (Model-based; In-sample)
# ==============================================================================
dat_model1 <- dat_model1 %>%
  mutate(
    Fitted_cond = fitted(m1),
    Fitted_fix  = fitted_fixed_only,
    Resid_raw   = resid(m1, type = "response"),
    Resid_pear  = resid(m1, type = "pearson"),
    Resid_norm  = resid(m1, type = "normalized")
  )

ranef_df <- ranef(m1)
ranef_df$Road_ID <- rownames(ranef_df)
colnames(ranef_df)[1] <- "u0_Road"

# Helper: remove all plot text except x/y axis names
strip_plot_text_xy_only <- function(p) {
  p +
    theme(
      legend.position = "none",
      plot.title      = element_blank(),
      plot.subtitle   = element_blank(),
      plot.caption    = element_blank()
    )
}

# Residuals vs fitted (conditional)
p_assump1 <- ggplot(dat_model1, aes(x = Fitted_cond, y = Resid_norm)) +
  geom_hline(yintercept = 0, linewidth = 1, color = "grey20") +
  geom_point(alpha = 0.55, size = 2, color = "grey50") +
  geom_smooth(method = "loess", se = FALSE, linetype = "dashed", color = "grey20") +
  xlab(expression("Conditional fitted FWD (MN/" * m^2 * ")")) +
  ylab("Normalized residuals") +
  theme_bw(base_size = 14)
p_assump1 <- strip_plot_text_xy_only(p_assump1)

# Q-Q of residuals
p_assump2 <- ggplot(dat_model1, aes(sample = Resid_norm)) +
  stat_qq(color = "grey20") +
  stat_qq_line(color = "grey20") +
  xlab("Theoretical quantiles") +
  ylab("Sample quantiles") +
  theme_bw(base_size = 14)
p_assump2 <- strip_plot_text_xy_only(p_assump2)

# Scale-location
p_assump3 <- ggplot(dat_model1, aes(x = Fitted_cond, y = sqrt(abs(Resid_norm)))) +
  geom_point(alpha = 0.55, size = 2, color = "grey50") +
  geom_smooth(method = "loess", se = FALSE, linetype = "dashed", color = "grey20") +
  xlab(expression("Conditional fitted FWD (MN/" * m^2 * ")")) +
  ylab("Sqrt(|normalized residuals|)") +
  theme_bw(base_size = 14)
p_assump3 <- strip_plot_text_xy_only(p_assump3)

# Q-Q of random intercepts
p_assump4 <- ggplot(ranef_df, aes(sample = u0_Road)) +
  stat_qq(color = "grey20") +
  stat_qq_line(color = "grey20") +
  xlab("Theoretical quantiles") +
  ylab("Sample quantiles") +
  theme_bw(base_size = 14)
p_assump4 <- strip_plot_text_xy_only(p_assump4)

# Random intercepts by road
p_assump5 <- ggplot(ranef_df, aes(x = reorder(Road_ID, u0_Road), y = u0_Road)) +
  geom_hline(yintercept = 0, linewidth = 1, color = "grey20") +
  geom_point(alpha = 0.8, size = 2.5, color = "grey20") +
  coord_flip() +
  xlab("Road_ID") +
  ylab("Random intercept (u0)") +
  theme_bw(base_size = 12)
p_assump5 <- strip_plot_text_xy_only(p_assump5)

print(p_assump1)
print(p_assump2)
print(p_assump3)
print(p_assump4)
print(p_assump5)

# ==============================================================================
# Step 8: Helpers (Metrics + Classification)
# ==============================================================================
calc_metrics <- function(y, yhat) {
  ybar <- mean(y, na.rm = TRUE)
  R2 <- 1 - sum((y - yhat)^2, na.rm = TRUE) / sum((y - ybar)^2, na.rm = TRUE)
  RMSE_val <- sqrt(mean((y - yhat)^2, na.rm = TRUE))
  RMSE_pct <- (RMSE_val / ybar) * 100
  Bias_pct <- (mean(yhat - y, na.rm = TRUE) / ybar) * 100
  c(R2 = R2, RMSE_pct = RMSE_pct, Bias_pct = Bias_pct)
}

classify_traffic <- function(FWD) {
  cut(
    FWD,
    breaks = c(-Inf, 30, 50, 60, Inf),
    labels = c("Winter", "Dry Summer", "Summer", "All-year"),
    right = TRUE
  )
}

# ==============================================================================
# Step 9: PRIMARY Validation — LOGO-CV (Leave-One-Road-Out) for NEW ROADS
# ==============================================================================
logo_cv_predict <- function(model_formula, data, group_var) {
  groups <- unique(data[[group_var]])
  preds <- rep(NA_real_, nrow(data))
  
  cat("\nStarting LOGO-CV (Leave-One-Road-Out) loop...\n")
  cat("  N groups:", length(groups), "\n")
  
  for (g in groups) {
    idx_test  <- which(data[[group_var]] == g)
    idx_train <- which(data[[group_var]] != g)
    
    train_data <- data[idx_train, , drop = FALSE]
    test_data  <- data[idx_test,  , drop = FALSE]
    
    tryCatch({
      m_cv <- lme(
        fixed  = model_formula,
        random = as.formula(paste("~ 1 |", group_var)),
        data   = train_data,
        method = "REML"
      )
      preds[idx_test] <- predict(m_cv, newdata = test_data, level = 0)
    }, error = function(e) {
      preds[idx_test] <- NA_real_
    })
  }
  preds
}

preds_logo <- logo_cv_predict(model_formula, dat_model1, "Road_ID")

results_logo <- calc_metrics(dat_model1$FWD.avg, preds_logo)

obs_class_logo  <- classify_traffic(dat_model1$FWD.avg)
pred_class_logo <- classify_traffic(preds_logo)

agreement_logo <- mean(obs_class_logo == pred_class_logo, na.rm = TRUE) * 100
conf_logo <- table(Observed = obs_class_logo, Predicted = pred_class_logo, useNA = "ifany")

cat("\n================ LOGO-CV RESULTS (NEW ROADS) ================\n")
cat("Numeric metrics (LOGO-CV):\n"); print(results_logo)
cat("Trafficability Class Agreement (LOGO-CV):", round(agreement_logo, 1), "%\n")
cat("\nConfusion Matrix (LOGO-CV):\n"); print(conf_logo)
cat("=============================================================\n")

per_road_rmse <- dat_model1 %>%
  mutate(pred_logo = preds_logo) %>%
  group_by(Road_ID) %>%
  summarise(
    n = n(),
    RMSE = sqrt(mean((FWD.avg - pred_logo)^2, na.rm = TRUE)),
    Bias = mean(pred_logo - FWD.avg, na.rm = TRUE),
    .groups = "drop"
  )

cat("\nPer-road RMSE summary (LOGO-CV):\n")
print(summary(per_road_rmse$RMSE))

# ==============================================================================
# Step 10: Predictive Visualizations (LOGO-CV predictions; x/y labels only)
# ==============================================================================
plot_logo <- data.frame(
  Observed  = dat_model1$FWD.avg,
  Predicted = preds_logo,
  Residuals = dat_model1$FWD.avg - preds_logo,
  Road_ID   = dat_model1$Road_ID
)

p1 <- ggplot(plot_logo, aes(x = Predicted, y = Observed)) +
  geom_point(alpha = 0.6, size = 2.5, color = "grey20", fill = "white", shape = 21) +
  geom_abline(intercept = 0, slope = 1, color = "grey20", linetype = "dashed", linewidth = 1) +
  geom_smooth(method = "lm", color = "grey20", se = FALSE, linewidth = 0.8) +
  xlab(expression("Predicted FWD (MN /" * m^2 * ")")) +
  ylab(expression("Observed FWD (MN /" * m^2 * ")")) +
  theme_bw(base_size = 14)
p1 <- strip_plot_text_xy_only(p1)

p2 <- ggplot(plot_logo, aes(x = Predicted, y = Residuals)) +
  geom_hline(yintercept = 0, color = "grey20", linewidth = 1) +
  geom_point(alpha = 0.5, size = 2, color = "grey50") +
  geom_smooth(method = "loess", color = "grey20", se = FALSE,
              linetype = "dashed", alpha = 0.5) +
  xlab(expression("Predicted FWD (MN /" * m^2 * ")")) +
  ylab(expression("Residuals (MN /" * m^2 * ")")) +
  theme_bw(base_size = 14)
p2 <- strip_plot_text_xy_only(p2)

# Observed FWD by trafficability class (observed)
p3 <- ggplot(data.frame(FWD = dat_model1$FWD.avg, Class = obs_class_logo),
             aes(x = Class, y = FWD)) +
  geom_boxplot(outlier.alpha = 0.4, color = "grey20", fill = "white") +
  geom_jitter(width = 0.15, alpha = 0.45, size = 2, color = "grey40") +
  xlab("Trafficability class") +
  ylab(expression("Observed FWD (MN /" * m^2 * ")")) +
  theme_bw(base_size = 14)
p3 <- strip_plot_text_xy_only(p3)

# Class composition (Predicted vs Observed) — uses fill but still greyscale-friendly
class_df <- data.frame(
  Observed_Class  = obs_class_logo,
  Predicted_Class = pred_class_logo
) %>% filter(!is.na(Observed_Class), !is.na(Predicted_Class))

p4 <- ggplot(class_df, aes(x = Observed_Class, fill = Predicted_Class)) +
  geom_bar(position = "fill", color = "grey20") +
  scale_y_continuous(labels = function(x) paste0(round(x * 100), "%")) +
  xlab("Observed class") +
  ylab("Percent") +
  theme_bw(base_size = 14)
p4 <- strip_plot_text_xy_only(p4)

# Per-road RMSE histogram
p5 <- ggplot(per_road_rmse, aes(x = RMSE)) +
  geom_histogram(bins = 15, color = "black", fill = "white") +
  xlab("Per-road RMSE (MN/m^2)") +
  ylab("Count") +
  theme_bw(base_size = 14)
p5 <- strip_plot_text_xy_only(p5)

print(p1)
print(p2)
print(p3)
print(p4)
print(p5)

# ==============================================================================
# Step 11: Report Block
# ==============================================================================
report_block <- list(
  N_obs   = nrow(dat_model1),
  N_roads = nlevels(dat_model1$Road_ID),
  N_points_NEW_ID = length(unique(dat_model1$NEW_ID)),
  
  AIC_REML = AIC(m1),
  BIC_REML = BIC(m1),
  logLik_REML = as.numeric(logLik(m1)),
  AIC_ML   = AIC(m1_ml),
  BIC_ML   = BIC(m1_ml),
  logLik_ML = as.numeric(logLik(m1_ml)),
  
  Var_Road  = road_var,
  Var_Resid = res_var,
  ICC_Road  = icc,
  
  Var_Fixed      = var_fixed,
  R2_marginal    = R2_marginal,
  R2_conditional = R2_conditional,
  
  LOGO_R2        = as.numeric(results_logo["R2"]),
  LOGO_RMSE_pct  = as.numeric(results_logo["RMSE_pct"]),
  LOGO_Bias_pct  = as.numeric(results_logo["Bias_pct"]),
  LOGO_Class_Agreement_pct = agreement_logo,
  
  LRT_df = lrt_random$df[2],
  LRT_LR = lrt_random$L.Ratio[2],
  LRT_p  = lrt_random$`p-value`[2]
)

cat("\n===================== REPORT BLOCK =====================\n")
print(lapply(report_block, function(x) if (is.numeric(x)) round(x, 4) else x))
cat("========================================================\n")
