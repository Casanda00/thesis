# ==============================================================================
# Method 2: Point Level (Intra-road) Prediction (Model 5) — FULL SCRIPT
#
# Method 2 concept:
#   - Same fixed/random structure as Method 1 (random intercept by Road_ID),
#     but validation is at the ROAD-POINT level (NEW_ID) rather than road blocks.
#   - This is intra-road prediction: hold out one ROAD POINT (NEW_ID) at a time,
#     while keeping other points from the same road in training.
#
# Model 5 corresponds to Model 1 predictors (CHM + wetness):
#   FWD.avg ~ dCHM + dtw_0.5mean + twi_16mmean  + (1 | Road_ID)
#
# Critical data handling for CHM models:
#   - CHM is only available on OFFSET points (tree/canopy samples), NOT on field_data points.
#   - FWD is measured at field_data points. Therefore:
#       1) Propagate FWD.avg (and FWD.left/right if desired) from field_data rows
#          to all rows with the same NEW_ID (including offset rows).
#       2) Use ONLY offset rows for modeling (Point_type != "field_data"),
#          because those rows contain dCHM.
#
# Validation:
#   - PRIMARY: NEW_ID-LOOCV (Leave-One-Road-Point-Out), using marginal predictions (level=0)
#   - Group K-fold CV is dropped (per your instruction)
#
# Plot preferences:
#   1) Residual plots WITHOUT whiskers
#   2) Remove ALL plot texts; keep x/y labels only
#   3) Greyscale only
#   4) theme_bw default sizes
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
# Step 3: Propagate FWD from field_data rows to offset rows by NEW_ID
# ==============================================================================
field_fwd <- dat %>%
  filter(Point_type == "field_data") %>%
  select(NEW_ID, FWD.left, FWD.right, FWD.avg)

cat("\n===================== FWD PROPAGATION CHECKS =====================\n")
cat("Unique NEW_ID in full table:", dplyr::n_distinct(dat$NEW_ID), "\n")
cat("Unique NEW_ID in field_data rows:", dplyr::n_distinct(field_fwd$NEW_ID), "\n")
cat("Field_data NEW_ID with missing FWD:",
    sum(is.na(field_fwd$FWD.avg)), "\n")

dup_field <- field_fwd %>%
  count(NEW_ID) %>%
  filter(n > 1)
cat("Field_data NEW_ID with >1 field row (should be rare/none):", nrow(dup_field), "\n")
cat("===============================================================\n")

# Left join so every row (including offset) gets the field-measured FWD
dat <- dat %>%
  select(-FWD.left, -FWD.right, -FWD.avg) %>%
  left_join(field_fwd, by = "NEW_ID")

# ==============================================================================
# Step 4: Filter Data for Method 2, Model 5 (OFFSET ONLY; CHM-required)
# ==============================================================================
dat_model5 <- dat %>%
  filter(
    Point_type != "field_data",   # offset rows only
    !is.na(FWD.avg),
    !is.na(dCHM),
    !is.na(dtw_0.5mean),
    !is.na(twi_16mmean),
    !is.na(Road_ID),
    !is.na(NEW_ID)
  ) %>%
  droplevels()

cat("\n===================== DATA SUMMARY (METHOD 2, OFFSET ONLY) =====================\n")
cat("N observations (offset rows):", nrow(dat_model5), "\n")
cat("N roads (Road_ID levels):", nlevels(dat_model5$Road_ID), "\n")
cat("Avg obs/road:", round(nrow(dat_model5) / nlevels(dat_model5$Road_ID), 2), "\n")
cat("Unique NEW_ID (road points represented):", dplyr::n_distinct(dat_model5$NEW_ID), "\n")

tmp_cnt <- dat_model5 %>%
  count(NEW_ID, name = "n_offset_rows")
cat("Offset rows per NEW_ID (summary):\n")
print(summary(tmp_cnt$n_offset_rows))
cat("===========================================================================\n")

# ==============================================================================
# Step 5: Fit Mixed-Effects Model (Model 5; same as Method 1 Model 1 predictors)
# ==============================================================================
model_formula <- FWD.avg ~ dCHM + dtw_0.5mean + twi_16mmean

m5 <- lme(
  fixed  = model_formula,
  random = ~ 1 | Road_ID,
  data   = dat_model5,
  method = "REML"
)

cat("\nModel 5 Summary (REML):\n")
print(summary(m5))

m5_ml <- update(m5, method = "ML")

# ==============================================================================
# Step 6: Mixed-Model Evaluation Workflow (AIC/BIC, LRT, Variance, ICC, R²m/R²c)
# ==============================================================================
ic_tbl <- data.frame(
  Model  = c("m5_REML", "m5_ML"),
  AIC    = c(AIC(m5), AIC(m5_ml)),
  BIC    = c(BIC(m5), BIC(m5_ml)),
  logLik = c(as.numeric(logLik(m5)), as.numeric(logLik(m5_ml)))
)

cat("\nInformation Criteria:\n")
print(ic_tbl)

m0_ml_fixed_only <- gls(
  model_formula,
  data   = dat_model5,
  method = "ML"
)

lrt_random <- anova(m0_ml_fixed_only, m5_ml)

cat("\nLikelihood Ratio Test (Fixed-only GLS vs Mixed with random intercept; ML):\n")
print(lrt_random)

vc <- VarCorr(m5)
road_var <- as.numeric(vc[1, "Variance"])
res_var  <- as.numeric(vc[nrow(vc), "Variance"])
icc <- road_var / (road_var + res_var)

cat("\nVariance Components (REML):\n")
cat("  Road_ID (random intercept) variance:", round(road_var, 4), "\n")
cat("  Residual variance:", round(res_var, 4), "\n")
cat("  ICC (Road-level):", round(icc, 4), "\n")

fitted_fixed_only <- predict(m5, level = 0)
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
dat_model5 <- dat_model5 %>%
  mutate(
    Fitted_cond = fitted(m5),
    Fitted_fix  = fitted_fixed_only,
    Resid_raw   = resid(m5, type = "response"),
    Resid_pear  = resid(m5, type = "pearson"),
    Resid_norm  = resid(m5, type = "normalized")
  )

ranef_df <- ranef(m5)
ranef_df$Road_ID <- rownames(ranef_df)
colnames(ranef_df)[1] <- "u0_Road"

strip_plot_text_xy_only <- function(p) {
  p +
    theme(
      legend.position = "none",
      plot.title      = element_blank(),
      plot.subtitle   = element_blank(),
      plot.caption    = element_blank()
    )
}

p_assump1 <- ggplot(dat_model5, aes(x = Fitted_cond, y = Resid_norm)) +
  geom_hline(yintercept = 0, linewidth = 1, color = "grey20") +
  geom_point(alpha = 0.55, size = 2, color = "grey50") +
  geom_smooth(method = "loess", se = FALSE, linetype = "dashed", color = "grey20") +
  xlab(expression("Conditional fitted FWD (MN/" * m^2 * ")")) +
  ylab("Normalized residuals") +
  theme_bw(base_size = 14)
p_assump1 <- strip_plot_text_xy_only(p_assump1)

p_assump2 <- ggplot(dat_model5, aes(sample = Resid_norm)) +
  stat_qq(color = "grey20") +
  stat_qq_line(color = "grey20") +
  xlab("Theoretical quantiles") +
  ylab("Sample quantiles") +
  theme_bw(base_size = 14)
p_assump2 <- strip_plot_text_xy_only(p_assump2)

p_assump3 <- ggplot(dat_model5, aes(x = Fitted_cond, y = sqrt(abs(Resid_norm)))) +
  geom_point(alpha = 0.55, size = 2, color = "grey50") +
  geom_smooth(method = "loess", se = FALSE, linetype = "dashed", color = "grey20") +
  xlab(expression("Conditional fitted FWD (MN/" * m^2 * ")")) +
  ylab("Sqrt(|normalized residuals|)") +
  theme_bw(base_size = 14)
p_assump3 <- strip_plot_text_xy_only(p_assump3)

p_assump4 <- ggplot(ranef_df, aes(sample = u0_Road)) +
  stat_qq(color = "grey20") +
  stat_qq_line(color = "grey20") +
  xlab("Theoretical quantiles") +
  ylab("Sample quantiles") +
  theme_bw(base_size = 14)
p_assump4 <- strip_plot_text_xy_only(p_assump4)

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
# Step 9: PRIMARY Validation — NEW_ID-LOOCV (Leave-One-Road-Point-Out)
# ==============================================================================
newid_loocv_predict <- function(model_formula, data, point_id = "NEW_ID", group_var = "Road_ID") {
  points <- unique(data[[point_id]])
  preds  <- rep(NA_real_, nrow(data))
  
  cat("\nStarting NEW_ID-LOOCV (Leave-One-Road-Point-Out) loop...\n")
  cat("  N points (NEW_ID):", length(points), "\n")
  
  for (pid in points) {
    idx_test  <- which(data[[point_id]] == pid)
    idx_train <- which(data[[point_id]] != pid)
    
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

preds_newid <- newid_loocv_predict(model_formula, dat_model5, point_id = "NEW_ID", group_var = "Road_ID")

results_newid <- calc_metrics(dat_model5$FWD.avg, preds_newid)

obs_class_newid  <- classify_traffic(dat_model5$FWD.avg)
pred_class_newid <- classify_traffic(preds_newid)

agreement_newid <- mean(obs_class_newid == pred_class_newid, na.rm = TRUE) * 100
conf_newid <- table(Observed = obs_class_newid, Predicted = pred_class_newid, useNA = "ifany")

cat("\n================ NEW_ID-LOOCV RESULTS (POINT-LEVEL) ================\n")
cat("Numeric metrics (NEW_ID-LOOCV):\n"); print(results_newid)
cat("Trafficability Class Agreement (NEW_ID-LOOCV):", round(agreement_newid, 1), "%\n")
cat("\nConfusion Matrix (NEW_ID-LOOCV):\n"); print(conf_newid)
cat("===============================================================\n")

per_newid_rmse <- dat_model5 %>%
  mutate(pred_newid = preds_newid) %>%
  group_by(NEW_ID) %>%
  summarise(
    n = n(),
    RMSE = sqrt(mean((FWD.avg - pred_newid)^2, na.rm = TRUE)),
    Bias = mean(pred_newid - FWD.avg, na.rm = TRUE),
    .groups = "drop"
  )

cat("\nPer-NEW_ID RMSE summary (NEW_ID-LOOCV):\n")
print(summary(per_newid_rmse$RMSE))

# ==============================================================================
# Step 10: Predictive Visualizations (NEW_ID-LOOCV predictions; x/y labels only)
# ==============================================================================
plot_newid <- data.frame(
  Observed  = dat_model5$FWD.avg,
  Predicted = preds_newid,
  Residuals = dat_model5$FWD.avg - preds_newid,
  Road_ID   = dat_model5$Road_ID,
  NEW_ID    = dat_model5$NEW_ID
)

p1 <- ggplot(plot_newid, aes(x = Predicted, y = Observed)) +
  geom_point(alpha = 0.6, size = 2.5, color = "grey20", fill = "white", shape = 21) +
  geom_abline(intercept = 0, slope = 1, color = "grey20", linetype = "dashed", linewidth = 1) +
  geom_smooth(method = "lm", color = "grey20", se = FALSE, linewidth = 0.8) +
  xlab(expression("Predicted FWD (MN /" * m^2 * ")")) +
  ylab(expression("Observed FWD (MN /" * m^2 * ")")) +
  theme_bw(base_size = 14)
p1 <- strip_plot_text_xy_only(p1)

p2 <- ggplot(plot_newid, aes(x = Predicted, y = Residuals)) +
  geom_hline(yintercept = 0, color = "grey20", linewidth = 1) +
  geom_point(alpha = 0.5, size = 2, color = "grey50") +
  geom_smooth(method = "loess", color = "grey20", se = FALSE,
              linetype = "dashed", alpha = 0.5) +
  xlab(expression("Predicted FWD (MN /" * m^2 * ")")) +
  ylab(expression("Residuals (MN /" * m^2 * ")")) +
  theme_bw(base_size = 14)
p2 <- strip_plot_text_xy_only(p2)

p3 <- ggplot(data.frame(FWD = dat_model5$FWD.avg, Class = obs_class_newid),
             aes(x = Class, y = FWD)) +
  geom_boxplot(outlier.alpha = 0.4, color = "grey20", fill = "white") +
  geom_jitter(width = 0.15, alpha = 0.45, size = 2, color = "grey40") +
  xlab("Trafficability class") +
  ylab(expression("Observed FWD (MN /" * m^2 * ")")) +
  theme_bw(base_size = 14)
p3 <- strip_plot_text_xy_only(p3)

class_df <- data.frame(
  Observed_Class  = obs_class_newid,
  Predicted_Class = pred_class_newid
) %>% filter(!is.na(Observed_Class), !is.na(Predicted_Class))

p4 <- ggplot(class_df, aes(x = Observed_Class, fill = Predicted_Class)) +
  geom_bar(position = "fill", color = "grey20") +
  scale_y_continuous(labels = function(x) paste0(round(x * 100), "%")) +
  xlab("Observed class") +
  ylab("Percent") +
  theme_bw(base_size = 14)
p4 <- strip_plot_text_xy_only(p4)

p5 <- ggplot(per_newid_rmse, aes(x = RMSE)) +
  geom_histogram(bins = 15, color = "black", fill = "white") +
  xlab("Per-NEW_ID RMSE (MN/m^2)") +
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
  N_obs   = nrow(dat_model5),
  N_roads = nlevels(dat_model5$Road_ID),
  N_points_NEW_ID = dplyr::n_distinct(dat_model5$NEW_ID),
  
  AIC_REML = AIC(m5),
  BIC_REML = BIC(m5),
  logLik_REML = as.numeric(logLik(m5)),
  AIC_ML   = AIC(m5_ml),
  BIC_ML   = BIC(m5_ml),
  logLik_ML = as.numeric(logLik(m5_ml)),
  
  Var_Road  = road_var,
  Var_Resid = res_var,
  ICC_Road  = icc,
  
  Var_Fixed      = var_fixed,
  R2_marginal    = R2_marginal,
  R2_conditional = R2_conditional,
  
  NEWID_LOOCV_R2       = as.numeric(results_newid["R2"]),
  NEWID_LOOCV_RMSE_pct = as.numeric(results_newid["RMSE_pct"]),
  NEWID_LOOCV_Bias_pct = as.numeric(results_newid["Bias_pct"]),
  NEWID_LOOCV_Class_Agreement_pct = agreement_newid,
  
  LRT_df = lrt_random$df[2],
  LRT_LR = lrt_random$L.Ratio[2],
  LRT_p  = lrt_random$`p-value`[2]
)

cat("\n===================== REPORT BLOCK =====================\n")
print(lapply(report_block, function(x) if (is.numeric(x)) round(x, 4) else x))
cat("========================================================\n")
