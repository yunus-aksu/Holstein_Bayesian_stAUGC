# ==============================================================================
# SCRIPT 3 : AR(1) Sensitivity Check, Full Posterior stAUGC (kg*day),
#            Posterior Rank Uncertainty, Metric Correlations (with Bootstrap CI)
#            & Threshold/Window Sensitivity
# ==============================================================================

library(brms)
library(dplyr)
library(tidyr)
library(readxl)
library(posterior)
library(loo)

set.seed(12345)

# ------------------------------------------------------------------------------
# 1. LOAD DATA WITH CONSISTENT ANONYMISED IDs
# ------------------------------------------------------------------------------

df_raw <- read_excel("heifers.xlsx")
colnames(df_raw) <- c("Original_ID", "Day", "BW")
df_raw <- df_raw %>%
  mutate(
    Original_ID = as.character(Original_ID),
    Day = as.numeric(Day),
    BW  = as.numeric(BW)
  ) %>%
  drop_na()

id_map <- read.csv("00_Animal_ID_Mapping_INTERNAL_ONLY.csv", stringsAsFactors = FALSE) %>%
  mutate(Original_ID = as.character(Original_ID), Animal_ID = as.character(Animal_ID))

df <- df_raw %>%
  left_join(id_map, by = "Original_ID") %>%
  mutate(
    Animal_ID = as.factor(Animal_ID),
    Day_s     = ifelse(Day <= 0, 1e-4, Day) / 100
  ) %>%
  arrange(Animal_ID, Day) %>%
  select(Animal_ID, Day, Day_s, BW)

# ------------------------------------------------------------------------------
# 2. DATASET SUMMARY & THRESHOLD COVERAGE (INTERPOLATION vs EXTRAPOLATION)
# ------------------------------------------------------------------------------

animal_obs <- df %>%
  group_by(Animal_ID) %>%
  summarise(
    N_obs            = n(),
    Day_first        = min(Day),
    Day_last         = max(Day),
    Span_Days        = max(Day) - min(Day),
    BW_first         = first(BW),
    BW_last          = last(BW),
    BW_min           = min(BW),
    BW_max           = max(BW),
    Obs_ADG          = (last(BW) - first(BW)) / (max(Day) - min(Day)),
    Slope_ADG        = coef(lm(BW ~ Day))[2],
    In_Obs_Range_200 = (min(BW) <= 200 & max(BW) >= 200),
    In_Obs_Range_228 = (min(BW) <= 228 & max(BW) >= 228),
    In_Obs_Range_250 = (min(BW) <= 250 & max(BW) >= 250),
    In_Obs_Range_375 = (min(BW) <= 375 & max(BW) >= 375),
    .groups          = "drop"
  )

cat("\n=== DATASET SUMMARY & THRESHOLD COVERAGE ===\n")
cat("Total animals:", nrow(animal_obs), "| Total records:", nrow(df), "\n")
cat("Records/animal: Median =", median(animal_obs$N_obs),
    "| Range =", min(animal_obs$N_obs), "-", max(animal_obs$N_obs), "\n")
cat("Initial BW (kg): Mean =", round(mean(animal_obs$BW_first), 2),
    "SD =", round(sd(animal_obs$BW_first), 2),
    "Range =", round(min(animal_obs$BW_first), 1), "-", round(max(animal_obs$BW_first), 1), "\n")
cat("Final BW (kg):   Mean =", round(mean(animal_obs$BW_last), 2),
    "SD =", round(sd(animal_obs$BW_last), 2),
    "Range =", round(min(animal_obs$BW_last), 1), "-", round(max(animal_obs$BW_last), 1), "\n")
cat("Observed range covers 200 kg:", sum(animal_obs$In_Obs_Range_200), "/", nrow(animal_obs), "\n")
cat("Observed range covers 228 kg:", sum(animal_obs$In_Obs_Range_228), "/", nrow(animal_obs), "\n")
cat("Observed range covers 250 kg:", sum(animal_obs$In_Obs_Range_250), "/", nrow(animal_obs), "\n")
cat("Observed range covers 375 kg:", sum(animal_obs$In_Obs_Range_375), "/", nrow(animal_obs), "\n")

# ------------------------------------------------------------------------------
# 3. LOAD PRIMARY IID MODEL & FIT AR(1) SENSITIVITY MODEL
# ------------------------------------------------------------------------------

fit_iid <- readRDS("fitted_models_v2/fit_Logistic.rds")

# Discrete lag-1 autocorrelation across consecutive weighings ordered by Day
f_log_ar1 <- bf(
  BW ~ A / (1 + exp(logB) * exp(-exp(logk) * Day_s)),
  A + logB + logk ~ 1 + (1 | Animal_ID),
  autocor = ~ ar(time = Day, gr = Animal_ID, p = 1),
  nl = TRUE
)

priors_ar1 <- c(
  prior(normal(621.8, 95.2), nlpar = "A", lb = 450, ub = 850),
  prior(normal(1.8, 0.5), nlpar = "logB"),
  prior(normal(0.7, 1.0), nlpar = "logk"),
  prior(student_t(3, 0, 50), class = "sd", nlpar = "A"),
  prior(student_t(3, 0, 0.3), class = "sd", nlpar = "logB"),
  prior(student_t(3, 0, 0.5), class = "sd", nlpar = "logk"),
  prior(student_t(3, 0, 20), class = "sigma"),
  prior(normal(0, 0.5), class = "ar")
)

cat("\nFitting Hierarchical Logistic NLMM with AR(1) sensitivity structure...\n")
fit_ar1 <- brm(
  formula   = f_log_ar1,
  data      = df,
  prior     = priors_ar1,
  family    = gaussian(),
  init      = 0,
  save_pars = save_pars(all = TRUE),
  chains    = 4,
  iter      = 4000,
  warmup    = 2000,
  cores     = 4,
  control   = list(adapt_delta = 0.99, max_treedepth = 12),
  seed      = 12345,
  silent    = 2,
  refresh   = 1000
)

saveRDS(fit_ar1, "fitted_models_v2/fit_Logistic_AR1.rds")

# Diagnostics for AR(1) (dynamic variable name lookup)
draws_ar1 <- as_draws_df(fit_ar1)
ds_ar1    <- summarise_draws(draws_ar1, "rhat", "ess_bulk", "ess_tail")
n_div_ar1 <- sum(nuts_params(fit_ar1)$Value[nuts_params(fit_ar1)$Parameter == "divergent__"])
ar_var    <- grep("^ar\\[", variables(fit_ar1), value = TRUE)[1]
if (is.na(ar_var)) stop("AR(1) parameter not found in fit_ar1.")
ar_draws  <- draws_ar1[[ar_var]]

# Standard PSIS-LOO (do NOT use moment_match = TRUE on AR(1) to prevent stalling)
loo_iid <- loo(fit_iid)
loo_ar1 <- loo(fit_ar1)

cat("\n=== AR(1) SENSITIVITY DIAGNOSTICS ===\n")
cat("AR(1) Max Rhat:", round(max(ds_ar1$rhat, na.rm = TRUE), 4),
    "| Min Bulk ESS:", round(min(ds_ar1$ess_bulk, na.rm = TRUE), 0),
    "| Divergences:", n_div_ar1, "\n")
cat("AR(1) phi:", round(mean(ar_draws), 4),
    "(95% CrI:", round(quantile(ar_draws, 0.025), 4), "-",
    round(quantile(ar_draws, 0.975), 4), ")\n")
cat("Pareto k > 0.7 -> IID:", sum(loo_iid$diagnostics$pareto_k > 0.7),
    "| AR(1):", sum(loo_ar1$diagnostics$pareto_k > 0.7), "\n")

# ------------------------------------------------------------------------------
# 4. OVERFLOW-SAFE EXACT POSTERIOR stAUGC & RANK UNCERTAINTY HELPER
# ------------------------------------------------------------------------------

softplus <- function(x) ifelse(x > 30, x, log1p(exp(x)))

logistic_antideriv <- function(t, A, logB, k) {
  A * t + (A / k) * softplus(logB - k * t)
}

compute_posterior_metrics <- function(fit_obj, w_start = 228, w_target = 375, fixed_window = NULL) {
  c_arr        <- coef(fit_obj, summary = FALSE)$Animal_ID
  animal_names <- dimnames(c_arr)[[2]]
  
  A_mat    <- c_arr[, , "A_Intercept"]
  logB_mat <- c_arr[, , "logB_Intercept"]
  B_mat    <- exp(logB_mat)
  k_mat    <- exp(c_arr[, , "logk_Intercept"]) / 100
  
  # Validity probabilities across all MCMC draws
  prob_A_gt_start  <- colMeans(A_mat > w_start)
  prob_A_gt_target <- colMeans(A_mat > w_target)
  
  ratio_start  <- ((A_mat / w_start)  - 1) / B_mat
  ratio_target <- ((A_mat / w_target) - 1) / B_mat
  
  t_start_mat  <- ifelse(A_mat > w_start  & ratio_start  > 0, -log(ratio_start)  / k_mat, NA_real_)
  t_target_mat <- ifelse(A_mat > w_target & ratio_target > 0, -log(ratio_target) / k_mat, NA_real_)
  dur_mat      <- t_target_mat - t_start_mat
  
  prob_tstart_neg <- colMeans(t_start_mat < 0, na.rm = TRUE)
  own_min_dur     <- min(colMeans(dur_mat, na.rm = TRUE), na.rm = TRUE)
  win_days        <- ifelse(is.null(fixed_window), own_min_dur, fixed_window)
  
  staugc_mat  <- logistic_antideriv(t_start_mat + win_days, A_mat, logB_mat, k_mat) -
    logistic_antideriv(t_start_mat,            A_mat, logB_mat, k_mat)
  bw_end_mat  <- A_mat / (1 + B_mat * exp(-k_mat * (t_start_mat + win_days)))
  mod_adg_mat <- (w_target - w_start) / dur_mat
  
  # Posterior rank uncertainty across all 8,000 draws (1 = highest stAUGC)
  rank_mat <- t(apply(staugc_mat, 1, function(x) rank(-x, ties.method = "average", na.last = "keep")))
  
  res <- data.frame(
    Animal_ID          = animal_names,
    A_mean             = colMeans(A_mat),
    A_Q2.5             = apply(A_mat, 2, quantile, 0.025, na.rm = TRUE),
    A_Q97.5            = apply(A_mat, 2, quantile, 0.975, na.rm = TRUE),
    B_mean             = colMeans(B_mat),
    k_mean             = colMeans(k_mat),
    Prob_A_gt_start    = prob_A_gt_start,
    Prob_A_gt_target   = prob_A_gt_target,
    Prob_tstart_neg    = prob_tstart_neg,
    t_228_mean         = colMeans(t_start_mat, na.rm = TRUE),
    PTI_mean           = colMeans(t_target_mat, na.rm = TRUE),
    PTI_Q2.5           = apply(t_target_mat, 2, quantile, 0.025, na.rm = TRUE),
    PTI_Q97.5          = apply(t_target_mat, 2, quantile, 0.975, na.rm = TRUE),
    Dur_228_375_mean   = colMeans(dur_mat, na.rm = TRUE),
    Dur_228_375_Q2.5   = apply(dur_mat, 2, quantile, 0.025, na.rm = TRUE),
    Dur_228_375_Q97.5  = apply(dur_mat, 2, quantile, 0.975, na.rm = TRUE),
    Model_ADG_mean     = colMeans(mod_adg_mat, na.rm = TRUE),
    BW_EndWin_mean     = colMeans(bw_end_mat, na.rm = TRUE),
    stAUGC_mean        = colMeans(staugc_mat, na.rm = TRUE),
    stAUGC_SD          = apply(staugc_mat, 2, sd, na.rm = TRUE),
    stAUGC_Q2.5        = apply(staugc_mat, 2, quantile, 0.025, na.rm = TRUE),
    stAUGC_Q97.5       = apply(staugc_mat, 2, quantile, 0.975, na.rm = TRUE),
    Post_Rank_Mean     = colMeans(rank_mat, na.rm = TRUE),
    Post_Rank_Q2.5     = apply(rank_mat, 2, quantile, 0.025, na.rm = TRUE),
    Post_Rank_Q97.5    = apply(rank_mat, 2, quantile, 0.975, na.rm = TRUE),
    Prob_Rank_1        = colMeans(rank_mat == 1, na.rm = TRUE),
    Prob_Top_5         = colMeans(rank_mat <= 5, na.rm = TRUE),
    stringsAsFactors   = FALSE
  )
  
  list(table = res, window_days = win_days, own_min_dur = own_min_dur)
}

# Primary IID model defines the common biological window
res_iid <- compute_posterior_metrics(fit_iid, w_start = 228, w_target = 375, fixed_window = NULL)
w_base  <- res_iid$window_days

# Compare AR(1) against IID on the EXACT SAME fixed biological window
res_ar1_common <- compute_posterior_metrics(fit_ar1, w_start = 228, w_target = 375, fixed_window = w_base)

ar1_spearman <- cor(res_iid$table$stAUGC_mean, res_ar1_common$table$stAUGC_mean,
                    method = "spearman", use = "pairwise.complete.obs")
ar1_kendall  <- cor(res_iid$table$stAUGC_mean, res_ar1_common$table$stAUGC_mean,
                    method = "kendall",  use = "pairwise.complete.obs")

cat("\nCommon biological window (days):", round(w_base, 2), "\n")
cat("AR(1) own fastest duration (days):", round(res_ar1_common$own_min_dur, 2), "\n")
cat("Common-window stAUGC correlation (IID vs AR1) -> Spearman:", round(ar1_spearman, 4),
    "| Kendall:", round(ar1_kendall, 4), "\n")

# Save AR(1) sensitivity summary
ar1_summary <- data.frame(
  Model                      = c("Logistic_IID", "Logistic_AR1"),
  Pareto_k_gt07              = c(sum(loo_iid$diagnostics$pareto_k > 0.7),
                                 sum(loo_ar1$diagnostics$pareto_k > 0.7)),
  AR1_phi_mean               = c(NA, round(mean(ar_draws), 4)),
  AR1_phi_Q2.5               = c(NA, round(quantile(ar_draws, 0.025), 4)),
  AR1_phi_Q97.5              = c(NA, round(quantile(ar_draws, 0.975), 4)),
  Own_Min_Window_Days        = c(round(res_iid$own_min_dur, 2), round(res_ar1_common$own_min_dur, 2)),
  Common_Window_Days         = round(w_base, 2),
  stAUGC_Spearman_CommonWin  = round(ar1_spearman, 4),
  stAUGC_Kendall_CommonWin   = round(ar1_kendall, 4),
  AR1_Max_Rhat               = c(NA, round(max(ds_ar1$rhat, na.rm = TRUE), 4)),
  AR1_Divergences            = c(NA, n_div_ar1),
  stringsAsFactors           = FALSE
)
write.csv(ar1_summary, "03_AR1_Sensitivity_Summary_FINAL.csv", row.names = FALSE)

# ------------------------------------------------------------------------------
# 5. MERGE PRIMARY INDIVIDUAL POSTERIOR METRICS WITH OBSERVED DATA
# ------------------------------------------------------------------------------

full_ind <- res_iid$table %>%
  left_join(animal_obs, by = "Animal_ID") %>%
  arrange(desc(stAUGC_mean)) %>%
  mutate(
    Rank_stAUGC      = rank(-stAUGC_mean),
    Rank_Dur_228_375 = rank(Dur_228_375_mean),
    Rank_Obs_ADG     = rank(-Obs_ADG),
    Rank_Slope_ADG   = rank(-Slope_ADG),
    Rank_BW_EndWin   = rank(-BW_EndWin_mean),
    Rank_PTI         = rank(PTI_mean)
  )

write.csv(full_ind, "03_Individual_Posterior_stAUGC_and_Metrics_FINAL.csv", row.names = FALSE)

# ------------------------------------------------------------------------------
# 6. RANK CORRELATIONS WITH BOOTSTRAP 95% CIs (n = 2000)
# Note: Model_ADG_mean = 147 / Dur_228_375_mean is an exact monotonic transform
# ------------------------------------------------------------------------------

metric_cols <- c("stAUGC_mean", "Dur_228_375_mean", "Model_ADG_mean",
                 "BW_EndWin_mean", "Obs_ADG", "Slope_ADG", "PTI_mean", "BW_first")

cor_spearman <- round(cor(full_ind[, metric_cols], method = "spearman", use = "pairwise.complete.obs"), 4)
cor_kendall  <- round(cor(full_ind[, metric_cols], method = "kendall",  use = "pairwise.complete.obs"), 4)

write.csv(cor_spearman, "03_Metric_Spearman_Correlations_FINAL.csv", row.names = TRUE)
write.csv(cor_kendall,  "03_Metric_Kendall_Correlations_FINAL.csv",  row.names = TRUE)

# Bootstrap 95% CIs for correlations against stAUGC_mean
boot_cor_ci <- function(x, y, method = "spearman", B = 2000) {
  n <- length(x)
  vals <- replicate(B, {
    idx <- sample.int(n, n, replace = TRUE)
    suppressWarnings(cor(x[idx], y[idx], method = method, use = "pairwise.complete.obs"))
  })
  c(
    Est   = cor(x, y, method = method, use = "pairwise.complete.obs"),
    Q2.5  = as.numeric(quantile(vals, 0.025, na.rm = TRUE)),
    Q97.5 = as.numeric(quantile(vals, 0.975, na.rm = TRUE))
  )
}

other_metrics <- setdiff(metric_cols, "stAUGC_mean")
cor_ci_table <- bind_rows(lapply(other_metrics, function(m) {
  sp <- boot_cor_ci(full_ind$stAUGC_mean, full_ind[[m]], method = "spearman")
  kd <- boot_cor_ci(full_ind$stAUGC_mean, full_ind[[m]], method = "kendall")
  data.frame(
    Metric         = m,
    Spearman_Est   = round(sp["Est"], 4),
    Spearman_Q2.5  = round(sp["Q2.5"], 4),
    Spearman_Q97.5 = round(sp["Q97.5"], 4),
    Kendall_Est    = round(kd["Est"], 4),
    Kendall_Q2.5   = round(kd["Q2.5"], 4),
    Kendall_Q97.5  = round(kd["Q97.5"], 4),
    stringsAsFactors = FALSE
  )
}))

write.csv(cor_ci_table, "03_stAUGC_Correlations_BootstrapCI_FINAL.csv", row.names = FALSE)
cat("\n=== stAUGC RANK CORRELATIONS WITH BOOTSTRAP 95% CI ===\n")
print(cor_ci_table)

# ------------------------------------------------------------------------------
# 7. SENSITIVITY TO STARTING WEIGHT & INTEGRATION WINDOW (INCLUDING 140.7 DAYS)
# ------------------------------------------------------------------------------

med_dur <- median(res_iid$table$Dur_228_375_mean, na.rm = TRUE)

sens_grid <- list(
  Base_228kg_MinWin  = compute_posterior_metrics(fit_iid, 228, 375, w_base)$table$stAUGC_mean,
  Start_200kg_MinWin = compute_posterior_metrics(fit_iid, 200, 375, w_base)$table$stAUGC_mean,
  Start_250kg_MinWin = compute_posterior_metrics(fit_iid, 250, 375, w_base)$table$stAUGC_mean,
  Start_228kg_100d   = compute_posterior_metrics(fit_iid, 228, 375, 100)$table$stAUGC_mean,
  Start_228kg_140.7d = compute_posterior_metrics(fit_iid, 228, 375, 140.7)$table$stAUGC_mean,
  Start_228kg_MedWin = compute_posterior_metrics(fit_iid, 228, 375, med_dur)$table$stAUGC_mean,
  Start_228kg_180d   = compute_posterior_metrics(fit_iid, 228, 375, 180)$table$stAUGC_mean
)

thresh_cor <- data.frame(
  Setting          = names(sens_grid),
  Spearman_vs_Base = sapply(sens_grid, function(x)
    round(cor(sens_grid$Base_228kg_MinWin, x, method = "spearman", use = "pairwise.complete.obs"), 4)),
  Kendall_vs_Base  = sapply(sens_grid, function(x)
    round(cor(sens_grid$Base_228kg_MinWin, x, method = "kendall",  use = "pairwise.complete.obs"), 4)),
  stringsAsFactors = FALSE
)

write.csv(thresh_cor, "03_stAUGC_Threshold_Window_Sensitivity_FINAL.csv", row.names = FALSE)
cat("\n=== stAUGC THRESHOLD & WINDOW SENSITIVITY ===\n")
print(thresh_cor)
cat("\n=== SCRIPT 3 COMPLETED ===\n")
