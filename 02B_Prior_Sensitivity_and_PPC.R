# ==============================================================================
# SCRIPT 2B
# Prior Sensitivity, Prior/Posterior Predictive Checks,
# Common-Window Posterior stAUGC & Within-Animal Residual Autocorrelation
# ==============================================================================

library(brms)
library(dplyr)
library(tidyr)
library(ggplot2)
library(readxl)
library(posterior)

set.seed(12345)

# ------------------------------------------------------------------------------
# 1. LOAD DATA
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
# 2. HIERARCHICAL LOGISTIC FORMULA & FOUR PRIOR SCENARIOS
# ------------------------------------------------------------------------------

f_log <- bf(
  BW ~ A / (1 + exp(logB) * exp(-exp(logk) * Day_s)),
  A + logB + logk ~ 1 + (1 | Animal_ID),
  nl = TRUE
)

base_other_priors <- c(
  prior(normal(1.8, 0.5), nlpar = "logB"),
  prior(normal(0.7, 1.0), nlpar = "logk"),
  prior(student_t(3, 0, 50), class = "sd", nlpar = "A"),
  prior(student_t(3, 0, 0.3), class = "sd", nlpar = "logB"),
  prior(student_t(3, 0, 0.5), class = "sd", nlpar = "logk"),
  prior(student_t(3, 0, 20), class = "sigma")
)

scenarios <- list(
  Tight_SD50         = c(prior(normal(621.8, 50),   nlpar = "A", lb = 450, ub = 850), base_other_priors),
  Baseline_SD95      = c(prior(normal(621.8, 95.2), nlpar = "A", lb = 450, ub = 850), base_other_priors),
  Wide_SD200         = c(prior(normal(621.8, 200),  nlpar = "A", lb = 450, ub = 850), base_other_priors),
  Weakly_Informative = c(prior(normal(621.8, 300),  nlpar = "A", lb = 350),           base_other_priors)
)

# ------------------------------------------------------------------------------
# 3. OVERFLOW-SAFE EXACT POSTERIOR stAUGC HELPER (FULL MCMC DRAWS)
# ------------------------------------------------------------------------------

softplus <- function(x) ifelse(x > 30, x, log1p(exp(x)))

logistic_antideriv <- function(t, A, logB, k) {
  A * t + (A / k) * softplus(logB - k * t)
}

calc_posterior_staugc <- function(fit_obj, w_start = 228, w_target = 375, fixed_window = NULL) {
  c_arr        <- coef(fit_obj, summary = FALSE)$Animal_ID
  animal_names <- dimnames(c_arr)[[2]]
  
  A_mat    <- c_arr[, , "A_Intercept"]
  logB_mat <- c_arr[, , "logB_Intercept"]
  B_mat    <- exp(logB_mat)
  k_mat    <- exp(c_arr[, , "logk_Intercept"]) / 100
  
  prob_A_gt_375 <- colMeans(A_mat > w_target)
  
  ratio_start  <- ((A_mat / w_start)  - 1) / B_mat
  ratio_target <- ((A_mat / w_target) - 1) / B_mat
  
  t_start_mat  <- ifelse(A_mat > w_start  & ratio_start  > 0, -log(ratio_start)  / k_mat, NA_real_)
  t_target_mat <- ifelse(A_mat > w_target & ratio_target > 0, -log(ratio_target) / k_mat, NA_real_)
  dur_mat      <- t_target_mat - t_start_mat
  
  prob_t228_neg <- colMeans(t_start_mat < 0, na.rm = TRUE)
  own_min_dur   <- min(colMeans(dur_mat, na.rm = TRUE), na.rm = TRUE)
  win_used      <- ifelse(is.null(fixed_window), own_min_dur, fixed_window)
  
  staugc_mat <- logistic_antideriv(t_start_mat + win_used, A_mat, logB_mat, k_mat) -
    logistic_antideriv(t_start_mat,            A_mat, logB_mat, k_mat)
  
  ind_df <- data.frame(
    Animal_ID     = animal_names,
    stAUGC_mean   = colMeans(staugc_mat, na.rm = TRUE),
    stAUGC_SD     = apply(staugc_mat, 2, sd, na.rm = TRUE),
    stAUGC_Q2.5   = apply(staugc_mat, 2, quantile, 0.025, na.rm = TRUE),
    stAUGC_Q97.5  = apply(staugc_mat, 2, quantile, 0.975, na.rm = TRUE),
    Dur_mean      = colMeans(dur_mat, na.rm = TRUE),
    Prob_A_gt_375 = prob_A_gt_375,
    Prob_t228_neg = prob_t228_neg,
    stringsAsFactors = FALSE
  )
  
  list(ind_df = ind_df, own_min_dur = own_min_dur, win_used = win_used)
}

# ------------------------------------------------------------------------------
# 4. FIT OR RESUME ALL 4 PRIOR SCENARIOS
# ------------------------------------------------------------------------------

dir.create("fitted_models_v2", showWarnings = FALSE)
ctrl <- list(adapt_delta = 0.99, max_treedepth = 12)

fits_sens <- list()
for (s_name in names(scenarios)) {
  rds_path <- paste0("fitted_models_v2/fit_Logistic_", s_name, ".rds")
  cat("\n========================================\n")
  cat("[", format(Sys.time(), "%H:%M:%S"), "] Scenario:", s_name, "\n")
  cat("========================================\n")
  
  if (file.exists(rds_path)) {
    cat("-> Found saved fit, loading:", rds_path, "\n")
    fit_s <- readRDS(rds_path)
  } else {
    cat("-> Fitting with Stan (sample_prior = 'yes')...\n")
    fit_s <- brm(
      formula      = f_log,
      data         = df,
      prior        = scenarios[[s_name]],
      family       = gaussian(),
      init         = 0,
      sample_prior = "yes",
      chains       = 4,
      iter         = 4000,
      warmup       = 2000,
      cores        = 4,
      control      = ctrl,
      seed         = 12345,
      silent       = 1,
      refresh      = 1000
    )
    saveRDS(fit_s, rds_path)
    cat("[", format(Sys.time(), "%H:%M:%S"), "] Saved:", rds_path, "\n")
  }
  fits_sens[[s_name]] <- fit_s
}

# Common fixed biological window from Baseline_SD95
base_check    <- calc_posterior_staugc(fits_sens[["Baseline_SD95"]], fixed_window = NULL)
common_window <- base_check$own_min_dur
cat("\nCommon fixed biological window (from Baseline_SD95):", round(common_window, 2), "days\n")

# ------------------------------------------------------------------------------
# 5. SUMMARISE SENSITIVITY METRICS ON COMMON WINDOW
# ------------------------------------------------------------------------------

sens_summary       <- data.frame()
draws_all          <- data.frame()
staugc_by_scenario <- list()

for (s_name in names(scenarios)) {
  fit_s     <- fits_sens[[s_name]]
  draws_df  <- as_draws_df(fit_s)
  draws_sum <- summarise_draws(draws_df, "rhat", "ess_bulk", "ess_tail")
  np        <- nuts_params(fit_s)
  n_div     <- sum(np$Value[np$Parameter == "divergent__"])
  n_td      <- sum(np$Value[np$Parameter == "treedepth__"] >= 12)
  
  fe        <- fixef(fit_s)
  post_A    <- draws_df$b_A_Intercept
  prior_col <- grep("^prior_b_A", names(draws_df), value = TRUE)[1]
  if (is.na(prior_col)) stop(paste("Prior draw column for A not found in", s_name))
  prior_A   <- draws_df[[prior_col]]
  
  contraction <- 1 - (var(post_A) / var(prior_A))
  sd_ratio    <- sd(post_A) / sd(prior_A)
  std_shift   <- (mean(post_A) - mean(prior_A)) / sd(prior_A)
  
  pred_mean <- colMeans(posterior_epred(fit_s))
  rmse      <- sqrt(mean((df$BW - pred_mean)^2))
  
  st_res <- calc_posterior_staugc(fit_s, fixed_window = common_window)
  staugc_by_scenario[[s_name]] <- st_res$ind_df %>% select(Animal_ID, stAUGC_mean)
  
  sens_summary <- bind_rows(sens_summary, data.frame(
    Scenario              = s_name,
    Eff_Prior_Mean        = round(mean(prior_A), 2),
    Eff_Prior_SD          = round(sd(prior_A), 2),
    Post_A_Mean           = round(fe["A_Intercept", "Estimate"], 2),
    Post_A_SD             = round(fe["A_Intercept", "Est.Error"], 2),
    Post_A_Q2.5           = round(fe["A_Intercept", "Q2.5"], 2),
    Post_A_Q97.5          = round(fe["A_Intercept", "Q97.5"], 2),
    RE_SD_A               = round(mean(draws_df$sd_Animal_ID__A_Intercept), 2),
    Post_Contraction      = round(contraction, 3),
    SD_Ratio              = round(sd_ratio, 3),
    Std_Shift             = round(std_shift, 3),
    InSample_RMSE         = round(rmse, 3),
    Own_Min_Window_Days   = round(st_res$own_min_dur, 2),
    Common_Window_Days    = round(common_window, 2),
    Min_Prob_A_gt_375     = round(min(st_res$ind_df$Prob_A_gt_375), 4),
    Max_Prob_t228_neg     = round(max(st_res$ind_df$Prob_t228_neg), 4),
    Max_Rhat              = round(max(draws_sum$rhat, na.rm = TRUE), 4),
    Min_Bulk_ESS          = round(min(draws_sum$ess_bulk, na.rm = TRUE), 0),
    Divergences           = n_div,
    Max_Treedepth_Hit     = n_td,
    stringsAsFactors      = FALSE
  ))
  
  draws_all <- bind_rows(
    draws_all,
    data.frame(Scenario = s_name, Distribution = "Prior",     Value = prior_A),
    data.frame(Scenario = s_name, Distribution = "Posterior", Value = post_A)
  )
}

base_st <- staugc_by_scenario[["Baseline_SD95"]] %>% rename(stAUGC_base = stAUGC_mean)
sens_summary$stAUGC_Spearman_vs_Base <- sapply(sens_summary$Scenario, function(s) {
  tmp <- left_join(base_st, staugc_by_scenario[[s]], by = "Animal_ID")
  round(cor(tmp$stAUGC_base, tmp$stAUGC_mean, method = "spearman", use = "complete.obs"), 4)
})
sens_summary$stAUGC_Kendall_vs_Base <- sapply(sens_summary$Scenario, function(s) {
  tmp <- left_join(base_st, staugc_by_scenario[[s]], by = "Animal_ID")
  round(cor(tmp$stAUGC_base, tmp$stAUGC_mean, method = "kendall", use = "complete.obs"), 4)
})

write.csv(sens_summary, "02B_Prior_Sensitivity_Summary_FINAL.csv", row.names = FALSE)
print(sens_summary)

# ------------------------------------------------------------------------------
# 6. SUPPLEMENTARY FIGURES: PRIOR SENSITIVITY, PRIOR PC & POSTERIOR PC
# ------------------------------------------------------------------------------

draws_all$Scenario <- factor(
  draws_all$Scenario,
  levels = c("Tight_SD50", "Baseline_SD95", "Wide_SD200", "Weakly_Informative")
)

p_sens <- ggplot(draws_all, aes(x = Value, fill = Distribution, color = Distribution)) +
  geom_density(alpha = 0.35, linewidth = 0.9) +
  facet_wrap(~ Scenario, scales = "free") +
  scale_fill_manual(values = c("Prior" = "grey60", "Posterior" = "#1f78b4")) +
  scale_color_manual(values = c("Prior" = "grey30", "Posterior" = "#1f78b4")) +
  labs(
    title = "Prior vs. Posterior Distributions for Population Mature Body Weight (A)",
    x = "Asymptotic body weight, A (kg)",
    y = "Density"
  ) +
  theme_minimal(base_size = 13) +
  theme(legend.position = "bottom", plot.title = element_text(face = "bold", hjust = 0.5))

ggsave("Figure_S1_Prior_Sensitivity.png", p_sens, width = 9.5, height = 6.5, dpi = 300)

cat("\n[", format(Sys.time(), "%H:%M:%S"), "] Running Prior Predictive Check (Baseline)...\n")
fit_prior_only <- brm(
  formula      = f_log,
  data         = df,
  prior        = scenarios[["Baseline_SD95"]],
  family       = gaussian(),
  init         = 0,
  sample_prior = "only",
  chains       = 2,
  iter         = 2000,
  cores        = 2,
  seed         = 12345,
  silent       = 1,
  refresh      = 0
)

prior_yrep <- posterior_predict(fit_prior_only)
prior_q <- round(quantile(prior_yrep, probs = c(0.01, 0.05, 0.25, 0.50, 0.75, 0.95, 0.99)), 2)
write.csv(data.frame(Quantile = names(prior_q), BW_kg = as.numeric(prior_q)),
          "02B_Prior_Predictive_Quantiles_FINAL.csv", row.names = FALSE)
cat("\n=== PRIOR PREDICTIVE CHECK (UNCLIPPED QUANTILES, kg) ===\n")
print(prior_q)

p_prior_pc <- pp_check(fit_prior_only, ndraws = 50) +
  coord_cartesian(xlim = c(0, 1000)) +
  labs(title = "Prior Predictive Check (Baseline Hierarchical Logistic NLMM)",
       x = "Body weight (kg)") +
  theme_minimal(base_size = 13)

ggsave("Figure_S2_Prior_Predictive_Check.png", p_prior_pc, width = 8, height = 5, dpi = 300)

fit_base <- fits_sens[["Baseline_SD95"]]

p_post_pc <- pp_check(fit_base, ndraws = 100) +
  labs(title = "Posterior Predictive Check (Baseline Hierarchical Logistic NLMM)",
       x = "Body weight (kg)") +
  theme_minimal(base_size = 13)

ggsave("Figure_S3_Posterior_Predictive_Check.png", p_post_pc, width = 8, height = 5, dpi = 300)

# ------------------------------------------------------------------------------
# 7. WITHIN-ANIMAL RESIDUAL LAG-1 AUTOCORRELATION (POSTERIOR_EPRED, PER-ANIMAL)
# ------------------------------------------------------------------------------

epred_base <- colMeans(posterior_epred(fit_base))

df_resid <- df %>%
  mutate(Pred = epred_base, Resid = BW - Pred) %>%
  group_by(Animal_ID) %>%
  arrange(Day, .by_group = TRUE) %>%
  mutate(Resid_lag1 = lag(Resid), Delta_Days = Day - lag(Day)) %>%
  ungroup()

animal_ar1 <- df_resid %>%
  group_by(Animal_ID) %>%
  summarise(
    N_obs           = n(),
    N_pairs         = sum(!is.na(Resid_lag1)),
    Median_Interval = median(Delta_Days, na.rm = TRUE),
    Lag1_r          = cor(Resid, Resid_lag1, use = "complete.obs"),
    .groups         = "drop"
  )

write.csv(animal_ar1, "02B_Within_Animal_Residual_Lag1_FINAL.csv", row.names = FALSE)

pooled_r <- cor(df_resid$Resid, df_resid$Resid_lag1, use = "complete.obs")
cat("\n=== WITHIN-ANIMAL RESIDUAL LAG-1 AUTOCORRELATION (posterior_epred) ===\n")
cat("Pooled within-animal lag-1 r:", round(pooled_r, 4), "\n")
cat("Per-animal lag-1 r -> Median:", round(median(animal_ar1$Lag1_r, na.rm = TRUE), 4),
    "| IQR:", round(IQR(animal_ar1$Lag1_r, na.rm = TRUE), 4),
    "| Range:", round(min(animal_ar1$Lag1_r, na.rm = TRUE), 4), "to",
    round(max(animal_ar1$Lag1_r, na.rm = TRUE), 4), "\n")
cat("Animals with positive lag-1 r:", sum(animal_ar1$Lag1_r > 0, na.rm = TRUE),
    "/", nrow(animal_ar1), "\n")
cat("\n=== SCRIPT 2B COMPLETED ===\n")
