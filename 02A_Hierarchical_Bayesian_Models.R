# ==============================================================================
# SCRIPT 2A
# ==============================================================================

library(brms)
library(dplyr)
library(tidyr)
library(readxl)
library(posterior)
library(loo)

set.seed(12345)

# 1. Data & Anonymised IDs
df_raw <- read_excel("heifers.xlsx")
colnames(df_raw) <- c("Original_ID", "Day", "BW")
df_raw <- df_raw %>%
  mutate(Original_ID = as.character(Original_ID), Day = as.numeric(Day), BW = as.numeric(BW)) %>%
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

# 2. Formulas & Priors
formulas_list <- list(
  Brody = bf(BW ~ A * (1 - inv_logit(logitB) * exp(-exp(logk) * Day_s)),
             A + logitB + logk ~ 1 + (1 | Animal_ID), nl = TRUE),
  Gompertz = bf(BW ~ A * exp(-exp(logB) * exp(-exp(logk) * Day_s)),
                A + logB + logk ~ 1 + (1 | Animal_ID), nl = TRUE),
  Logistic = bf(BW ~ A / (1 + exp(logB) * exp(-exp(logk) * Day_s)),
                A + logB + logk ~ 1 + (1 | Animal_ID), nl = TRUE),
  VonBertalanffy = bf(BW ~ A * (1 - inv_logit(logitB) * exp(-exp(logk) * Day_s))^3,
                      A + logitB + logk ~ 1 + (1 | Animal_ID), nl = TRUE),
  Richards = bf(BW ~ A * (1 - inv_logit(logitB) * exp(-exp(logk) * Day_s))^exp(logM),
                A + logitB + logk ~ 1 + (1 | Animal_ID), logM ~ 1, nl = TRUE),
  NegExponential = bf(BW ~ C + (A - C) * (1 - exp(-exp(logk) * Day_s)),
                      A + C + logk ~ 1 + (1 | Animal_ID), nl = TRUE),
  Weibull = bf(BW ~ A - exp(logB) * exp(-exp(logk) * (Day_s ^ exp(logM))),
               A + logB + logk ~ 1 + (1 | Animal_ID), logM ~ 1, nl = TRUE)
)

prior_base <- c(
  prior(normal(621.8, 95.2), nlpar = "A", lb = 450, ub = 850),
  prior(student_t(3, 0, 50), class = "sd", nlpar = "A"),
  prior(student_t(3, 0, 20), class = "sigma")
)

priors_list <- list(
  Brody = c(prior_base, prior(normal(1.0, 1.0), nlpar = "logitB"), prior(normal(0.0, 1.0), nlpar = "logk"),
            prior(student_t(3, 0, 0.5), class = "sd", nlpar = "logitB"), prior(student_t(3, 0, 0.5), class = "sd", nlpar = "logk")),
  Gompertz = c(prior_base, prior(normal(1.0, 0.5), nlpar = "logB"), prior(normal(0.5, 1.0), nlpar = "logk"),
               prior(student_t(3, 0, 0.3), class = "sd", nlpar = "logB"), prior(student_t(3, 0, 0.5), class = "sd", nlpar = "logk")),
  Logistic = c(prior_base, prior(normal(1.8, 0.5), nlpar = "logB"), prior(normal(0.7, 1.0), nlpar = "logk"),
               prior(student_t(3, 0, 0.3), class = "sd", nlpar = "logB"), prior(student_t(3, 0, 0.5), class = "sd", nlpar = "logk")),
  VonBertalanffy = c(prior_base, prior(normal(0.0, 1.0), nlpar = "logitB"), prior(normal(0.5, 1.0), nlpar = "logk"),
                     prior(student_t(3, 0, 0.5), class = "sd", nlpar = "logitB"), prior(student_t(3, 0, 0.5), class = "sd", nlpar = "logk")),
  Richards = c(prior_base, prior(normal(0.0, 1.0), nlpar = "logitB"), prior(normal(0.5, 1.0), nlpar = "logk"),
               prior(normal(0.0, 0.5), nlpar = "logM"),
               prior(student_t(3, 0, 0.5), class = "sd", nlpar = "logitB"), prior(student_t(3, 0, 0.5), class = "sd", nlpar = "logk")),
  NegExponential = c(prior_base, prior(normal(150, 50), nlpar = "C", lb = 0), prior(normal(0.0, 1.0), nlpar = "logk"),
                     prior(student_t(3, 0, 30), class = "sd", nlpar = "C"), prior(student_t(3, 0, 0.5), class = "sd", nlpar = "logk")),
  Weibull = c(prior_base, prior(normal(6.0, 0.5), nlpar = "logB"), prior(normal(0.0, 1.0), nlpar = "logk"),
              prior(normal(0.0, 0.5), nlpar = "logM"),
              prior(student_t(3, 0, 0.3), class = "sd", nlpar = "logB"), prior(student_t(3, 0, 0.5), class = "sd", nlpar = "logk"))
)


dir.create("fitted_models_v2", showWarnings = FALSE)
ctrl <- list(adapt_delta = 0.99, max_treedepth = 12)

loo_list   <- list()
diag_table <- data.frame()

for (m_name in names(formulas_list)) {
  rds_path <- paste0("fitted_models_v2/fit_", m_name, ".rds")
  cat("\n========================================\n")
  cat("[", format(Sys.time(), "%H:%M:%S"), "] Model:", m_name, "\n")
  cat("========================================\n")
  
  if (file.exists(rds_path)) {
    cat("-> Found saved fit, loading:", rds_path, "\n")
    fit <- readRDS(rds_path)
  } else {
    cat("-> Fitting with Stan...\n")
    fit <- tryCatch({
      brm(
        formula   = formulas_list[[m_name]],
        data      = df,
        prior     = priors_list[[m_name]],
        family    = gaussian(),
        init      = 0,
        save_pars = save_pars(all = TRUE),
        chains    = 4,
        iter      = 4000,
        warmup    = 2000,
        cores     = 4,
        control   = ctrl,
        seed      = 12345,
        silent    = 1,
        refresh   = 1000
      )
    }, error = function(e) {
      cat("ERROR in", m_name, ":", conditionMessage(e), "\n")
      return(NULL)
    })
    if (is.null(fit)) next
    saveRDS(fit, rds_path)
    cat("[", format(Sys.time(), "%H:%M:%S"), "] Saved:", rds_path, "\n")
  }
  
  # Diagnostics
  draws_df  <- as_draws_df(fit)
  draws_sum <- summarise_draws(draws_df, "rhat", "ess_bulk", "ess_tail")
  np        <- nuts_params(fit)
  n_div     <- sum(np$Value[np$Parameter == "divergent__"])
  n_td      <- sum(np$Value[np$Parameter == "treedepth__"] >= 12)
  
  # In-sample Fit Metrics
  pred_mean <- colMeans(posterior_epred(fit))
  rmse      <- sqrt(mean((df$BW - pred_mean)^2))
  r2        <- bayes_R2(fit)[1, "Estimate"]
  
  # Fast & Stall-Proof PSIS-LOO (only moment_match if <= 5 bad Pareto k)
  cat("[", format(Sys.time(), "%H:%M:%S"), "] Computing PSIS-LOO...\n")
  loo_obj <- loo(fit)
  n_bad_k <- sum(loo_obj$diagnostics$pareto_k > 0.7)
  if (n_bad_k > 0 && n_bad_k <= 5) {
    cat("-> Refining", n_bad_k, "Pareto k > 0.7 obs via moment_match...\n")
    loo_obj <- tryCatch(loo(fit, moment_match = TRUE), error = function(e) loo_obj)
    n_bad_k <- sum(loo_obj$diagnostics$pareto_k > 0.7)
  } else if (n_bad_k > 5) {
    cat("-> Note:", n_bad_k, "obs with Pareto k > 0.7; retaining standard PSIS-LOO to avoid stall.\n")
  }
  loo_list[[m_name]] <- loo_obj
  
  # Estimates & Heterogeneity
  fe            <- fixef(fit)
  k_daily_draws <- exp(draws_df$b_logk_Intercept) / 100
  re_sd_A       <- mean(draws_df$sd_Animal_ID__A_Intercept)
  re_sd_logk    <- mean(draws_df$sd_Animal_ID__logk_Intercept)
  sigma_est     <- mean(draws_df$sigma)
  ind_A_means   <- colMeans(coef(fit, summary = FALSE)$Animal_ID[, , "A_Intercept"])
  
  diag_table <- bind_rows(diag_table, data.frame(
    Model             = m_name,
    Pop_A_Est         = round(fe["A_Intercept", "Estimate"], 2),
    Pop_A_PostSD      = round(fe["A_Intercept", "Est.Error"], 2),
    Pop_A_Q2.5        = round(fe["A_Intercept", "Q2.5"], 2),
    Pop_A_Q97.5       = round(fe["A_Intercept", "Q97.5"], 2),
    RE_SD_A           = round(re_sd_A, 2),
    Ind_A_Min         = round(min(ind_A_means), 2),
    Ind_A_Max         = round(max(ind_A_means), 2),
    Pop_k_daily       = round(mean(k_daily_draws), 5),
    RE_SD_logk        = round(re_sd_logk, 4),
    Residual_Sigma    = round(sigma_est, 2),
    InSample_RMSE     = round(rmse, 3),
    Bayes_R2          = round(r2, 4),
    LOOIC             = round(loo_obj$estimates["looic", "Estimate"], 2),
    LOOIC_SE          = round(loo_obj$estimates["looic", "SE"], 2),
    Pareto_k_gt07     = n_bad_k,
    Max_Rhat          = round(max(draws_sum$rhat, na.rm = TRUE), 4),
    Min_Bulk_ESS      = round(min(draws_sum$ess_bulk, na.rm = TRUE), 0),
    Min_Tail_ESS      = round(min(draws_sum$ess_tail, na.rm = TRUE), 0),
    Divergences       = n_div,
    Max_Treedepth_Hit = n_td,
    stringsAsFactors  = FALSE
  ))
}

# 4. Formal LOO Comparison (All 7 & Distinct 6)
comp_all <- loo_compare(loo_list)
comp_df <- as.data.frame(comp_all) %>%
  mutate(
    Model = rownames(comp_all),
    No_Clear_Diff_2SE = ifelse(elpd_diff == 0 & se_diff == 0, NA, abs(elpd_diff) < (2 * se_diff))
  ) %>%
  select(Model, elpd_diff, se_diff, No_Clear_Diff_2SE, elpd_loo, se_elpd_loo)

final_summary <- diag_table %>% left_join(comp_df, by = "Model") %>% arrange(desc(elpd_diff))
write.csv(final_summary, "02A_Hierarchical_All7_Summary_FINAL.csv", row.names = FALSE)

loo_distinct <- loo_list[setdiff(names(loo_list), "NegExponential")]
comp_dist    <- loo_compare(loo_distinct)
comp_dist_df <- as.data.frame(comp_dist) %>%
  mutate(
    Model = rownames(comp_dist),
    No_Clear_Diff_2SE = ifelse(elpd_diff == 0 & se_diff == 0, NA, abs(elpd_diff) < (2 * se_diff))
  ) %>%
  select(Model, elpd_diff, se_diff, No_Clear_Diff_2SE, elpd_loo, se_elpd_loo)

distinct_summary <- diag_table %>%
  filter(Model != "NegExponential") %>%
  left_join(comp_dist_df, by = "Model") %>%
  arrange(desc(elpd_diff))
write.csv(distinct_summary, "02A_Hierarchical_Distinct6_Summary_FINAL.csv", row.names = FALSE)

cat("\n=== SCRIPT 2A COMPLETED ===\n")
print(distinct_summary)
