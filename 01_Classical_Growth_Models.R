# ==============================================================================
# SCRIPT 1 : CLASSICAL GROWTH MODELS
# Unconstrained vs. Biologically Constrained NLS
# Constrained A in [max(450, max observed BW + 0.001), 850] kg
# (For this cohort max observed BW = 408 kg, so A is in [450, 850] kg for all heifers)
#
# Note: Brody and NegExponential are algebraically equivalent under C = A*(1 - B).
# Both are retained for continuity with the 7 evaluated parameterisations, while
# distinct-family summaries and common-subset rankings evaluate the 6 unique families.
# ==============================================================================

library(minpack.lm)
library(dplyr)
library(tidyr)
library(readxl)

set.seed(12345)

# ------------------------------------------------------------------------------
# 1. DATA PREPARATION AND ID MAPPING
# ------------------------------------------------------------------------------

df_raw <- read_excel("heifers.xlsx")

if (ncol(df_raw) != 3) stop("Input file must contain exactly three columns: ID, Day and BW.")
names(df_raw) <- c("Original_ID", "Day", "BW")

df_raw <- df_raw %>%
  mutate(
    Original_ID = as.character(Original_ID),
    Day = as.numeric(Day),
    BW  = as.numeric(BW)
  ) %>%
  drop_na()

if (nrow(df_raw) == 0) stop("No complete observations remain after data cleaning.")
if (any(df_raw$Original_ID == "")) stop("Empty Original_ID values detected.")
if (any(!is.finite(df_raw$Day)) || any(!is.finite(df_raw$BW))) stop("Non-finite Day or BW values detected.")
if (any(df_raw$Day < 0)) stop("Day must be non-negative.")
if (any(df_raw$BW <= 0)) stop("Body weights must be positive.")

duplicate_records <- df_raw %>% count(Original_ID, Day) %>% filter(n > 1)
if (nrow(duplicate_records) > 0) stop("Duplicate Original_ID-Day records detected.")

map_file <- "00_Animal_ID_Mapping_INTERNAL_ONLY.csv"
if (file.exists(map_file)) {
  id_map <- read.csv(map_file, stringsAsFactors = FALSE, check.names = FALSE) %>%
    mutate(Original_ID = as.character(Original_ID), Animal_ID = as.character(Animal_ID))
  cat("Loaded existing anonymisation key:", map_file, "\n")
} else {
  id_map <- df_raw %>%
    distinct(Original_ID) %>%
    arrange(Original_ID) %>%
    mutate(Animal_ID = sprintf("Animal_%02d", row_number()))
  write.csv(id_map, map_file, row.names = FALSE)
  cat("Created new anonymisation key:", map_file, "\n")
}

if (!all(c("Original_ID", "Animal_ID") %in% names(id_map))) stop("Invalid ID mapping file.")
if (anyDuplicated(id_map$Original_ID) || anyDuplicated(id_map$Animal_ID)) stop("Duplicate IDs in mapping.")
if (length(setdiff(unique(df_raw$Original_ID), id_map$Original_ID)) > 0) {
  stop("Unmapped animals detected. Do not overwrite mapping automatically.")
}

df <- df_raw %>%
  left_join(id_map, by = "Original_ID") %>%
  select(Animal_ID, Day, BW) %>%
  arrange(Animal_ID, Day)

day_check <- df %>%
  group_by(Animal_ID) %>%
  summarise(Min_Day = min(Day), Max_Day = max(Day), N = n(), .groups = "drop")
write.csv(day_check, "01_Classical_Day_Check_FINAL.csv", row.names = FALSE)

animal_data <- split(df, df$Animal_ID)
animals <- names(animal_data)
cat("Animals:", length(animals), "| Records:", nrow(df), "\n")

# ------------------------------------------------------------------------------
# 2. GROWTH MODEL DEFINITIONS
# ------------------------------------------------------------------------------

models <- list(
  Brody          = BW ~ A * (1 - B * exp(-k * Day)),
  Gompertz       = BW ~ A * exp(-B * exp(-k * Day)),
  Logistic       = BW ~ A / (1 + B * exp(-k * Day)),
  VonBertalanffy = BW ~ A * (1 - B * exp(-k * Day))^3,
  Richards       = BW ~ A * (1 - B * exp(-k * Day))^M,
  NegExponential = BW ~ C + (A - C) * (1 - exp(-k * Day)),
  Weibull        = BW ~ A - B * exp(-k * Day^M)
)

model_names <- names(models)

# ------------------------------------------------------------------------------
# 3. CONSTRAINED PARAMETER BOUNDS
# ------------------------------------------------------------------------------

make_constrained_bounds <- function(model, A_lower, A_upper, C_upper) {
  eps <- 1e-6
  switch(
    model,
    Brody          = list(lower = c(A = A_lower, B = eps, k = eps),
                          upper = c(A = A_upper, B = 1 - eps, k = Inf)),
    Gompertz       = list(lower = c(A = A_lower, B = eps, k = eps),
                          upper = c(A = A_upper, B = Inf, k = Inf)),
    Logistic       = list(lower = c(A = A_lower, B = eps, k = eps),
                          upper = c(A = A_upper, B = Inf, k = Inf)),
    VonBertalanffy = list(lower = c(A = A_lower, B = eps, k = eps),
                          upper = c(A = A_upper, B = 1 - eps, k = Inf)),
    Richards       = list(lower = c(A = A_lower, B = eps, k = eps, M = 0.05),
                          upper = c(A = A_upper, B = 1 - eps, k = Inf, M = 10)),
    NegExponential = list(lower = c(A = A_lower, C = eps, k = eps),
                          upper = c(A = A_upper, C = C_upper, k = Inf)),
    Weibull        = list(lower = c(A = A_lower, B = eps, k = eps, M = 0.05),
                          upper = c(A = A_upper, B = Inf, k = Inf, M = 10))
  )
}

# ------------------------------------------------------------------------------
# 4. DYNAMIC MULTI-START GRID
# ------------------------------------------------------------------------------

make_start_values <- function(model, d, method, A_lower, A_upper, C_upper) {
  BW0   <- d$BW[which.min(d$Day)]
  maxBW <- max(d$BW)
  
  if (method == "Constrained") {
    available_range <- A_upper - A_lower
    if (!is.finite(available_range) || available_range <= 0) return(list())
    A_grid <- seq(A_lower + 0.05 * available_range, A_upper - 0.05 * available_range, length.out = 4)
  } else {
    offsets <- pmax(c(5, 20, 50, 100), maxBW * c(0.02, 0.05, 0.10, 0.25))
    A_grid  <- unique(maxBW + offsets)
  }
  
  A_grid <- A_grid[is.finite(A_grid) & A_grid > maxBW]
  if (length(A_grid) == 0) return(list())
  
  k_grid <- c(0.003, 0.010, 0.025)
  M_grid <- c(0.6, 1.2, 2.5)
  
  grid <- expand.grid(A = A_grid, k = k_grid)
  if (model %in% c("Richards", "Weibull")) {
    grid <- merge(grid, data.frame(M = M_grid), by = NULL)
  }
  
  lapply(seq_len(nrow(grid)), function(i) {
    A0 <- grid$A[i]
    k0 <- grid$k[i]
    switch(
      model,
      Brody          = c(A = A0, B = 1 - BW0 / A0, k = k0),
      Gompertz       = c(A = A0, B = log(A0 / BW0), k = k0),
      Logistic       = c(A = A0, B = A0 / BW0 - 1, k = k0),
      VonBertalanffy = c(A = A0, B = 1 - (BW0 / A0)^(1 / 3), k = k0),
      Richards       = c(A = A0, B = 1 - (BW0 / A0)^(1 / grid$M[i]), k = k0, M = grid$M[i]),
      NegExponential = c(
        A = A0,
        C = if (method == "Constrained") min(max(BW0, 1e-5), C_upper - 1e-5) else min(BW0, 0.90 * A0),
        k = k0
      ),
      Weibull        = c(A = A0, B = A0 - BW0, k = k0, M = grid$M[i])
    )
  })
}

# ------------------------------------------------------------------------------
# 5. PARAMETER VALIDITY, BOUNDARY CHECKS & SAFE SUMMARIES
# ------------------------------------------------------------------------------

is_valid_params <- function(model, coefs, maxBW) {
  if (any(!is.finite(coefs))) return(FALSE)
  if (!("A" %in% names(coefs)) || !("k" %in% names(coefs))) return(FALSE)
  if (coefs["A"] <= maxBW || coefs["k"] <= 0) return(FALSE)
  
  if (model %in% c("Brody", "VonBertalanffy", "Richards")) {
    if (coefs["B"] <= 0 || coefs["B"] >= 1) return(FALSE)
  }
  if (model %in% c("Gompertz", "Logistic")) {
    if (coefs["B"] <= 0) return(FALSE)
  }
  if (model == "NegExponential") {
    if (coefs["C"] <= 0 || coefs["C"] >= coefs["A"]) return(FALSE)
  }
  if (model == "Weibull") {
    if (coefs["B"] <= 0 || coefs["B"] >= coefs["A"] || coefs["M"] <= 0) return(FALSE)
  }
  if ("M" %in% names(coefs) && coefs["M"] <= 0) return(FALSE)
  TRUE
}

check_boundary <- function(coefs, bounds) {
  near_bounds <- character()
  for (p in intersect(names(coefs), names(bounds$lower))) {
    tol <- 1e-4 * max(1, abs(coefs[p]))
    if (is.finite(bounds$lower[p]) && abs(coefs[p] - bounds$lower[p]) <= tol) {
      near_bounds <- c(near_bounds, paste0(p, "_lower"))
    }
    if (is.finite(bounds$upper[p]) && abs(coefs[p] - bounds$upper[p]) <= tol) {
      near_bounds <- c(near_bounds, paste0(p, "_upper"))
    }
  }
  near_bounds
}

safe_median <- function(x) { x <- x[is.finite(x)]; if (length(x) == 0) NA_real_ else median(x) }
safe_iqr    <- function(x) { x <- x[is.finite(x)]; if (length(x) == 0) NA_real_ else IQR(x) }
safe_min    <- function(x) { x <- x[is.finite(x)]; if (length(x) == 0) NA_real_ else min(x) }
safe_max    <- function(x) { x <- x[is.finite(x)]; if (length(x) == 0) NA_real_ else max(x) }
safe_mean   <- function(x) { x <- x[is.finite(x)]; if (length(x) == 0) NA_real_ else mean(x) }
safe_sd     <- function(x) { x <- x[is.finite(x)]; if (length(x) < 2) NA_real_ else sd(x) }

# ------------------------------------------------------------------------------
# 6. MULTI-START FITTING FUNCTION
# ------------------------------------------------------------------------------

fit_one_model <- function(d, animal, model, method) {
  maxBW   <- max(d$BW)
  A_lower <- max(450, maxBW + 1e-3)
  A_upper <- 850
  
  if (method == "Constrained" && A_lower >= A_upper) {
    return(list(
      row = data.frame(Method = method, Animal_ID = animal, Model = model,
                       Status = "Infeasible_Bounds", Attempted_Starts = 0,
                       Converged_Starts = 0, Valid_Starts = 0,
                       Warning_Count = 0, Error_Count = 0, stringsAsFactors = FALSE),
      fit = NULL, log = data.frame()
    ))
  }
  
  # Use maxBW (not BW0) so C is not artificially capped below noisy initial BW
  C_upper <- min(maxBW, A_lower - 1e-5)
  
  if (method == "Constrained" && model == "NegExponential" && C_upper <= 2e-5) {
    return(list(
      row = data.frame(Method = method, Animal_ID = animal, Model = model,
                       Status = "Infeasible_C_Bounds", Attempted_Starts = 0,
                       Converged_Starts = 0, Valid_Starts = 0,
                       Warning_Count = 0, Error_Count = 0, stringsAsFactors = FALSE),
      fit = NULL, log = data.frame()
    ))
  }
  
  bounds <- if (method == "Constrained") make_constrained_bounds(model, A_lower, A_upper, C_upper) else NULL
  starts <- make_start_values(model, d, method, A_lower, A_upper, C_upper)
  
  if (length(starts) == 0) {
    return(list(
      row = data.frame(Method = method, Animal_ID = animal, Model = model,
                       Status = "No_Valid_Starts", Attempted_Starts = 0,
                       Converged_Starts = 0, Valid_Starts = 0,
                       Warning_Count = 0, Error_Count = 0, stringsAsFactors = FALSE),
      fit = NULL, log = data.frame()
    ))
  }
  
  attempts <- vector("list", length(starts))
  tss <- sum((d$BW - mean(d$BW))^2)
  
  for (j in seq_along(starts)) {
    warning_messages <- character()
    error_message    <- NA_character_
    
    fit <- tryCatch(
      withCallingHandlers({
        if (method == "Constrained") {
          nlsLM(models[[model]], data = d, start = starts[[j]],
                lower = bounds$lower, upper = bounds$upper,
                control = nls.lm.control(maxiter = 1024, ftol = 1e-7, ptol = 1e-7))
        } else {
          nlsLM(models[[model]], data = d, start = starts[[j]],
                control = nls.lm.control(maxiter = 1024, ftol = 1e-7, ptol = 1e-7))
        }
      }, warning = function(w) {
        warning_messages <<- c(warning_messages, conditionMessage(w))
        invokeRestart("muffleWarning")
      }),
      error = function(e) {
        error_message <<- conditionMessage(e)
        NULL
      }
    )
    
    converged <- FALSE
    valid_fit <- FALSE
    rss <- NA_real_
    r2  <- NA_real_
    
    if (!is.null(fit)) {
      coefs         <- coef(fit)
      fitted_values <- tryCatch(fitted(fit), error = function(e) rep(NA_real_, nrow(d)))
      fitted_ok     <- length(fitted_values) == nrow(d) && all(is.finite(fitted_values))
      rss           <- sum(residuals(fit)^2)
      r2            <- if (tss > 0) 1 - rss / tss else NA_real_
      converged     <- isTRUE(fit$convInfo$isConv) && fitted_ok && is.finite(rss)
      valid_fit     <- converged && is_valid_params(model, coefs, maxBW)
    }
    
    attempts[[j]] <- list(
      fit = fit, converged = converged, valid_fit = valid_fit,
      rss = rss, r2 = r2, warnings = warning_messages, error = error_message
    )
  }
  
  attempt_log <- bind_rows(lapply(seq_along(attempts), function(j) {
    data.frame(
      Method = method, Animal_ID = animal, Model = model, Start_ID = j,
      Converged = attempts[[j]]$converged, Valid_Fit = attempts[[j]]$valid_fit,
      RSS = attempts[[j]]$rss, R2 = attempts[[j]]$r2,
      Warning = paste(attempts[[j]]$warnings, collapse = " | "),
      Error = attempts[[j]]$error, stringsAsFactors = FALSE
    )
  }))
  
  converged_indices <- which(vapply(attempts, function(x) x$converged, logical(1)))
  valid_indices     <- which(vapply(attempts, function(x) x$valid_fit, logical(1)))
  warning_count     <- sum(vapply(attempts, function(x) length(x$warnings), integer(1)))
  error_count       <- sum(vapply(attempts, function(x) !is.na(x$error), integer(1)))
  
  if (length(valid_indices) == 0) {
    return(list(
      row = data.frame(Method = method, Animal_ID = animal, Model = model,
                       Status = "Failed", Attempted_Starts = length(starts),
                       Converged_Starts = length(converged_indices), Valid_Starts = 0,
                       Warning_Count = warning_count, Error_Count = error_count,
                       stringsAsFactors = FALSE),
      fit = NULL, log = attempt_log
    ))
  }
  
  best_index  <- valid_indices[which.min(vapply(attempts[valid_indices], function(x) x$rss, numeric(1)))]
  best_fit    <- attempts[[best_index]]$fit
  coefs       <- coef(best_fit)
  near_bounds <- if (method == "Constrained") check_boundary(coefs, bounds) else character()
  
  rss  <- sum(residuals(best_fit)^2)
  r2   <- if (tss > 0) 1 - rss / tss else NA_real_
  rmse <- sqrt(mean(residuals(best_fit)^2))
  aic  <- AIC(best_fit)
  bic  <- BIC(best_fit)
  
  n    <- nrow(d)
  npar <- attr(logLik(best_fit), "df")
  if (!is.finite(npar) || npar != (length(coefs) + 1)) {
    stop(paste("Unexpected logLik df for", animal, model, "- got:", npar))
  }
  aicc <- if (n > npar + 1) aic + (2 * npar * (npar + 1)) / (n - npar - 1) else NA_real_
  
  get_coef <- function(x) if (x %in% names(coefs)) as.numeric(coefs[x]) else NA_real_
  
  result_row <- data.frame(
    Method = method, Animal_ID = animal, Model = model, Status = "Converged",
    Attempted_Starts = length(starts), Converged_Starts = length(converged_indices),
    Valid_Starts = length(valid_indices), Warning_Count = warning_count, Error_Count = error_count,
    Asymptote_A = get_coef("A"), B_Param = get_coef("B"), C_Param = get_coef("C"),
    k_Rate = get_coef("k"), M_Param = get_coef("M"),
    R2 = r2, RMSE = rmse, RSS = rss, df_AICc = npar, AIC = aic, AICc = aicc, BIC = bic,
    Hit_Bound_Params = paste(near_bounds, collapse = ";"),
    Hit_Bound_A = any(grepl("^A_", near_bounds)),
    Boundary_Fit = length(near_bounds) > 0,
    Fit_Quality_Flag = ifelse(is.finite(r2) && r2 > 0, "Positive_R2", "Nonpositive_or_Undefined_R2"),
    stringsAsFactors = FALSE
  )
  
  list(row = result_row, fit = best_fit, log = attempt_log)
}

# ------------------------------------------------------------------------------
# 7. RUN ALL MODELS
# ------------------------------------------------------------------------------

methods     <- c("Unconstrained", "Constrained")
result_list <- list()
log_list    <- list()
fit_objects <- list()
counter     <- 1

for (method in methods) {
  cat("\nRunning classical method:", method, "...\n")
  for (animal in animals) {
    d <- animal_data[[animal]]
    if (nrow(d) < 6) next
    for (model in model_names) {
      out <- fit_one_model(d = d, animal = animal, model = model, method = method)
      result_list[[counter]] <- out$row
      log_list[[counter]]    <- out$log
      if (!is.null(out$fit)) fit_objects[[paste(method, animal, model, sep = "__")]] <- out$fit
      counter <- counter + 1
    }
  }
}

results_all <- bind_rows(result_list)
start_log   <- bind_rows(log_list)

# ------------------------------------------------------------------------------
# 8. TECHNICAL SUMMARY (ALL 7) & DISTINCT-FAMILY SUMMARY (6 FAMILIES)
# ------------------------------------------------------------------------------

summary_all <- results_all %>%
  group_by(Method, Model) %>%
  summarise(
    Attempted_Animals = n_distinct(Animal_ID),
    Successful_N      = sum(Status == "Converged"),
    Failed_N          = sum(Status != "Converged"),
    Convergence_Rate  = round(Successful_N / Attempted_Animals, 3),
    Total_Starts      = sum(Attempted_Starts, na.rm = TRUE),
    Converged_Starts  = sum(Converged_Starts, na.rm = TRUE),
    Valid_Starts      = sum(Valid_Starts, na.rm = TRUE),
    Warning_Animals   = sum(Warning_Count > 0, na.rm = TRUE),
    Boundary_Fits     = sum(Boundary_Fit, na.rm = TRUE),
    Hit_Bound_A_N     = sum(Hit_Bound_A, na.rm = TRUE),
    Median_A          = safe_median(Asymptote_A),
    IQR_A             = safe_iqr(Asymptote_A),
    Min_A             = safe_min(Asymptote_A),
    Max_A             = safe_max(Asymptote_A),
    Mean_R2           = safe_mean(R2),
    Mean_RMSE         = safe_mean(RMSE),
    Mean_AIC  = if (Successful_N == Attempted_Animals && all(is.finite(AIC)))  safe_mean(AIC)  else NA_real_,
    Mean_AICc = if (Successful_N == Attempted_Animals && all(is.finite(AICc))) safe_mean(AICc) else NA_real_,
    Mean_BIC  = if (Successful_N == Attempted_Animals && all(is.finite(BIC)))  safe_mean(BIC)  else NA_real_,
    .groups = "drop"
  ) %>%
  arrange(Method, is.na(Mean_AICc), Mean_AICc, desc(Successful_N))

summary_distinct_families <- summary_all %>%
  filter(Model != "NegExponential") %>%
  arrange(Method, is.na(Mean_AICc), Mean_AICc, desc(Successful_N))

# ------------------------------------------------------------------------------
# 9. COMMON CONVERGED SUBSET COMPARISON (6 DISTINCT FAMILIES)
# ------------------------------------------------------------------------------

distinct_families   <- setdiff(model_names, "NegExponential")
common_summary_list <- list()
common_id_list      <- list()

for (method in methods) {
  good <- results_all %>%
    filter(Method == method, Status == "Converged", Model %in% distinct_families)
  
  common_ids <- good %>%
    filter(is.finite(AIC), is.finite(AICc), is.finite(BIC)) %>%
    distinct(Animal_ID, Model) %>%
    count(Animal_ID) %>%
    filter(n == length(distinct_families)) %>%
    pull(Animal_ID)
  
  common_id_list[[method]] <- data.frame(
    Method = rep(method, length(common_ids)), Animal_ID = common_ids, stringsAsFactors = FALSE
  )
  
  cat("Common converged animals (6 distinct families) for", method, ":", length(common_ids), "\n")
  if (length(common_ids) == 0) next
  
  common_data <- good %>%
    filter(Animal_ID %in% common_ids) %>%
    group_by(Animal_ID) %>%
    mutate(
      Delta_AIC  = AIC  - min(AIC),
      Delta_AICc = AICc - min(AICc),
      Delta_BIC  = BIC  - min(BIC)
    ) %>%
    ungroup()
  
  common_summary_list[[method]] <- common_data %>%
    group_by(Model) %>%
    summarise(
      Common_N = n_distinct(Animal_ID),
      Mean_R2 = safe_mean(R2), Mean_RMSE = safe_mean(RMSE),
      Mean_AIC = safe_mean(AIC), SD_AIC = safe_sd(AIC),
      Mean_AICc = safe_mean(AICc), SD_AICc = safe_sd(AICc),
      Mean_BIC = safe_mean(BIC), SD_BIC = safe_sd(BIC),
      Mean_Delta_AIC = safe_mean(Delta_AIC), Mean_Delta_AICc = safe_mean(Delta_AICc),
      Best_AIC_N = sum(Delta_AIC < 1e-8), Best_AICc_N = sum(Delta_AICc < 1e-8),
      Median_A = safe_median(Asymptote_A), Boundary_Fits = sum(Boundary_Fit, na.rm = TRUE),
      .groups = "drop"
    ) %>%
    mutate(Method = method) %>%
    arrange(Mean_AICc)
}

common_summary_all <- bind_rows(common_summary_list)
common_ids_all     <- bind_rows(common_id_list)

# ------------------------------------------------------------------------------
# 10. SAVE & PRINT OUTPUTS
# ------------------------------------------------------------------------------

write.csv(results_all,               "01_Classical_Individual_Results_FINAL.csv",      row.names = FALSE)
write.csv(summary_all,               "01_Classical_Model_Summary_All7_FINAL.csv",      row.names = FALSE)
write.csv(summary_distinct_families, "01_Classical_Distinct_Family_Summary_FINAL.csv", row.names = FALSE)
write.csv(start_log,                 "01_Classical_Multistart_Diagnostics_FINAL.csv",  row.names = FALSE)
write.csv(common_summary_all,        "01_Classical_Common_Subset_Comparison_FINAL.csv",row.names = FALSE)
write.csv(common_ids_all,            "01_Classical_Common_Animals_FINAL.csv",          row.names = FALSE)
saveRDS(fit_objects,                 "01_Classical_Best_Fits_FINAL.rds")

cat("\n=== SCRIPT 1 COMPLETED ===\n")
print(summary_distinct_families)
print(common_summary_all)
