# ==============================================================================
# SCRIPT 4 : Publication-Ready Anonymised Figures (300 dpi)
# Fully synchronised with locked Scripts 1, 2A, 2B, and 3 outputs
# ==============================================================================

library(brms)
library(ggplot2)
library(dplyr)
library(tidyr)
library(readxl)
library(posterior)

# ------------------------------------------------------------------------------
# 1. LOAD DATA & LOCKED UPSTREAM OUTPUTS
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
    Animal_ID = as.character(Animal_ID),
    Day_s     = ifelse(Day <= 0, 1e-4, Day) / 100
  ) %>%
  arrange(Animal_ID, Day)

cl_ind   <- read.csv("01_Classical_Individual_Results_FINAL.csv", stringsAsFactors = FALSE)
fit_hier <- readRDS("fitted_models_v2/fit_Logistic.rds")
full_ind <- read.csv("03_Individual_Posterior_stAUGC_and_Metrics_FINAL.csv", stringsAsFactors = FALSE)
ar1_meta <- read.csv("03_AR1_Sensitivity_Summary_FINAL.csv", stringsAsFactors = FALSE)

# Exact common biological window from Script 3
COMMON_WIN <- ar1_meta$Common_Window_Days[1]
cat("Loaded common biological window from Script 3:", COMMON_WIN, "days\n")

# Posterior draws for individual curves (8,000 draws x 36 animals)
c_arr <- coef(fit_hier, summary = FALSE)$Animal_ID

# Exact posterior expected curve E[f(theta) | y] and 95% CrI on calendar monitoring time
get_bayes_curve <- function(animal_id, t_grid) {
  A_d <- c_arr[, animal_id, "A_Intercept"]
  B_d <- exp(c_arr[, animal_id, "logB_Intercept"])
  k_d <- exp(c_arr[, animal_id, "logk_Intercept"]) / 100
  
  pred_mat <- sapply(t_grid, function(t) A_d / (1 + B_d * exp(-k_d * t)))
  data.frame(
    Time  = t_grid,
    Mean  = colMeans(pred_mat),
    Lower = apply(pred_mat, 2, quantile, 0.025),
    Upper = apply(pred_mat, 2, quantile, 0.975)
  )
}

# Exact posterior expected curve & 95% CrI synchronised from w_start (228 kg)
get_bayes_curve_sync <- function(animal_id, t_sync_grid, w_start = 228) {
  A_d <- c_arr[, animal_id, "A_Intercept"]
  B_d <- exp(c_arr[, animal_id, "logB_Intercept"])
  k_d <- exp(c_arr[, animal_id, "logk_Intercept"]) / 100
  
  ratio <- ((A_d / w_start) - 1) / B_d
  valid <- (A_d > w_start) & (ratio > 0)
  
  A_v   <- A_d[valid]
  B_v   <- B_d[valid]
  k_v   <- k_d[valid]
  t_228 <- -log(ratio[valid]) / k_v
  
  pred_mat <- sapply(t_sync_grid, function(ts) A_v / (1 + B_v * exp(-k_v * (t_228 + ts))))
  data.frame(
    Time  = t_sync_grid,
    Mean  = colMeans(pred_mat),
    Lower = apply(pred_mat, 2, quantile, 0.025),
    Upper = apply(pred_mat, 2, quantile, 0.975)
  )
}

fmt_A <- function(val) {
  if (!is.finite(val)) return("NA")
  if (val >= 1e5) formatC(val, format = "e", digits = 2) else format(round(val, 0), big.mark = ",")
}

# ==============================================================================
# FIGURE 1: TWO-PANEL CLASSICAL (FROM SCRIPT 1) vs HIERARCHICAL BAYESIAN
# ==============================================================================

pref_id <- id_map %>% filter(Original_ID == "3636") %>% pull(Animal_ID)

check_animal_all3 <- function(aid) {
  sub <- cl_ind %>% filter(Animal_ID == aid, Status == "Converged")
  has_con_log  <- any(sub$Method == "Constrained"   & sub$Model == "Logistic")
  has_unc_log  <- any(sub$Method == "Unconstrained" & sub$Model == "Logistic")
  has_unc_gomp <- any(sub$Method == "Unconstrained" & sub$Model == "Gompertz")
  has_con_log && has_unc_log && has_unc_gomp
}

if (length(pref_id) == 1 && check_animal_all3(pref_id)) {
  ex_id <- pref_id
} else {
  cand_ids <- unique(df$Animal_ID)[sapply(unique(df$Animal_ID), check_animal_all3)]
  cand_info <- cl_ind %>%
    filter(Animal_ID %in% cand_ids, Method == "Unconstrained", Model == "Gompertz", Status == "Converged") %>%
    filter(Asymptote_A > 1000) %>%
    arrange(abs(Asymptote_A - 1800))
  ex_id <- if (nrow(cand_info) > 0) cand_info$Animal_ID[1] else cand_ids[1]
}
cat("Figure 1 exemplar animal (all 3 classical fits converged in Script 1):", ex_id, "\n")

df_ex <- df %>% filter(Animal_ID == ex_id)

p_con_log  <- cl_ind %>% filter(Animal_ID == ex_id, Method == "Constrained",   Model == "Logistic")
p_unc_log  <- cl_ind %>% filter(Animal_ID == ex_id, Method == "Unconstrained", Model == "Logistic")
p_unc_gomp <- cl_ind %>% filter(Animal_ID == ex_id, Method == "Unconstrained", Model == "Gompertz")

lbl_bayes    <- "Hierarchical Bayesian Logistic (95% CrI, expected curve)"
lbl_con_log  <- paste0("Constrained Classical Logistic (A = ", fmt_A(p_con_log$Asymptote_A), " kg)")
lbl_unc_log  <- paste0("Unconstrained Classical Logistic (A = ", fmt_A(p_unc_log$Asymptote_A), " kg)")
lbl_unc_gomp <- paste0("Unconstrained Classical Gompertz (A = ", fmt_A(p_unc_gomp$Asymptote_A), " kg)")

build_fig1_panel <- function(t_grid, panel_name, y_cap = Inf) {
  b_df <- get_bayes_curve(ex_id, t_grid)
  
  c_con_log  <- p_con_log$Asymptote_A  / (1 + p_con_log$B_Param * exp(-p_con_log$k_Rate * t_grid))
  c_unc_log  <- p_unc_log$Asymptote_A  / (1 + p_unc_log$B_Param * exp(-p_unc_log$k_Rate * t_grid))
  c_unc_gomp <- p_unc_gomp$Asymptote_A * exp(-p_unc_gomp$B_Param * exp(-p_unc_gomp$k_Rate * t_grid))
  
  lines_df <- bind_rows(
    data.frame(Day = t_grid, BW = b_df$Mean,  Model = lbl_bayes),
    data.frame(Day = t_grid, BW = c_con_log,  Model = lbl_con_log),
    data.frame(Day = t_grid, BW = c_unc_log,  Model = lbl_unc_log),
    data.frame(Day = t_grid, BW = c_unc_gomp, Model = lbl_unc_gomp)
  ) %>%
    mutate(
      BW    = ifelse(BW > y_cap, NA_real_, BW),
      Panel = panel_name
    )
  
  rib_df <- b_df %>%
    rename(Day = Time) %>%
    mutate(Panel = panel_name)
  
  list(lines = lines_df, ribbon = rib_df)
}

pan1A <- build_fig1_panel(seq(0, max(df_ex$Day) + 30, length.out = 150),
                          "A. Observed Monitoring Window", y_cap = 500)
pan1B <- build_fig1_panel(seq(0, 1500, length.out = 250),
                          "B. Long-Term Projection (0-1,500 days)", y_cap = 2200)

df_f1_lines <- bind_rows(pan1A$lines, pan1B$lines)
df_f1_rib   <- bind_rows(pan1A$ribbon, pan1B$ribbon)
df_f1_pts   <- bind_rows(
  df_ex %>% mutate(Panel = "A. Observed Monitoring Window"),
  df_ex %>% mutate(Panel = "B. Long-Term Projection (0-1,500 days)")
)

model_levels <- c(lbl_bayes, lbl_con_log, lbl_unc_log, lbl_unc_gomp)
df_f1_lines$Model <- factor(df_f1_lines$Model, levels = model_levels)

fig1 <- ggplot() +
  geom_ribbon(data = df_f1_rib, aes(x = Day, ymin = Lower, ymax = Upper),
              fill = "#1f78b4", alpha = 0.22) +
  geom_line(data = df_f1_lines, aes(x = Day, y = BW, color = Model, linetype = Model),
            linewidth = 1.05, na.rm = TRUE) +
  geom_point(data = df_f1_pts, aes(x = Day, y = BW), color = "black", size = 2.0) +
  facet_wrap(~ Panel, scales = "free", ncol = 2) +
  scale_color_manual(values = setNames(c("#1f78b4", "#ff7f00", "#e31a1c", "#33a02c"), model_levels)) +
  scale_linetype_manual(values = setNames(c("solid", "longdash", "dashed", "dotdash"), model_levels)) +
  labs(
    title = paste0("Classical vs. Hierarchical Bayesian Growth Trajectories (", gsub("_", " ", ex_id), ")"),
    x = "Monitoring time (days)",
    y = "Body weight (kg)"
  ) +
  theme_minimal(base_size = 12) +
  theme(
    legend.position = "bottom",
    legend.title = element_blank(),
    strip.text = element_text(face = "bold", size = 11),
    plot.title = element_text(face = "bold", hjust = 0.5)
  ) +
  guides(color = guide_legend(nrow = 2), linetype = guide_legend(nrow = 2))

ggsave("Figure_1_Classical_vs_Bayesian.png", plot = fig1, width = 11, height = 5.6, dpi = 300)

# ==============================================================================
# FIGURE 2: INDIVIDUAL POSTERIOR EXPECTED CURVES vs TYPICAL HEIFER TRAJECTORY
# ==============================================================================

t_seq2 <- seq(0, 1500, length.out = 150)

# Exact posterior mean trajectory E[f(A_i, B_i, k_i) | y] for every animal (avoids Jensen bias)
df_spaghetti <- bind_rows(lapply(full_ind$Animal_ID, function(aid) {
  get_bayes_curve(aid, t_seq2) %>%
    transmute(Day = Time, BW = Mean, Animal_ID = aid)
}))

# Typical heifer trajectory (fixed effects only, random effects = 0) with 95% CrI
fe_draws <- as_draws_df(fit_hier)
pop_A    <- fe_draws$b_A_Intercept
pop_B    <- exp(fe_draws$b_logB_Intercept)
pop_k    <- exp(fe_draws$b_logk_Intercept) / 100
pop_mat  <- sapply(t_seq2, function(t) pop_A / (1 + pop_B * exp(-pop_k * t)))

df_pop <- data.frame(
  Day   = t_seq2,
  Mean  = colMeans(pop_mat),
  Lower = apply(pop_mat, 2, quantile, 0.025),
  Upper = apply(pop_mat, 2, quantile, 0.975)
)

lbl_pop <- "Typical heifer trajectory (fixed effects, 95% CrI)"

fig2 <- ggplot() +
  geom_line(data = df_spaghetti, aes(x = Day, y = BW, group = Animal_ID),
            color = "grey70", alpha = 0.65, linewidth = 0.65) +
  geom_point(data = df, aes(x = Day, y = BW), color = "grey30", alpha = 0.35, size = 1.1) +
  geom_ribbon(data = df_pop, aes(x = Day, ymin = Lower, ymax = Upper),
              fill = "#d95f02", alpha = 0.22) +
  geom_line(data = df_pop, aes(x = Day, y = Mean, color = lbl_pop), linewidth = 1.5) +
  scale_color_manual(name = "", values = setNames("#d95f02", lbl_pop)) +
  labs(
    title = "Individual Posterior Expected Growth Trajectories vs. Typical Heifer Curve",
    x = "Monitoring time (days)",
    y = "Body weight (kg)"
  ) +
  theme_minimal(base_size = 13) +
  theme(legend.position = "bottom", plot.title = element_text(face = "bold", hjust = 0.5))

ggsave("Figure_2_Spaghetti_Plot.png", plot = fig2, width = 8.5, height = 6, dpi = 300)

# ==============================================================================
# FIGURE 3: TWO-PANEL COMPARISON — UNADJUSTED PTI vs SYNCHRONISED 228–375 kg
# ==============================================================================

fast_pti <- full_ind %>% slice_min(PTI_mean, n = 1)
slow_pti <- full_ind %>% slice_max(PTI_mean, n = 1)
fast_dur <- full_ind %>% slice_min(Dur_228_375_mean, n = 1)
slow_dur <- full_ind %>% slice_max(Dur_228_375_mean, n = 1)

p3A_name <- "A. Unadjusted PTI (from entry; confounded by entry BW)"
p3B_name <- "B. Synchronised 228-375 kg Transition Duration"

lbl_f_pti <- paste0("Earliest PTI: ", gsub("_", " ", fast_pti$Animal_ID),
                    " (entry ", fast_pti$BW_first, " kg; PTI ", round(fast_pti$PTI_mean, 1), " d)")
lbl_s_pti <- paste0("Latest PTI: ", gsub("_", " ", slow_pti$Animal_ID),
                    " (entry ", slow_pti$BW_first, " kg; PTI ", round(slow_pti$PTI_mean, 1), " d)")
lbl_f_dur <- paste0("Fastest 228-375 kg: ", gsub("_", " ", fast_dur$Animal_ID),
                    " (", round(fast_dur$Dur_228_375_mean, 1), " d)")
lbl_s_dur <- paste0("Slowest 228-375 kg: ", gsub("_", " ", slow_dur$Animal_ID),
                    " (", round(slow_dur$Dur_228_375_mean, 1), " d)")

df_f3 <- bind_rows(
  get_bayes_curve(fast_pti$Animal_ID, seq(0, 440, length.out = 200)) %>%
    mutate(Profile = lbl_f_pti, Panel = p3A_name),
  get_bayes_curve(slow_pti$Animal_ID, seq(0, 440, length.out = 200)) %>%
    mutate(Profile = lbl_s_pti, Panel = p3A_name),
  get_bayes_curve_sync(fast_dur$Animal_ID, seq(0, 270, length.out = 200), w_start = 228) %>%
    mutate(Profile = lbl_f_dur, Panel = p3B_name),
  get_bayes_curve_sync(slow_dur$Animal_ID, seq(0, 270, length.out = 200), w_start = 228) %>%
    mutate(Profile = lbl_s_dur, Panel = p3B_name)
)

df_f3_seg <- data.frame(
  Panel = c(p3A_name, p3A_name, p3B_name, p3B_name),
  x     = c(fast_pti$PTI_mean, slow_pti$PTI_mean, fast_dur$Dur_228_375_mean, slow_dur$Dur_228_375_mean),
  col   = c("forestgreen", "firebrick", "#1b9e77", "#d95f02")
)

df_f3_base <- data.frame(
  Panel = c(p3B_name),
  yint  = c(228)
)

prof_levels <- c(lbl_f_pti, lbl_s_pti, lbl_f_dur, lbl_s_dur)
prof_cols   <- setNames(c("forestgreen", "firebrick", "#1b9e77", "#d95f02"), prof_levels)
df_f3$Profile <- factor(df_f3$Profile, levels = prof_levels)

fig3 <- ggplot(df_f3, aes(x = Time, y = Mean, color = Profile, fill = Profile)) +
  geom_ribbon(aes(ymin = Lower, ymax = Upper), alpha = 0.18, color = NA) +
  geom_line(linewidth = 1.15) +
  geom_hline(yintercept = 375, linetype = "dashed", color = "#1f78b4", linewidth = 0.85) +
  geom_hline(data = df_f3_base, aes(yintercept = yint), linetype = "dashed", color = "grey40", linewidth = 0.75) +
  geom_segment(data = df_f3_seg, aes(x = x, xend = x, y = 0, yend = 375),
               inherit.aes = FALSE, linetype = "dotted", color = df_f3_seg$col, linewidth = 0.95) +
  facet_wrap(~ Panel, scales = "free_x", ncol = 2) +
  scale_color_manual(values = prof_cols) +
  scale_fill_manual(values = prof_cols) +
  coord_cartesian(ylim = c(0, 500)) +
  labs(
    title = "Target Insemination Weight (375 kg): Unadjusted PTI vs. Synchronised Transition",
    x = "Time (days: monitoring time in Panel A; synchronised time from 228 kg in Panel B)",
    y = "Body weight (kg)"
  ) +
  theme_minimal(base_size = 12) +
  theme(
    legend.position = "bottom",
    legend.title = element_blank(),
    strip.text = element_text(face = "bold", size = 10.5),
    plot.title = element_text(face = "bold", hjust = 0.5)
  ) +
  guides(color = guide_legend(nrow = 2), fill = guide_legend(nrow = 2))

ggsave("Figure_3_PTI_and_Synchronised_Transition.png", plot = fig3, width = 11.2, height = 5.8, dpi = 300)

# ==============================================================================
# FIGURE 4: stAUGC COMPARISON (EXACT POSTERIOR CURVES, 95% CrI & COMMON WINDOW)
# ==============================================================================

high_st <- full_ind %>% slice_max(stAUGC_mean, n = 1)
low_st  <- full_ind %>% slice_min(stAUGC_mean, n = 1)

t_sync4 <- seq(0, COMMON_WIN, length.out = 150)

lbl_high <- paste0(
  "Highest posterior mean stAUGC (", gsub("_", " ", high_st$Animal_ID), ": ",
  format(round(high_st$stAUGC_mean, 0), big.mark = ","), " [95% CrI: ",
  format(round(high_st$stAUGC_Q2.5, 0), big.mark = ","), "-",
  format(round(high_st$stAUGC_Q97.5, 0), big.mark = ","), "] kg\u00B7day)"
)
lbl_low <- paste0(
  "Lowest posterior mean stAUGC (", gsub("_", " ", low_st$Animal_ID), ": ",
  format(round(low_st$stAUGC_mean, 0), big.mark = ","), " [95% CrI: ",
  format(round(low_st$stAUGC_Q2.5, 0), big.mark = ","), "-",
  format(round(low_st$stAUGC_Q97.5, 0), big.mark = ","), "] kg\u00B7day)"
)

df_fig4 <- bind_rows(
  get_bayes_curve_sync(high_st$Animal_ID, t_sync4, w_start = 228) %>% mutate(Profile = lbl_high),
  get_bayes_curve_sync(low_st$Animal_ID,  t_sync4, w_start = 228) %>% mutate(Profile = lbl_low)
)

st_levels <- c(lbl_high, lbl_low)
df_fig4$Profile <- factor(df_fig4$Profile, levels = st_levels)

fig4 <- ggplot(df_fig4, aes(x = Time, y = Mean, fill = Profile, color = Profile)) +
  geom_area(alpha = 0.14, position = "identity", color = NA) +
  geom_ribbon(aes(ymin = Lower, ymax = Upper), alpha = 0.28, color = NA) +
  geom_line(linewidth = 1.2) +
  geom_hline(yintercept = 375, linetype = "dashed", color = "#1f78b4", linewidth = 0.9) +
  geom_hline(yintercept = 228, linetype = "dashed", color = "grey30", linewidth = 0.8) +
  geom_vline(xintercept = COMMON_WIN, linetype = "dotted", color = "black", linewidth = 0.9) +
  scale_x_continuous(breaks = c(0, 50, 100, round(COMMON_WIN, 1))) +
  scale_fill_manual(values = setNames(c("forestgreen", "firebrick"), st_levels)) +
  scale_color_manual(values = setNames(c("darkgreen", "darkred"), st_levels)) +
  annotate("text", x = 2, y = 388, label = "Target insemination weight (375 kg)",
           color = "#1f78b4", fontface = "bold", hjust = 0, size = 4) +
  annotate("text", x = 2, y = 236, label = "Synchronisation baseline (228 kg)",
           color = "grey20", hjust = 0, size = 3.8) +
  coord_cartesian(ylim = c(0, 415)) +
  labs(
    title = "Synchronised Truncated Area Under the Growth Curve (stAUGC)",
    x = paste0("Synchronised biological time window (0 to ", round(COMMON_WIN, 1), " days)"),
    y = "Body weight (kg)"
  ) +
  theme_minimal(base_size = 12.5) +
  theme(
    legend.position = "bottom",
    legend.title = element_blank(),
    plot.title = element_text(hjust = 0.5, face = "bold")
  ) +
  guides(color = guide_legend(nrow = 2), fill = guide_legend(nrow = 2))

ggsave("Figure_4_stAUGC_Comparison.png", plot = fig4, width = 9.2, height = 6.2, dpi = 300)

cat("\n=== SCRIPT 4 COMPLETED: All 4 publication figures saved ===\n")
