# Hierarchical Bayesian Modelling of Early-Truncated Growth Trajectories in Holstein Heifers

This repository contains the custom R scripts used in the manuscript:

## Overview

Early-truncated longitudinal body-weight records in dairy heifers (where weighing ceases near first insemination, prior to mature asymptotic weight) often cause convergence failure, boundary collapse, and biologically implausible asymptote estimates under classical non-linear least squares. This workflow compares multi-start classical fits against unified hierarchical Bayesian non-linear mixed-effects models (NLMMs) across seven parameterisations (six distinct functional families) and computes the **Synchronised Truncated Area Under the Growth Curve (stAUGC, kg·day)** with full posterior uncertainty propagation.

## Repository Structure

Please run the scripts in sequential order:

1. **`01_Classical_Growth_Models.R`** *(Script 1)* — Fits seven classical non-linear growth parameterisations (six distinct functional families: Brody / Corrected Negative Exponential, Gompertz, Logistic, Von Bertalanffy, Richards, and Weibull) individually to each heifer using deterministic multi-start Levenberg–Marquardt optimisation (`minpack.lm::nlsLM`) under both unconstrained and biologically constrained ($A \in [450, 850]$ kg) specifications. Evaluates convergence rates, boundary collapse, and common-subset AIC/AICc/BIC.
2. **`02A_Hierarchical_Bayesian_Models.R`** *(Script 2A)* — Fits unified hierarchical Bayesian NLMMs jointly across all 344 records (36 heifers) for all seven parameterisations in `brms`/Stan (4 NUTS chains × 4,000 iterations, 2,000 warmup, 8,000 post-warmup draws; `adapt_delta = 0.99`, `max_treedepth = 12`, `init = 0`, `seed = 12345`), using the literature-derived truncated normal prior $A \sim \mathcal{N}_{[450, 850]}(621.8, 95.2)$ kg. Computes MCMC diagnostics ($\hat{R}$, Bulk/Tail ESS, divergences, max-treedepth hits) and formal PSIS-LOO model comparison (`LOOIC`, `elpd_diff`, `se_diff`, 2-SE rule).
3. **`02B_Prior_Sensitivity_and_PPC.R`** *(Script 2B)* — Conducts a four-scenario prior sensitivity analysis (`Tight_SD50`, `Baseline_SD95`, `Wide_SD200`, and upper-unbounded `Weakly_Informative`) on the selected hierarchical Bayesian Logistic NLMM, runs prior and posterior predictive checks (generating Supplementary Figures S1–S3), evaluates common-window stAUGC rank stability across priors, and calculates per-animal lag-1 residual autocorrelations.
4. **`03_AR1_stAUGC_and_Metric_Correlations.R`** *(Script 3)* — Fits a discrete lag-1 autoregressive `AR(1)` residual sensitivity model; propagates all 8,000 post-warmup MCMC draws to compute individual unadjusted Predicted Time to Insemination (PTI), synchronised 228–375 kg transition duration, exact closed-form stAUGC (kg·day) over the common 144.6-day post-228 kg window, and posterior rank probabilities; computes Spearman and Kendall rank correlations with 2,000-replicate bootstrap 95% CIs against seven alternative growth metrics; and evaluates stAUGC ranking stability across seven starting-weight and integration-window configurations.
5. **`04_Publication_Figures.R`** *(Script 4)* — Generates the four 300-DPI publication-ready anonymised figures (`Figure 1`–`Figure 4`) directly from the locked outputs of Scripts 1–3.

## Software Requirements

All analyses were conducted in **R** using the following packages:

* **Data import & manipulation:** `readxl`, `dplyr`, `tidyr`
* **Classical non-linear modelling:** `minpack.lm`
* **Hierarchical Bayesian modelling & diagnostics:** `brms` (with Stan backend), `posterior`, `loo`
* **Visualisation:** `ggplot2`

## Data Availability & Confidentiality

The raw commercial farm dataset (`heifers.xlsx`) is not publicly hosted in this repository due to commercial farm confidentiality, and the internal ear-tag anonymisation key (`00_Animal_ID_Mapping_INTERNAL_ONLY.csv`) is strictly excluded. Anonymised data are available from the corresponding author upon reasonable request.

Expected input format for running the scripts locally (`heifers.xlsx`, 3 columns):
* `ID` — animal identifier (automatically mapped to anonymised `Animal_01`–`Animal_36` labels by Script 1)
* `Day` — relative monitoring time in days (`Day = 0` at initial weighing)
* `BW` — liveweight in kilograms (kg)

## Reproducibility

All MCMC chains, bootstrap resamples, and optimisation routines use a fixed random seed (`seed = 12345`). Running Scripts `01` through `04` sequentially reproduces all numerical summaries, supplementary tables, and 300-DPI figures reported in the manuscript. Minor numerical differences between independent MCMC runs remain within Monte Carlo error (< 0.2 kg for population A).
