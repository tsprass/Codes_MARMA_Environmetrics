# Codes_MARMA_Environmetrics

Reproducible R code, dataset, simulation outputs, LaTeX tables, and figures for the paper:

> Pumi, G., Matsuoka, D. H., Prass, T. S., & Palm, B. G. (2026). *A Matsuoka-Based GARMA Model for Environmental and Energy Systems: Theory, Estimation, and Applications*. **Environmetrics**, 37(3), e70095. https://doi.org/10.1002/env.70095

Implements the Matsuoka Autoregressive Moving Average (MARMA) simulation studies and the U.S. electricity generation application using the [BTSR](https://github.com/tsprass/BTSR) package.

> **Status:** All simulation and application scripts (`00` through `05`), pre-computed outputs, LaTeX tables, and figures for the main text, Appendix B, and Supporting Information have been reviewed and published.

Run the scripts from the repository root. Every parallel script defines `n_cores` near the top (default `7L`); adjust it to match your machine.

---

## Scripts

Pre-computed simulation and estimation outputs are already included in `results/`, so the heavy scripts (`02 - MC_MARMA.R`, `02 - MC_MARMA_goodness_of_fit.R`, `03 - MC_bootstrap_CI.R`, `04 - MC_prediction_intervals.R`, and `05 - application_estimation.R`) only need to be run if you wish to regenerate the raw outputs from scratch.

| File | Description |
|---|---|
| `00 - functions.R` | Shared helper functions sourced by the scripts below (densities, CDFs, RNG, quantile residuals, forecast accuracy metrics, and recursive bootstrap prediction intervals). Not meant to be run on its own. |
| `01 - densities_section2.R` | Minimizes the $`L_1`$ distance between the Matsuoka density at $`\mu = 0.38`$ and the Beta and Kumaraswamy densities, producing `figures/densities_MBK.pdf` (**Figure 1**). |
| `02 - MC_MARMA.R` | Runs the Section 5.1 point-estimation Monte Carlo experiment (9 MARMA(1, 1) scenarios with sinusoidal covariate $`X_t = \sin(\pi t / 50)`$, $`\beta = -0.5`$, `cloglog` link, $`n \in \{100, 200, 500\}`$, $`1{,}000`$ replicas) in parallel via `doRNG`. Saves raw results to `results/MARMA_MC_results.csv`. |
| `02 - MC_MARMA_goodness_of_fit.R` | Runs the Section 5.3 covariate-free goodness-of-fit Monte Carlo study (9 scenarios, $`n \in \{100, 200, 500\}`$, $`1{,}000`$ replicas), evaluating Wild-Bootstrap (WB), Anderson-Darling (AD), Cramér-von Mises (CvM), Lilliefors/KS, and Shapiro-Francia (SF) tests at the 5% level. Saves `results/MARMA_MC_goodness_of_fit.csv` and `tables/table4_gof_tests.tex` (**Table 4**). |
| `02 - MC_MARMA_tables.R` | Reads `results/MARMA_MC_results.csv` and `results/MARMA_MC_goodness_of_fit.csv` and generates `tables/table1_point_estimation.tex` (**Table 1**) and `tables/table4_gof_tests.tex` (**Table 4**). |
| `02 - MC_MARMA_figures.R` | Reads `results/MARMA_MC_results.csv` and generates `figures/ref.pdf` (**Figure 2**), `figures/alpha05BP.pdf` and `figures/alpha1BP.pdf` (**Figure 3**), and the 48 pairwise joint/marginal plots `figures/*_case{1..8}.pdf` (**Figure 4** and **Supporting Information Figures S1–S8**). |
| `02 - MC_MARMA_mvn_tests.R` | Reads `results/MARMA_MC_results.csv` and runs pairwise Henze-Zirkler and Energy bivariate normality tests (all replicas and after removing up to 10 extreme Mahalanobis outliers) across all 9 scenarios. Saves `results/mvn_tests.RData` and `tables/table2_mvn.tex` (**Table 2**, Case 8). |
| `03 - MC_bootstrap_CI.R` | Runs the Section 5.2 parametric bootstrap 95% confidence interval simulation ($`1{,}000`$ replicas $`\times`$ $`1{,}000`$ bootstrap draws, $`n \in \{100, 200, 500\}`$). By default (`include_phi08 <- FALSE`), runs the 6 scenarios with $`|\phi| \le 0.4`$ (Cases 1, 3, 4, 6, 8, 9); set `include_phi08 <- TRUE` to include the unstable $`|\phi| = 0.8`$ cases. Saves `results/MARMA_Boot_IC_results.csv`. |
| `03 - MC_bootstrap_CI_table.R` | Reads `results/MARMA_Boot_IC_results.csv` and generates `tables/table3_bootstrap_ci.tex` (**Table 3**: empirical 95% CI coverage rates). |
| `03 - MC_bootstrap_CI_figures.R` | Reads `results/MARMA_Boot_IC_results.csv` and generates `figures/PBCI_limits.pdf` (**Figure 5**: lower and upper bootstrap CI limit boxplots). |
| `04 - MC_prediction_intervals.R` | Runs the Section 5.4 out-of-sample bootstrap prediction interval study (4 covariate-free MARMA(1, 1) models with $`\alpha = 1`$, $`1{,}000`$ replicas, $`m = 500`$ bootstrap paths, horizons $`h = 1, \dots, 50`$, nominal levels $`\delta \in \{0.01, 0.05, 0.10\}`$). Saves `results/MARMA_pred_coverage.csv` and `results/MARMA_pred_width.csv`. |
| `04 - MC_prediction_intervals_figures.R` | Reads `results/MARMA_pred_coverage.csv` and `results/MARMA_pred_width.csv` and generates `figures/pred.pdf` (**Figure 6**, top panel: coverage) and `figures/pred_width.pdf` (**Figure 6**, bottom panel: average width). |
| `05 - application_stepwise.R` | Implements the dual-optimizer (`L-BFGS-B` / `Nelder-Mead` fallback) stepwise selection routine (`stepwise.btsr()`) sourced by `05 - application_estimation.R`. Not meant to be run on its own. |
| `05 - application_estimation.R` | Fits all 36 GARMA configurations (MARMA, KARMA, $`\beta`$ARMA $`\times`$ `{logit, loglog, cloglog}` $`\times`$ `{L-BFGS-B, Nelder-Mead}` $`\times`$ with/without harmonic regressors) plus the logit-transformed SARMA benchmark on the U.S. non-hydroelectric electricity generation share ($`n = 259`$ in-sample, $`h = 30`$ hold-out). Saves `results/final_models_btsr.rds`, `results/results_table.rds`, `results/sarma_model.rds`, and `results/simulacao_log.txt`. |
| `05 - application_tables_figures.R` | Reads the outputs of `05 - application_estimation.R` and generates all Section 6 and Appendix B outputs: `tables/table5_gof_best.tex` (**Table 5**), `tables/table6_rmse_oos.tex` (**Table 6**), `tables/table7_best_worst_coefs.tex` (**Table 7**), `tables/tableB1_stability.tex` (**Table B1**), `tables/tableB2_ar_roots.tex` (**Table B2**), `tables/tableB3_gof_all.tex` (**Table B3**), `figures/fts.pdf`, `facf.pdf`, `fpacf.pdf`, `fsazo.pdf` (**Figure 7**), `figures/diagnosticPlot.pdf` (**Figure 8**), `figures/PlotRMSE.pdf` (**Figure 9**), `figures/Predictions_indiv.pdf` (**Figure 10**), `figures/ICPlot.pdf` (**Figure 11**), `figures/PlotRMSEBars.pdf` (**Figure B1**), and `figures/metrics_plot.pdf` (**Figure B2**). |

### Functions in `00 - functions.R`

| Function | Description |
|---|---|
| `dmatsu()`, `pmatsu()`, `rmatsu()` | Density, CDF, and random generator for the Matsuoka distribution parameterized by its mean $`\mu \in (0, 1)`$ via $`\kappa = \mu^{2/3} / (1 - \mu^{2/3})`$. |
| `dbeta_mu()`, `pbeta_mu()`, `dkuma()`, `pkuma()` | Densities and CDFs for the Beta (mean $`\mu`$, precision $`\nu`$) and Kumaraswamy (median $`\mu`$, shape $`\nu`$) distributions. |
| `test.ts()` | Checks whether a simulated $`(0, 1)`$-valued time series is numerically degenerate (contains `NA`/`NaN` or values indistinguishable from 0 or 1). |
| `res_quant()`, `q.res()` | Computes quantile residuals $`e_t^{(q)} = \Phi^{-1}(F(Y_t \mid \mathcal{F}_{t-1}))`$ and runs the Ljung-Box and normality goodness-of-fit diagnostics (SW, AD, CvM, KS, SF). |
| `get_link_fun()` | Returns the link function (`logit`, `loglog`, or `cloglog`) corresponding to a character name. |
| `calc_rmse()`, `calc_mape()`, `calc_mda_one_step()`, `calc_mda()` | Computes in-sample and cumulative $`h`$-step-ahead RMSE, MAPE, and Mean Directional Accuracy (MDA). |
| `boot_IC()` | Computes recursive out-of-sample bootstrap prediction intervals for any fitted GARMA (`BTSR`) model by iteratively updating the systematic component (Sections 4.3 and 6.4). |

---

## Data and Results

| Path | Description |
|---|---|
| `data/Net_generation_United_States_all_sectors_monthly.csv` | Monthly U.S. net electricity generation (all sectors, Jan 2001 – Jan 2025, $`N = 289`$), retrieved 04/04/2025 from the U.S. Energy Information Administration (EIA) Electricity Data Browser (<https://www.eia.gov/electricity/data/browser/topic/>). Analyzed series: $`1 - \text{hydroelectric} / \text{all\_fuels}`$ ($`n = 259`$ training, $`h = 30`$ hold-out). |
| `results/MARMA_MC_results.csv` | Pre-computed Section 5.1 point-estimation Monte Carlo results (27,000 rows). |
| `results/MARMA_MC_goodness_of_fit.csv` | Pre-computed Section 5.3 covariate-free goodness-of-fit Monte Carlo results (27,000 rows). |
| `results/mvn_tests.RData` | Pre-computed Henze-Zirkler and Energy bivariate normality test p-values across all 9 scenarios. |
| `results/MARMA_Boot_IC_results.csv` | Pre-computed Section 5.2 parametric bootstrap CI results (72,000 rows). |
| `results/MARMA_pred_coverage.csv`, `results/MARMA_pred_width.csv` | Pre-computed Section 5.4 out-of-sample prediction interval coverage and width results (36,000 rows each). |
| `results/final_models_btsr.rds`, `results/results_table.rds`, `results/sarma_model.rds`, `results/simulacao_log.txt` | Fitted GARMA and SARMA models, summary metrics, and stepwise execution log from Section 6. |
| `tables/` | Generated LaTeX tables for the main text (Tables 1–7) and Appendix B (Tables B1–B3). |
| `figures/` | Generated PDF figures for the main text (Figures 1–11), Appendix B (Figures B1–B2), and Supporting Information (Figures S1–S8). |

---

## Requirements

- **R** (`>= 4.0`)
- **[BTSR](https://github.com/tsprass/BTSR)** (Prass & Pumi, 2025)
- **CRAN packages:**

```r
install.packages(c(
  "BTSR",
  "foreach", "doParallel", "doRNG", "matrixStats",
  "vrtest", "nortest", "MVN", "forecast", "lmtest",
  "dplyr", "tidyr", "stringr", "ggplot2", "ggpubr", "ggh4x", "kableExtra"
))
```

> **Linux note:** Installing `MVN` compiles `gsl` and `energy`, which requires the GNU Scientific Library headers (`sudo apt install libgsl-dev` on Ubuntu/Debian).

> **Reproducibility note:** The scripts in this repository were refactored and standardized for publication (including reproducible parallel random number generation via `doRNG`). While the results reported in the published paper were obtained using an earlier version of the `BTSR` package (under R 4.3.1), the pre-computed outputs, tables, and figures included in this repository were generated using a newer version of `BTSR`, which has since undergone updates and bug fixes. Consequently, numerical or diagnostic differences may appear relative to the published tables and figures, without altering the main conclusions of the paper.

---

## Citation

If you use this code or the MARMA model in your work, please cite:

```bibtex
@article{pumi2026marma,
  author  = {Pumi, Guilherme and Matsuoka, Danilo Hiroshi and Prass, Taiane Schaedler and Palm, Bruna Gregory},
  title   = {A {Matsuoka}-Based {GARMA} Model for Environmental and Energy Systems: Theory, Estimation, and Applications},
  journal = {Environmetrics},
  year    = {2026},
  volume  = {37},
  number  = {3},
  pages   = {e70095},
  doi     = {10.1002/env.70095}
}
```
