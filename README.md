# MARMA — A Matsuoka-Based GARMA Model for Environmental and Energy Systems

Reproducible R scripts and dataset accompanying the paper:

> **Pumi, G., Matsuoka, D. H., Prass, T. S., & Palm, B. G. (2026).**  
> *A Matsuoka-Based GARMA Model for Environmental and Energy Systems: Theory, Estimation, and Applications.*  
> **Environmetrics**, 37(3), e70095.  
> DOI: [10.1002/env.70095](https://doi.org/10.1002/env.70095)

---

## Repository Structure

All R scripts live at the repository root and are prefixed (`00`–`05`) by section and execution order. Outputs are organized automatically into `results/`, `tables/`, and `figures/`.

```text
Codes_MARMA_Environmetrics/
├── data/
│   └── Net_generation_United_States_all_sectors_monthly.csv
├── results/                                # Simulation outputs (.csv, .rds, .RData, logs)
├── tables/                                 # Generated LaTeX tables (.tex)
├── figures/                                # Generated figures (.pdf)
├── 00 - functions.R                        # Shared helpers (densities, CDFs, residuals, metrics, boot_IC)
├── 01 - densities_section2.R               # Section 2: Figure 1
├── 02 - MC_MARMA.R                         # Section 5.1: Point estimation Monte Carlo simulation
├── 02 - MC_MARMA_tables.R                  # Sections 5.1 & 5.3: Tables 1 and 4
├── 02 - MC_MARMA_figures.R                 # Section 5.1: Figures 2, 3, 4, and S1-S8
├── 02 - MC_MARMA_mvn_tests.R               # Section 5.1.3: Table 2 (Henze-Zirkler & Energy tests)
├── 02 - MC_MARMA_goodness_of_fit.R         # Section 5.3: Covariate-free GOF simulation & Table 4
├── 03 - MC_bootstrap_CI.R                  # Section 5.2: Parametric bootstrap CI simulation
├── 03 - MC_bootstrap_CI_table.R            # Section 5.2: Table 3
├── 03 - MC_bootstrap_CI_figures.R          # Section 5.2: Figure 5
├── 04 - MC_prediction_intervals.R          # Section 5.4: Out-of-sample bootstrap PI simulation
├── 04 - MC_prediction_intervals_figures.R  # Section 5.4: Figure 6
├── 05 - application_stepwise.R             # Section 6.2: Bidirectional/backward stepwise routine
├── 05 - application_estimation.R           # Section 6: Estimation of 36 GARMA models + SARMA
└── 05 - application_tables_figures.R       # Section 6 & Appendix B: Tables 5-7, B1-B3 & Figs. 7-11, B1-B2
```

---

## Requirements

The code requires **R (>= 4.0)** and the **[BTSR](https://github.com/tsprass/BTSR)** package (Prass & Pumi, 2025), along with the following CRAN packages:

```r
install.packages(c(
  "BTSR",
  "foreach", "doParallel", "doRNG", "matrixStats",
  "vrtest", "nortest", "MVN", "forecast", "lmtest",
  "dplyr", "tidyr", "stringr", "ggplot2", "ggpubr", "ggh4x", "kableExtra"
))
```

> **Linux note:** Installing `MVN` compiles `gsl` and `energy`, which requires the GNU Scientific Library headers (`sudo apt install libgsl-dev` on Ubuntu/Debian).

---

## Running the Code

Set the working directory to the repository root before running any script. Every parallel simulation script defines `n_cores` near the top (default `7L`); adjust it to match your machine.

### 1. Section 2 — Distribution Comparison (Figure 1)
```r
source("01 - densities_section2.R")
```
- **Output:** `figures/densities_MBK.pdf` (Figure 1).

### 2. Sections 5.1 & 5.3 — Point Estimation, Asymptotic Normality, and Goodness-of-Fit
```r
source("02 - MC_MARMA.R")                  # Point estimation MC (9 scenarios x 1000 replicas)
source("02 - MC_MARMA_goodness_of_fit.R")  # Covariate-free GOF MC (9 scenarios x 1000 replicas) + Table 4
source("02 - MC_MARMA_tables.R")           # Tables 1 and 4
source("02 - MC_MARMA_figures.R")          # Figures 2, 3, 4, and Supplementary Figures S1-S8
source("02 - MC_MARMA_mvn_tests.R")        # Table 2 (Henze-Zirkler and Energy tests)
```
- **Outputs:**
  - `results/MARMA_MC_results.csv`, `results/MARMA_MC_goodness_of_fit.csv`, `results/mvn_tests.RData`
  - `tables/table1_point_estimation.tex` (Table 1), `tables/table2_mvn.tex` (Table 2), `tables/table4_gof_tests.tex` (Table 4)
  - `figures/ref.pdf` (Figure 2), `figures/alpha05BP.pdf` & `figures/alpha1BP.pdf` (Figure 3), and pairwise joint/marginal plots `figures/*_case{1..8}.pdf` (Figure 4 and Supplementary Figures S1–S8).

### 3. Section 5.2 — Parametric Bootstrap Confidence Intervals (Table 3 & Figure 5)
```r
source("03 - MC_bootstrap_CI.R")           # 6 cases (|phi| <= 0.4) x 1000 reps x 1000 bootstrap draws
source("03 - MC_bootstrap_CI_table.R")     # Table 3
source("03 - MC_bootstrap_CI_figures.R")   # Figure 5
```
- By default `include_phi08 <- FALSE` runs the 6 scenarios reported in Table 3 and Figure 5 (`Cases 1, 3, 4, 6, 8, 9`); set `include_phi08 <- TRUE` to also include the unstable $|\phi| = 0.8$ cases (`Cases 2, 5, 7`).
- **Outputs:** `results/MARMA_Boot_IC_results.csv`, `tables/table3_bootstrap_ci.tex` (Table 3), `figures/PBCI_limits.pdf` (Figure 5).

### 4. Section 5.4 — Bootstrap Prediction Intervals (Figure 6)
```r
source("04 - MC_prediction_intervals.R")          # 4 models (alpha = 1) x 1000 reps x 500 bootstrap paths, h = 50
source("04 - MC_prediction_intervals_figures.R")  # Figure 6 (top & bottom panels)
```
- **Outputs:** `results/MARMA_pred_coverage.csv`, `results/MARMA_pred_width.csv`, `figures/pred.pdf` (Figure 6, top), `figures/pred_width.pdf` (Figure 6, bottom).

### 5. Section 6 & Appendix B — Application to U.S. Electricity Generation Data
```r
source("05 - application_estimation.R")      # Fits all 36 GARMA configurations + benchmark SARMA
source("05 - application_tables_figures.R")  # Generates all Section 6 & Appendix B tables and figures
```
- **Outputs:**
  - `results/final_models_btsr.rds`, `results/results_table.rds`, `results/sarma_model.rds`, `results/simulacao_log.txt`
  - `tables/table5_gof_best.tex` (Table 5), `tables/table6_rmse_oos.tex` (Table 6), `tables/table7_best_worst_coefs.tex` (Table 7), `tables/tableB1_stability.tex` (Table B1), `tables/tableB2_ar_roots.tex` (Table B2), `tables/tableB3_gof_all.tex` (Table B3)
  - `figures/fts.pdf`, `facf.pdf`, `fpacf.pdf`, `fsazo.pdf` (Figure 7), `figures/diagnosticPlot.pdf` (Figure 8), `figures/PlotRMSE.pdf` (Figure 9), `figures/Predictions_indiv.pdf` (Figure 10), `figures/ICPlot.pdf` (Figure 11), `figures/PlotRMSEBars.pdf` (Figure B1), `figures/metrics_plot.pdf` (Figure B2).

---

## Data Source

The dataset `data/Net_generation_United_States_all_sectors_monthly.csv` contains monthly net electricity generation (all sectors, United States, January 2001 to January 2025, $N = 289$ observations) obtained from the public domain **U.S. Energy Information Administration (EIA)** Electricity Data Browser (<https://www.eia.gov/electricity/data/browser/topic/>, retrieved 04/04/2025). The analyzed series is the monthly proportion of electricity generated by all sources other than conventional hydroelectric power ($n = 259$ in-sample observations from Jan 2001 to Jul 2022; $h = 30$ hold-out observations from Aug 2022 to Jan 2025).

---

## Reproducibility Note

The scripts in this repository were refactored and standardized for publication (including reproducible parallel random number generation via `doRNG`). The results reported in the published paper were obtained using an earlier version of the `BTSR` package (under R 4.3.1), which has since undergone updates and bug fixes. Consequently, re-running the simulations and estimation routines with newer versions of `BTSR` and dependent packages may yield numerical or diagnostic differences relative to the published tables and figures.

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
