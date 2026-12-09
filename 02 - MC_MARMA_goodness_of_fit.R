# ==============================================================================
# Section 5.3 - Monte Carlo Simulation: Goodness-of-Fit Tests (Without Covariates)
#
# Simulates the covariate-free MARMA(1, 1) DGP described in Section 5.3.1 of:
#   Pumi, G., Matsuoka, D. H., Prass, T. S., & Palm, B. G. (2026).
#   A Matsuoka-Based GARMA Model for Environmental and Energy Systems:
#   Theory, Estimation, and Applications. Environmetrics, 37, e70095.
#   https://doi.org/10.1002/env.70095
#
# Model:
#   eta_t = g(mu_t) = alpha + phi * g(Y_{t-1}) + theta * r_{t-1}
#   with cloglog link, burn-in = 100, sample sizes n in {100, 200, 500},
#   1000 replicas across all 9 parameter configurations in Table 4.
#
# Tests (evaluated at 5% significance level):
#   - WB  : Wild bootstrap automatic variance ratio test (vrtest, 500 Mammen reps)
#   - AD  : Anderson-Darling test on quantile residuals (nortest)
#   - CvM : Cramer-von Mises test on quantile residuals (nortest)
#   - KS  : Lilliefors (Kolmogorov-Smirnov) test on quantile residuals (nortest)
#   - SF  : Shapiro-Francia test on quantile residuals (nortest)
#
# Dependencies:
#   00 - functions.R, BTSR, foreach, doParallel, doRNG, vrtest, nortest
#
# Outputs:
#   results/MARMA_MC_goodness_of_fit.csv
#   tables/table4_gof_tests.tex
# ==============================================================================

library(BTSR)
library(foreach)
library(doParallel)
library(doRNG)
library(vrtest)
library(nortest)

source("00 - functions.R")

# ------------------------------------------------------------------------------
# Global simulation settings
# ------------------------------------------------------------------------------

n_rep   <- 1000L
burn    <- 100L
n_max   <- 500L
ns      <- c(100L, 200L, 500L)
control <- list(method = "L-BFGS-B", maxit = 10000L)
seed    <- 2024L
n_cores <- 7L # Number of CPU cores for parallel execution (or max(1L, parallel::detectCores() - 1L))
# Optional CLI override: Rscript "02 - MC_MARMA_goodness_of_fit.R" [n_cores]
args <- commandArgs(trailingOnly = TRUE)
if (length(args) >= 1L && nzchar(args[1L])) {
  n_cores <- max(1L, min(as.integer(args[1L]), parallel::detectCores()))
}

# All 9 parameter configurations in Table 4
# Case 5 (alpha = 0.5, phi = 0.8, theta = -0.2) uses threshold = 1 - 1e-10
scenarios <- data.frame(
  case      = 1:9,
  alpha     = c(0.5,  0.5,  0.5,  0.5,  0.5,  1.0,  1.0,  1.0,  1.0),
  phi       = c(0.2, -0.8, -0.4,  0.4,  0.8,  0.2, -0.8, -0.4,  0.4),
  theta     = c(-0.4, 0.2, -0.2,  0.2, -0.2, -0.4,  0.2, -0.2,  0.2),
  threshold = c(rep(1 - 1e-15, 4), 1 - 1e-10, rep(1 - 1e-15, 4))
)

# ------------------------------------------------------------------------------
# Helper: evaluate goodness-of-fit tests for n in {100, 200, 500}
# ------------------------------------------------------------------------------

evaluate_gof_replica <- function(fits, yt, alpha, phi, theta) {
  ret <- vector("list", length(ns))
  for (idx in seq_along(ns)) {
    n_cur   <- ns[idx]
    fit_cur <- fits[[idx]]
    y_cur   <- yt[1:n_cur]

    nt_q <- q.res(y_cur, fit_cur$fitted.values)
    nt_md <- .safe_pval(
      vrtest::AutoBoot.test(
        fit_cur$residuals,
        nboot = 500,
        wild = "Mammen",
        prob = c(0.025, 0.975)
      )$pval
    )

    coefs <- as.numeric(fit_cur$coefficients)
    ret[[idx]] <- c(
      n      = n_cur,
      alpha0 = alpha,
      phi0   = phi,
      theta0 = theta,
      alpha  = coefs[1],
      phi    = coefs[2],
      theta  = coefs[3],
      nt_q,
      MDt    = nt_md
    )
  }
  do.call(rbind, ret)
}

# ------------------------------------------------------------------------------
# Run Monte Carlo simulation in parallel (reproducible via doRNG)
# ------------------------------------------------------------------------------

dir.create("results", showWarnings = FALSE, recursive = TRUE)
out_file <- file.path("results", "MARMA_MC_goodness_of_fit.csv")
if (file.exists(out_file)) file.remove(out_file)

cl <- parallel::makeCluster(n_cores)
doParallel::registerDoParallel(cl)
parallel::clusterExport(
  cl,
  varlist = c(".safe_pval", "pmatsu", "res_quant", "q.res", "test.ts", "evaluate_gof_replica")
)

cat(sprintf(
  "Starting covariate-free MARMA(1,1) GOF simulation (%d scenarios x %d replicas) on %d cores...\n",
  nrow(scenarios), n_rep, n_cores
))

tryCatch({
  for (k in seq_len(nrow(scenarios))) {
    alpha <- scenarios$alpha[k]
    phi   <- scenarios$phi[k]
    theta <- scenarios$theta[k]
    thr   <- scenarios$threshold[k]

    t0 <- Sys.time()
    cat(sprintf(
      "\n[Case %d/%d] alpha = %.1f, phi = %.1f, theta = %.1f ... ",
      k, nrow(scenarios), alpha, phi, theta
    ))

    out <- foreach(
      i = 1:n_rep,
      .combine = rbind,
      .packages = c("BTSR", "vrtest", "nortest"),
      .inorder = FALSE,
      .options.RNG = seed + k
    ) %dorng% {
      flag <- TRUE
      fits <- vector("list", length(ns))

      while (flag) {
        y <- btsr.sim(
          model = "MARMA",
          n = n_max,
          burn = burn,
          coefs = list(alpha = alpha, phi = phi, theta = theta),
          linkg = "cloglog"
        )
        flag <- test.ts(y, threshold = thr)

        if (!flag) {
          for (idx in seq_along(ns)) {
            n_cur <- ns[idx]
            fit_try <- try(
              btsr.fit(
                yt = y[1:n_cur],
                model = "MARMA",
                control = control,
                linkg = "cloglog",
                p = 1,
                q = 1,
                report = FALSE
              ),
              silent = TRUE
            )
            if (inherits(fit_try, "try-error")) {
              flag <- TRUE
              break
            }
            fits[[idx]] <- fit_try
          }
        }
      }

      evaluate_gof_replica(fits, y, alpha, phi, theta)
    }

    write.table(
      out,
      file = out_file,
      append = (k > 1L),
      sep = ",",
      row.names = FALSE,
      col.names = (k == 1L)
    )

    elapsed <- as.numeric(difftime(Sys.time(), t0, units = "mins"))
    cat(sprintf("done in %.2f min.\n", elapsed))
  }
}, finally = {
  parallel::stopCluster(cl)
})

cat(sprintf("\nAll %d scenarios completed. Results saved to: %s\n", nrow(scenarios), out_file))

# ------------------------------------------------------------------------------
# Print rejection-rate summary (5% level) and generate LaTeX Table 4
# ------------------------------------------------------------------------------

res_gof <- read.csv(out_file, header = TRUE, check.names = FALSE)
cat("\n=== Rejection rates at 5% level (without covariates) ===\n")
cat("alpha   phi  theta    n |   WB   AD  CvM   KS   SF\n")
for (k in seq_len(nrow(scenarios))) {
  a0 <- scenarios$alpha[k]
  p0 <- scenarios$phi[k]
  t0 <- scenarios$theta[k]
  for (n_cur in ns) {
    sub <- res_gof[res_gof$n == n_cur & res_gof$alpha0 == a0 &
                   res_gof$phi0 == p0 & res_gof$theta0 == t0,
                   c("MDt", "ADq", "CVMq", "lq", "SFq")]
    rates <- sapply(sub, function(v) mean(v < 0.05, na.rm = TRUE))
    cat(sprintf(
      "  %.1f  %4.1f  %5.1f  %3d | %.2f %.2f %.2f %.2f %.2f\n",
      a0, p0, t0, n_cur, rates[1], rates[2], rates[3], rates[4], rates[5]
    ))
  }
}

prep_table4 <- function(df, n0, alpha0, phi0, theta0, level = 0.05) {
  lat <- df[df$n == n0 & df$alpha0 == alpha0 &
            df$phi0 == phi0 & df$theta0 == theta0,
            c("MDt", "ADq", "CVMq", "lq", "SFq"), drop = FALSE]
  if (nrow(lat) == 0L) return(rep(NA_real_, 5L))
  sapply(lat, function(v) {
    n_valid <- sum(!is.na(v))
    if (n_valid > 0L) sum(v < level, na.rm = TRUE) / n_valid else NA_real_
  })
}

pairs_tab4 <- data.frame(
  phi   = c(0.2, -0.8, -0.4,  0.4,  0.8),
  theta = c(-0.4, 0.2, -0.2,  0.2, -0.2)
)

dir.create("tables", showWarnings = FALSE, recursive = TRUE)
tab4_file <- file.path("tables", "table4_gof_tests.tex")
sink(tab4_file)
cat(paste0(
  "\\hline\n",
  "\\multirow{2}{*}{$n$} & \\multirow[c]{2}{*}{$(\\phi,\\theta)$} & ",
  "\\multicolumn{5}{c||}{$\\alpha = 0.5$} & \\multicolumn{5}{c}{$\\alpha = 1$} \\\\\n",
  "\\cline{3-12}\n",
  " & & WB & AD & CvM & KS & SF & WB & AD & CvM & KS & SF \\\\\n",
  "\\hline\n"
))

for (i in seq_len(nrow(pairs_tab4))) {
  p0 <- pairs_tab4$phi[i]
  t0 <- pairs_tab4$theta[i]

  for (n_cur in ns) {
    r_half <- prep_table4(res_gof, n_cur, 0.5, p0, t0, level = 0.05)
    r_one  <- prep_table4(res_gof, n_cur, 1.0, p0, t0, level = 0.05)

    if (n_cur == 100L) {
      cat(paste0(
        n_cur, " & \\multirow[c]{3}{1.5cm}{\\begin{tabular}{l}\n",
        "$\\phi = ", p0, "$ \\\\ $\\theta = ", t0, "$ \\\\\n",
        "\\end{tabular}} & "
      ))
    } else {
      cat(paste0(n_cur, " &  & "))
    }

    a <- sprintf("%.2f", r_half)
    b <- ifelse(is.na(r_one), "---", sprintf("%.2f", r_one))

    cat(paste(c(a, b), collapse = " & "), " \\\\\n", sep = "")
  }
  cat("\\hline\n")
}
sink()

cat("\nTable 4 saved to:", tab4_file, "\n")
