# ==============================================================================
# Section 5.1 - Monte Carlo Simulation: Point Estimation
#
# Reproduces the Monte Carlo simulations behind:
#   - Table 1 & Figure 3 (Section 5.1.2: point estimation across 9 scenarios)
#   - Figure 4 & Figures S1-S8 (Section 5.1.3: joint & marginal behavior)
#   - Table 2 (Section 5.1.3: bivariate normality tests)
#
# Paper:
#   Pumi, G., Matsuoka, D. H., Prass, T. S., & Palm, B. G. (2026).
#   A Matsuoka-Based GARMA Model for Environmental and Energy Systems:
#   Theory, Estimation, and Applications. Environmetrics, 37, e70095.
#   https://doi.org/10.1002/env.70095
#
# Model:
#   MARMA(1, 1) with cloglog link, sinusoidal covariate X_t = sin(pi * t / 50),
#   beta = -0.5, burn-in = 100, sample sizes n in {100, 200, 500}, 1000 replicas
#   across all 9 parameter configurations in Table 1 / Figure 3.
#
# Dependencies:
#   00 - functions.R, BTSR, foreach, doParallel, doRNG
#
# Output:
#   results/MARMA_MC_results.csv
# ==============================================================================

library(BTSR)
library(foreach)
library(doParallel)
library(doRNG)

source("00 - functions.R")

# ------------------------------------------------------------------------------
# Global simulation settings
# ------------------------------------------------------------------------------

n_rep   <- 1000L
burn    <- 100L
beta    <- -0.5
n_max   <- 500L
ns      <- c(100L, 200L, 500L)
control <- list(method = "L-BFGS-B", maxit = 10000L)
seed    <- 2024L
n_cores <- 7L # Number of CPU cores for parallel execution (or max(1L, parallel::detectCores() - 1L))
# Optional CLI override: Rscript "02 - MC_MARMA.R" [n_cores]
args <- commandArgs(trailingOnly = TRUE)
if (length(args) >= 1L && nzchar(args[1L])) {
  n_cores <- max(1L, min(as.integer(args[1L]), parallel::detectCores()))
}

# All 9 parameter configurations (Cases 1 to 9 in Table 1 and Figure 3)
# Case 5 (alpha = 0.5, phi = 0.8, theta = -0.2) uses a slightly looser boundary
# threshold (1 - 1e-10) because trajectories frequently approach 1.
scenarios <- data.frame(
  case      = 1:9,
  alpha     = c(0.5,  0.5,  0.5,  0.5,  0.5,  1.0,  1.0,  1.0,  1.0),
  phi       = c(0.2, -0.8, -0.4,  0.4,  0.8,  0.2, -0.8, -0.4,  0.4),
  theta     = c(-0.4, 0.2, -0.2,  0.2, -0.2, -0.4,  0.2, -0.2,  0.2),
  threshold = c(rep(1 - 1e-15, 4), 1 - 1e-10, rep(1 - 1e-15, 4))
)

# Covariate vector (note: burn = 100 is an exact multiple of the period 100,
# so covs = xr[-(1:burn)] equals sin((1:n_max) * pi / 50))
xr   <- sin((1:(n_max + burn)) * pi / 50)
covs <- xr[-(1:burn)]

# ------------------------------------------------------------------------------
# Helper: extract point estimates for n in {100, 200, 500} on a fitted replica
# ------------------------------------------------------------------------------

evaluate_replica <- function(fits, alpha, beta, phi, theta) {
  ret <- vector("list", length(ns))
  for (idx in seq_along(ns)) {
    n_cur   <- ns[idx]
    fit_cur <- fits[[idx]]
    coefs   <- as.numeric(fit_cur$coefficients)
    ret[[idx]] <- c(
      n      = n_cur,
      alpha0 = alpha,
      beta0  = beta,
      phi0   = phi,
      theta0 = theta,
      alpha  = coefs[1],
      beta   = coefs[2],
      phi    = coefs[3],
      theta  = coefs[4]
    )
  }
  do.call(rbind, ret)
}

# ------------------------------------------------------------------------------
# Run Monte Carlo simulation in parallel (reproducible via doRNG)
# ------------------------------------------------------------------------------

dir.create("results", showWarnings = FALSE, recursive = TRUE)
out_file <- file.path("results", "MARMA_MC_results.csv")
if (file.exists(out_file)) file.remove(out_file)

cl <- parallel::makeCluster(n_cores)
doParallel::registerDoParallel(cl)
parallel::clusterExport(
  cl,
  varlist = c("test.ts", "evaluate_replica")
)

cat(sprintf(
  "Starting MARMA(1,1) Monte Carlo simulation (%d scenarios x %d replicas) on %d cores...\n",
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
      "\n[Case %d/%d] alpha = %.1f, beta = %.1f, phi = %.1f, theta = %.1f ... ",
      k, nrow(scenarios), alpha, beta, phi, theta
    ))

    out <- foreach(
      i = 1:n_rep,
      .combine = rbind,
      .packages = c("BTSR"),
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
          xreg = xr,
          coefs = list(alpha = alpha, phi = phi, theta = theta, beta = beta),
          linkg = "cloglog"
        )
        flag <- test.ts(y, threshold = thr)

        if (!flag) {
          # Fit all three sample sizes (100, 200, 500) safely; resample if any fails
          for (idx in seq_along(ns)) {
            n_cur <- ns[idx]
            fit_try <- try(
              btsr.fit(
                yt = y[1:n_cur],
                model = "MARMA",
                xreg = covs[1:n_cur],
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

      evaluate_replica(fits, alpha, beta, phi, theta)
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
