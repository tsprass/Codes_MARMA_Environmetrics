# ==============================================================================
# Section 5.2 - Monte Carlo Simulation: Parametric Bootstrap Confidence Intervals
#
# Reproduces the parametric bootstrap confidence interval simulation behind:
#   - Table 3 (Section 5.2.1): Empirical coverage percentages of 95% intervals
#   - Figure 5 (Section 5.2.1): Boxplots of lower (L) and upper (U) CI limits
#
# Paper:
#   Pumi, G., Matsuoka, D. H., Prass, T. S., & Palm, B. G. (2026).
#   A Matsuoka-Based GARMA Model for Environmental and Energy Systems:
#   Theory, Estimation, and Applications. Environmetrics, 37, e70095.
#   https://doi.org/10.1002/env.70095
#
# Model:
#   Same MARMA(1, 1) DGP as Section 5.1.1: cloglog link, sinusoidal covariate
#   X_t = sin(pi * t / 50), beta = -0.5, burn-in = 100, n in {100, 200, 500},
#   1000 Monte Carlo replicas and 1000 parametric bootstrap draws per replica.
#   By default, only the 6 scenarios with |phi| <= 0.4 reported in Table 3 and
#   Figure 5 are simulated (Cases 1, 3, 4, 6, 8, 9). Set include_phi08 <- TRUE
#   to also run Cases 2, 5, and 7 (|phi| = 0.8), which suffer high bootstrap
#   failure rates as discussed in Section 5.2.
#
# Dependencies:
#   00 - functions.R, BTSR, foreach, doParallel, doRNG, matrixStats
#
# Output:
#   results/MARMA_Boot_IC_results.csv
# ==============================================================================

library(BTSR)
library(foreach)
library(doParallel)
library(doRNG)
library(matrixStats)

source("00 - functions.R")

# ------------------------------------------------------------------------------
# Global simulation settings
# ------------------------------------------------------------------------------

n_rep         <- 1000L
n_boot        <- 1000L
burn          <- 100L
beta          <- -0.5
n_max         <- 500L
ns            <- c(100L, 200L, 500L)
max_tries     <- 50L
alpha_level   <- 0.05
control       <- list(method = "L-BFGS-B", maxit = 10000L)
seed          <- 1234L
n_cores       <- 7L    # Number of CPU cores for parallel execution (or max(1L, parallel::detectCores() - 1L))
# Optional CLI override: Rscript "03 - MC_bootstrap_CI.R" [n_cores]
args <- commandArgs(trailingOnly = TRUE)
if (length(args) >= 1L && nzchar(args[1L])) {
  n_cores <- max(1L, min(as.integer(args[1L]), parallel::detectCores()))
}
include_phi08 <- FALSE # TRUE includes Cases 2, 5, 7 (|phi| = 0.8)

# All 9 parameter configurations (preserving Case IDs 1 to 9 from Table 1 / Fig. 5).
# Case 5 (alpha = 0.5, phi = 0.8, theta = -0.2) uses a slightly looser boundary
# threshold (1 - 1e-10) because realizations frequently approach 1.
scenarios_all <- data.frame(
  case      = 1:9,
  alpha     = c(0.5,  0.5,  0.5,  0.5,  0.5,  1.0,  1.0,  1.0,  1.0),
  phi       = c(0.2, -0.8, -0.4,  0.4,  0.8,  0.2, -0.8, -0.4,  0.4),
  theta     = c(-0.4, 0.2, -0.2,  0.2, -0.2, -0.4,  0.2, -0.2,  0.2),
  threshold = c(rep(1 - 1e-15, 4), 1 - 1e-10, rep(1 - 1e-15, 4))
)

scenarios <- if (include_phi08) {
  scenarios_all
} else {
  scenarios_all[abs(scenarios_all$phi) <= 0.4, , drop = FALSE]
}

xr   <- sin((1:(n_max + burn)) * pi / 50)
covs <- xr[-(1:burn)]

# ------------------------------------------------------------------------------
# Helper: construct parametric bootstrap 100(1 - alpha_level)% CIs for one replica
# ------------------------------------------------------------------------------

ic_create <- function(fits, xr, ptrue, r, case_id, ns, n_boot, burn,
                      max_tries, alpha_level, control, thr) {
  covs_local <- xr[-(1:burn)]
  par_names  <- c("alpha", "beta", "phi", "theta")
  res_list   <- vector("list", length(ns))

  for (s in seq_along(ns)) {
    n_cur <- ns[s]
    coefs <- as.numeric(coef(fits[[s]]))

    boot_est <- matrix(NA_real_, nrow = n_boot, ncol = 4L)
    failed   <- FALSE

    # Generate n_boot parametric bootstrap samples from the fitted PMLE (coefs)
    # and refit MARMA(1, 1) to each. A fail-safe halts after max_tries = 50
    # consecutive degenerate/failed draws, recording NA for this (replica, n).
    for (j in seq_len(n_boot)) {
      flag <- TRUE
      ntry <- 1L
      while (flag && ntry <= max_tries) {
        y_b <- btsr.sim(
          model = "MARMA",
          n = n_cur,
          burn = burn,
          xreg = xr[1:(n_cur + burn)],
          linkg = "cloglog",
          coefs = list(
            alpha = coefs[1],
            beta  = coefs[2],
            phi   = coefs[3],
            theta = coefs[4]
          )
        )
        flag <- test.ts(y_b, threshold = thr)
        ntry <- ntry + 1L

        if (!flag) {
          fit_b <- try(
            btsr.fit(
              yt = y_b,
              model = "MARMA",
              xreg = covs_local[1:n_cur],
              control = control,
              linkg = "cloglog",
              p = 1,
              q = 1,
              report = FALSE
            ),
            silent = TRUE
          )
          if (inherits(fit_b, "try-error")) {
            flag <- TRUE
          } else {
            boot_est[j, ] <- as.numeric(coef(fit_b))
          }
        }
      }

      if (flag) {
        failed <- TRUE
        break
      }
    }

    if (failed) {
      res_list[[s]] <- data.frame(
        n       = n_cur,
        rep     = r,
        case    = case_id,
        par     = par_names,
        true    = ptrue,
        est     = coefs,
        lower   = NA_real_,
        upper   = NA_real_,
        covered = NA_integer_,
        stringsAsFactors = FALSE
      )
    } else {
      ci_lower <- as.numeric(matrixStats::colQuantiles(boot_est, probs = alpha_level / 2, na.rm = TRUE))
      ci_upper <- as.numeric(matrixStats::colQuantiles(boot_est, probs = 1 - alpha_level / 2, na.rm = TRUE))
      res_list[[s]] <- data.frame(
        n       = n_cur,
        rep     = r,
        case    = case_id,
        par     = par_names,
        true    = ptrue,
        est     = coefs,
        lower   = ci_lower,
        upper   = ci_upper,
        covered = as.integer(ptrue > ci_lower & ptrue < ci_upper),
        stringsAsFactors = FALSE
      )
    }
  }

  do.call(rbind, res_list)
}

# ------------------------------------------------------------------------------
# Run Monte Carlo simulation in parallel (reproducible via doRNG)
# ------------------------------------------------------------------------------

dir.create("results", showWarnings = FALSE, recursive = TRUE)
out_file <- file.path("results", "MARMA_Boot_IC_results.csv")
if (file.exists(out_file)) file.remove(out_file)

cl <- parallel::makeCluster(n_cores)
doParallel::registerDoParallel(cl)
parallel::clusterExport(
  cl,
  varlist = c("test.ts", "ic_create")
)

cat(sprintf(
  "Starting MARMA(1,1) parametric bootstrap CI simulation (%d cases x %d reps x %d boot) on %d cores...\n",
  nrow(scenarios), n_rep, n_boot, n_cores
))

tryCatch({
  for (idx in seq_len(nrow(scenarios))) {
    case_id <- scenarios$case[idx]
    alpha   <- scenarios$alpha[idx]
    phi     <- scenarios$phi[idx]
    theta   <- scenarios$theta[idx]
    thr     <- scenarios$threshold[idx]

    t0 <- Sys.time()
    cat(sprintf(
      "\n[Case %d (%d/%d)] alpha = %.1f, beta = %.1f, phi = %.1f, theta = %.1f ... ",
      case_id, idx, nrow(scenarios), alpha, beta, phi, theta
    ))

    out <- foreach(
      i = 1:n_rep,
      .combine = rbind,
      .packages = c("BTSR", "matrixStats"),
      .inorder = FALSE,
      .options.RNG = seed + case_id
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
          for (s in seq_along(ns)) {
            n_cur <- ns[s]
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
            fits[[s]] <- fit_try
          }
        }
      }

      ic_create(
        fits        = fits,
        xr          = xr,
        ptrue       = c(alpha, beta, phi, theta),
        r           = i,
        case_id     = case_id,
        ns          = ns,
        n_boot      = n_boot,
        burn        = burn,
        max_tries   = max_tries,
        alpha_level = alpha_level,
        control     = control,
        thr         = thr
      )
    }

    elapsed <- as.numeric(difftime(Sys.time(), t0, units = "mins"))
    n_fail  <- sum(is.na(out$covered)) / 4L
    cat(sprintf("done in %.2f min (failed replica-n fits: %d).\n", elapsed, n_fail))

    write.table(
      out,
      file = out_file,
      append = (idx > 1L),
      sep = ",",
      row.names = FALSE,
      col.names = (idx == 1L)
    )
  }
}, finally = {
  parallel::stopCluster(cl)
})

cat(sprintf("\nAll %d cases completed. Results saved to: %s\n", nrow(scenarios), out_file))
