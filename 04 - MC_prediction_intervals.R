# ==============================================================================
# Section 5.4 - Monte Carlo Simulation: Bootstrap Prediction Intervals
#
# Reproduces the out-of-sample bootstrap prediction interval simulation behind:
#   - Figure 6 (Section 5.4.2): Empirical coverage (top) and average width
#     (bottom) across forecasting horizons h = 1, ..., 50, sample sizes
#     n in {100, 200, 500}, and nominal levels delta in {0.01, 0.05, 0.10}.
#
# Paper:
#   Pumi, G., Matsuoka, D. H., Prass, T. S., & Palm, B. G. (2026).
#   A Matsuoka-Based GARMA Model for Environmental and Energy Systems:
#   Theory, Estimation, and Applications. Environmetrics, 37, e70095.
#   https://doi.org/10.1002/env.70095
#
# Model:
#   Covariate-free MARMA(1, 1) with cloglog link, alpha = 1, burn-in = 100,
#   1000 Monte Carlo replicas, m = 500 bootstrap paths per replica, h = 50:
#     Model 1: phi = -0.8, theta =  0.2
#     Model 2: phi = -0.4, theta = -0.2
#     Model 3: phi =  0.2, theta = -0.4
#     Model 4: phi =  0.4, theta =  0.2
#
# Dependencies:
#   00 - functions.R, BTSR, foreach, doParallel, doRNG
#
# Outputs:
#   results/MARMA_pred_coverage.csv
#   results/MARMA_pred_width.csv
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
n_boot  <- 500L
n_pred  <- 50L
burn    <- 100L
n_max   <- 500L
ns      <- c(100L, 200L, 500L)
levels  <- c(0.01, 0.05, 0.10)
control <- list(method = "L-BFGS-B", maxit = 10000L)
seed    <- 2024L
n_cores <- 7L # Number of CPU cores for parallel execution (or max(1L, parallel::detectCores() - 1L))
# Optional CLI override: Rscript "04 - MC_prediction_intervals.R" [n_cores]
args <- commandArgs(trailingOnly = TRUE)
if (length(args) >= 1L && nzchar(args[1L])) {
  n_cores <- max(1L, min(as.integer(args[1L]), parallel::detectCores()))
}

scenarios <- data.frame(
  model = c("Model 1", "Model 2", "Model 3", "Model 4"),
  alpha = c(1.0,  1.0,  1.0, 1.0),
  phi   = c(-0.8, -0.4, 0.2, 0.4),
  theta = c(0.2,  -0.2, -0.4, 0.2),
  stringsAsFactors = FALSE
)

# ------------------------------------------------------------------------------
# Helper: vectorized h-step-ahead bootstrap paths for MARMA(1, 1) with cloglog
# ------------------------------------------------------------------------------
# Implements the exact recursive scheme of Section 4.3 (Eq. 8):
#   eta_t = alpha_hat + phi_hat * g(Y_{t-1}) + theta_hat * r_{t-1},
#   mu_t  = 1 - exp(-exp(eta_t)),
#   Y_t   ~ Matsuoka(mu_t),  r_t = g(Y_t) - eta_t,
# vectorized simultaneously across all n_boot bootstrap paths.

sim_pred_paths <- function(fit_obj, n_boot, n_pred, eps = 1e-7) {
  cf        <- as.numeric(stats::coef(fit_obj))
  a_hat     <- cf[1]
  phi_hat   <- cf[2]
  theta_hat <- cf[3]

  n_fit    <- fit_obj$n
  gy_prev  <- rep(as.numeric(fit_obj$gyt[n_fit]), n_boot)
  err_prev <- rep(as.numeric(fit_obj$error[n_fit]), n_boot)

  boot_mat <- matrix(NA_real_, nrow = n_boot, ncol = n_pred)

  # Bounds on eta so mu = 1 - exp(-exp(eta)) stays strictly inside [eps, 1 - eps]
  eta_lo <- log(-log(1 - eps))
  eta_hi <- log(-log(eps))

  for (step in seq_len(n_pred)) {
    eta <- a_hat + phi_hat * gy_prev + theta_hat * err_prev
    eta[!is.finite(eta)] <- 0
    eta <- pmin(pmax(eta, eta_lo), eta_hi)

    mu    <- 1 - exp(-exp(eta))
    y_sim <- rmatsu(n_boot, mu)
    y_sim[!is.finite(y_sim)] <- mu[!is.finite(y_sim)]
    y_sim <- pmin(pmax(y_sim, eps), 1 - eps)

    boot_mat[, step] <- y_sim

    gy_prev  <- log(-log(1 - y_sim))
    err_prev <- gy_prev - eta
  }

  boot_mat
}

# ------------------------------------------------------------------------------
# Helper: evaluate coverage and interval width for one replica across all ns
# ------------------------------------------------------------------------------

evaluate_pred_replica <- function(fits, y_ini, rep_id, model_name, alpha, phi, theta,
                                  ns, n_boot, n_pred, levels) {
  h_cols <- paste0("h", seq_len(n_pred))
  n_rows <- length(ns) * length(levels)

  cov_list <- vector("list", n_rows)
  wid_list <- vector("list", n_rows)
  row_idx  <- 0L

  probs_lo <- levels / 2
  probs_hi <- 1 - levels / 2

  for (s in seq_along(ns)) {
    n_cur    <- ns[s]
    fit_cur  <- fits[[s]]
    y_future <- y_ini[(n_cur + 1L):(n_cur + n_pred)]

    boot_mat <- sim_pred_paths(fit_cur, n_boot = n_boot, n_pred = n_pred)
    q_all    <- apply(boot_mat, 2L, stats::quantile, probs = c(probs_lo, probs_hi), names = FALSE)

    for (d_idx in seq_along(levels)) {
      row_idx <- row_idx + 1L
      lo <- q_all[d_idx, ]
      hi <- q_all[length(levels) + d_idx, ]

      cov_vec <- as.integer(y_future > lo & y_future < hi)
      wid_vec <- hi - lo

      meta <- data.frame(
        model = model_name,
        n     = n_cur,
        alpha = alpha,
        phi   = phi,
        theta = theta,
        delta = levels[d_idx],
        rep   = rep_id,
        stringsAsFactors = FALSE
      )

      cov_list[[row_idx]] <- cbind(meta, as.data.frame(as.list(stats::setNames(cov_vec, h_cols))))
      wid_list[[row_idx]] <- cbind(meta, as.data.frame(as.list(stats::setNames(wid_vec, h_cols))))
    }
  }

  list(
    coverage = do.call(rbind, cov_list),
    width    = do.call(rbind, wid_list)
  )
}

# ------------------------------------------------------------------------------
# Run Monte Carlo simulation in parallel (reproducible via doRNG)
# ------------------------------------------------------------------------------

dir.create("results", showWarnings = FALSE, recursive = TRUE)
cov_file <- file.path("results", "MARMA_pred_coverage.csv")
wid_file <- file.path("results", "MARMA_pred_width.csv")
if (file.exists(cov_file)) file.remove(cov_file)
if (file.exists(wid_file)) file.remove(wid_file)

cl <- parallel::makeCluster(n_cores)
doParallel::registerDoParallel(cl)
parallel::clusterExport(
  cl,
  varlist = c("test.ts", "rmatsu", "sim_pred_paths", "evaluate_pred_replica")
)

cat(sprintf(
  "Starting MARMA(1,1) prediction interval simulation (%d models x %d reps x %d boot, h = %d) on %d cores...\n",
  nrow(scenarios), n_rep, n_boot, n_pred, n_cores
))

tryCatch({
  for (k in seq_len(nrow(scenarios))) {
    model_name <- scenarios$model[k]
    alpha      <- scenarios$alpha[k]
    phi        <- scenarios$phi[k]
    theta      <- scenarios$theta[k]

    t0 <- Sys.time()
    cat(sprintf(
      "\n[%s (%d/%d)] alpha = %.1f, phi = %.1f, theta = %.1f ... ",
      model_name, k, nrow(scenarios), alpha, phi, theta
    ))

    res_list <- foreach(
      i = 1:n_rep,
      .packages = c("BTSR"),
      .inorder = FALSE,
      .options.RNG = seed + k
    ) %dorng% {
      flag <- TRUE
      fits <- vector("list", length(ns))

      while (flag) {
        y_ini <- btsr.sim(
          model = "MARMA",
          n = n_max + n_pred,
          burn = burn,
          coefs = list(alpha = alpha, phi = phi, theta = theta),
          linkg = "cloglog"
        )
        flag <- test.ts(y_ini)

        if (!flag) {
          for (s in seq_along(ns)) {
            n_cur <- ns[s]
            fit_try <- try(
              btsr.fit(
                yt = y_ini[1:n_cur],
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
            fits[[s]] <- fit_try
          }
        }
      }

      evaluate_pred_replica(
        fits       = fits,
        y_ini      = y_ini,
        rep_id     = i,
        model_name = model_name,
        alpha      = alpha,
        phi        = phi,
        theta      = theta,
        ns         = ns,
        n_boot     = n_boot,
        n_pred     = n_pred,
        levels     = levels
      )
    }

    cov_df <- do.call(rbind, lapply(res_list, `[[`, "coverage"))
    wid_df <- do.call(rbind, lapply(res_list, `[[`, "width"))

    write.table(
      cov_df,
      file = cov_file,
      append = (k > 1L),
      sep = ",",
      row.names = FALSE,
      col.names = (k == 1L)
    )
    write.table(
      wid_df,
      file = wid_file,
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

cat(sprintf(
  "\nAll %d models completed.\nResults saved to:\n  - %s\n  - %s\n",
  nrow(scenarios), cov_file, wid_file
))
