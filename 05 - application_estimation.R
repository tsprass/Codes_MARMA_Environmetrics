# ==============================================================================
# Section 6.2 - Real Data Application: Stepwise Estimation & Model Diagnostics
#
# Fits all 36 GARMA configurations (MARMA, KARMA, BARMA x {logit, loglog,
# cloglog} x {L-BFGS-B, Nelder-Mead} x {with, without} harmonic regressors)
# using bidirectional stepwise selection, plus the logit-transformed SARMA
# benchmark model, on the monthly U.S. non-hydroelectric electricity generation
# share (EIA, Jan 2001 - Jan 2025; n = 259 in-sample, h = 30 hold-out).
#
# Paper:
#   Pumi, G., Matsuoka, D. H., Prass, T. S., & Palm, B. G. (2026).
#   A Matsuoka-Based GARMA Model for Environmental and Energy Systems:
#   Theory, Estimation, and Applications. Environmetrics, 37, e70095.
#   https://doi.org/10.1002/env.70095
#
# Dependencies:
#   00 - functions.R, 05 - application_stepwise.R, BTSR, nortest, vrtest, forecast, lmtest
#
# Input:
#   data/Net_generation_United_States_all_sectors_monthly.csv
#
# Outputs:
#   results/simulacao_log.txt
#   results/final_models_btsr.rds
#   results/results_table.rds
#   results/sarma_model.rds
# ==============================================================================

library(BTSR)
library(nortest)
library(vrtest)
library(forecast)
library(lmtest)

source("00 - functions.R")
source("05 - application_stepwise.R")

# ------------------------------------------------------------------------------
# Load EIA dataset (retrieved 04/04/2025 from U.S. Energy Information Admin.)
# ------------------------------------------------------------------------------

data_file <- file.path("data", "Net_generation_United_States_all_sectors_monthly.csv")
if (!file.exists(data_file)) {
  stop("Data file not found: ", data_file)
}

comp  <- read.table(data_file, sep = ",", header = TRUE)
dados <- comp[nrow(comp):1, ]

# yc = complete series (Jan 2001 - Jan 2025, N = 289)
# y  = training sample (Jan 2001 - Jul 2022, n = 259)
# ym = hold-out sample (Aug 2022 - Jan 2025, h = 30)
yc <- 1 - dados$hydroelectric / dados$all_fuels
h  <- 30L
N  <- length(yc)
n  <- N - h
y  <- yc[1:n]
ym <- yc[(n + 1L):N]

# Deterministic harmonic regressors (annual seasonality)
xreg.full <- cbind(sin(2 * pi * seq_len(N) / 12), cos(2 * pi * seq_len(N) / 12))
xreg      <- xreg.full[1:n, , drop = FALSE]
newdata   <- xreg.full[(n + 1L):N, , drop = FALSE]

# ------------------------------------------------------------------------------
# Stepwise selection settings (36 GARMA configurations)
# ------------------------------------------------------------------------------

algs   <- c("L-BFGS-B", "Nelder-Mead")
models <- c("MARMA", "KARMA", "BARMA")
links  <- c("logit", "loglog", "cloglog")

pmax        <- 12L
qmax        <- 12L
alpha.enter <- 0.10 # p-value threshold to re-enter a predictor
alpha.exit  <- 0.11 # p-value threshold to remove a predictor
fail.report <- TRUE

dir.create("results", showWarnings = FALSE, recursive = TRUE)
log_path <- file.path("results", "simulacao_log.txt")

# ------------------------------------------------------------------------------
# Run bidirectional stepwise selection for all 36 GARMA models
# ------------------------------------------------------------------------------

savemodel <- list()
log_file  <- file(log_path, open = "wt")
sink(log_file, type = "output", split = TRUE)
sink(log_file, type = "message")

tryCatch({
  cfg_idx <- 0L
  for (model in models) {
    for (link in links) {
      for (alg in algs) {
        for (nr in c(TRUE, FALSE)) {
          cfg_idx <- cfg_idx + 1L
          xx   <- if (nr) xreg else NULL
          xstt <- if (nr) c(0, 0) else NULL

          cat(sprintf(
            "\n========== [%d/36] %s | %s | %s | Reg: %s ==========\n",
            cfg_idx, model, link, alg, ifelse(nr, "Yes", "No")
          ))

          best <- stepwise.btsr(
            yt = y,
            model = model,
            nreg = if (nr) 2L else 0L,
            xreg = xx,
            control = list(method = alg, maxit = 1200),
            linkg = link,
            p = pmax,
            q = qmax,
            xreg.start = xstt,
            direction = "backward",
            alpha.enter = alpha.enter,
            alpha.exit = alpha.exit,
            step.report = TRUE,
            fail.report = fail.report,
            info = TRUE,
            extra = FALSE,
            report = FALSE,
            full.report = FALSE
          )

          key <- paste0(model, "_", link, "_", alg, "_", as.integer(nr))
          savemodel[[key]] <- best

          sm <- summary(best, full.report = TRUE)
          print(sm)
        }
      }
    }
  }
}, finally = {
  sink(type = "message")
  sink(type = "output")
  close(log_file)
})

# ------------------------------------------------------------------------------
# Compute diagnostics, in-sample and out-of-sample metrics for all 36 models
# ------------------------------------------------------------------------------

pdist_map <- list(
  MARMA = pmatsu,
  KARMA = pkuma,
  BARMA = pbeta_mu
)

results_list <- vector("list", length(savemodel))
res_idx <- 0L

for (model in models) {
  for (link in links) {
    for (alg in algs) {
      for (nr in c(TRUE, FALSE)) {
        res_idx <- res_idx + 1L
        key  <- paste0(model, "_", link, "_", alg, "_", as.integer(nr))
        best <- savemodel[[key]]
        sm   <- summary(best, full.report = FALSE)

        resu <- data.frame(
          key     = key,
          link    = link,
          modelo  = model,
          p       = best$configs$order[1, "p"],
          q       = best$configs$order[1, "q"],
          nreg    = length(grep("beta", rownames(sm$coefficients))),
          reg     = ifelse(nr, "with regressors", "no regressors"),
          npar    = sum(best$configs$npar),
          pval    = max(sm$coefficients[, 4]),
          loglik  = sm$loglik,
          AIC     = sm$aic,
          BIC     = sm$bic,
          HQC     = sm$hqc,
          method1 = alg,
          method  = best$control$method,
          neval   = best$counts,
          conv    = best$convergence,
          stringsAsFactors = FALSE
        )

        # Remove potential initialization outlier at t = 1
        resid <- best$residuals[-1]
        y_in  <- y[-1]
        mu_in <- best$fitted.values[-1]

        # Ljung-Box test across lags 2..50
        lb_pvals <- vapply(
          2:50,
          function(lg) stats::Box.test(resid, lag = lg, type = "Ljung-Box")$p.value,
          numeric(1)
        )
        resu$Ljung <- max(lb_pvals)

        # Dominguez-Lobato martingale difference test (exported BTSR::dl.test)
        set.seed(2024L)
        dl <- BTSR::dl.test(resid, B = 100L, p = 5L)
        resu$DL  <- dl$Cp.pval
        resu$DL2 <- dl$Kp.pval

        # Wild-Bootstrap automatic variance ratio martingale difference test
        set.seed(2024L)
        resu$WB <- .safe_pval(
          vrtest::AutoBoot.test(
            resid, nboot = 1000, wild = "Mammen", prob = c(0.025, 0.975)
          )$pval
        )

        # Shapiro-Francia normality test on quantile residuals
        pdist_fun <- if (model == "MARMA") {
          function(x, mu) pmatsu(x, mu)
        } else {
          nu_hat <- as.numeric(best$coefficients["nu"])
          function(x, mu) pdist_map[[model]](x, mu, nu = nu_hat)
        }
        resi1 <- res_quant(y_in, mu_in, pdist = pdist_fun)
        resi1 <- resi1[is.finite(resi1)]
        resu$shapiro <- .safe_pval(nortest::sf.test(resi1)$p.value)

        # In-sample accuracy metrics
        resu$rmseIn <- calc_rmse(y_in, mu_in)
        resu$mapeIn <- calc_mape(y_in, mu_in)
        resu$mdaIn  <- calc_mda_one_step(c(NA, y_in), mu_in)

        # Out-of-sample h-step-ahead forecasts and cumulative metrics
        xx <- if (nr) newdata else NULL
        y.pred1 <- stats::predict(best, nnew = h, newdata = xx)$forecast[, "mut"]

        rmses <- vapply(seq_len(h), function(k) calc_rmse(ym[1:k], y.pred1[1:k]), numeric(1))
        mapes <- vapply(seq_len(h), function(k) calc_mape(ym[1:k], y.pred1[1:k]), numeric(1))
        mdas  <- vapply(seq_len(h), function(k) calc_mda(c(y[n], ym[1:k]), y.pred1[1:k]), numeric(1))

        names(rmses) <- paste("RMSE", seq_len(h))
        names(mapes) <- paste("MAPE", seq_len(h))
        names(mdas)  <- paste("MDA", seq_len(h))

        resu <- cbind(
          resu,
          as.data.frame(as.list(rmses), check.names = FALSE),
          as.data.frame(as.list(mapes), check.names = FALSE),
          as.data.frame(as.list(mdas), check.names = FALSE)
        )
        rownames(resu) <- NULL
        results_list[[res_idx]] <- resu
      }
    }
  }
}

results <- do.call(rbind, results_list)

# ------------------------------------------------------------------------------
# Fit benchmark logit-transformed SARMA model (Section 6.2)
# ------------------------------------------------------------------------------

ytr <- log(y / (1 - y))

# Preliminary auto.arima model (unrestricted search)
arma_init <- forecast::auto.arima(
  ytr,
  d = 0, D = 0,
  max.p = 12, max.q = 12, max.P = 12, max.Q = 12,
  stepwise = FALSE, approximation = FALSE, nmodels = 12^4
)

# Final Box-Jenkins ARMA(2, 12) with only lags 1, 11, 12 active in MA part
sarma_fit <- stats::arima(
  ytr,
  order = c(2, 0, 12),
  fixed = c(NA, NA, NA, rep(0, 9), NA, NA, NA)
)

ll_sarma <- stats::logLik(sarma_fit)
k_sarma  <- attr(ll_sarma, "df") # number of estimated parameters (incl. sigma^2)
n_sarma  <- length(sarma_fit$residuals)

sarma_aic <- stats::AIC(sarma_fit)
sarma_bic <- stats::BIC(sarma_fit)
sarma_hqc <- as.numeric(-2 * ll_sarma + 2 * k_sarma * log(log(n_sarma)))

# Diagnostics on SARMA residuals
set.seed(2024L)
sarma_dl <- BTSR::dl.test(as.numeric(sarma_fit$residuals), B = 100L, p = 5L)
sarma_sf <- nortest::sf.test(as.numeric(sarma_fit$residuals))$p.value
sarma_lb <- stats::Box.test(sarma_fit$residuals, lag = 12, type = "Ljung-Box", fitdf = 5)$p.value
sarma_ar_roots <- abs(polyroot(c(1, -sarma_fit$coef[1:2])))

# Back-transformed in-sample and out-of-sample forecasts
ytr_in   <- as.numeric(stats::fitted(sarma_fit))
y_in_sar <- exp(ytr_in) / (1 + exp(ytr_in))

ytr_out   <- as.numeric(stats::predict(sarma_fit, n.ahead = h)$pred)
y_out_sar <- exp(ytr_out) / (1 + exp(ytr_out))

sarma_metrics_out <- data.frame(
  h    = seq_len(h),
  RMSE = vapply(seq_len(h), function(k) calc_rmse(ym[1:k], y_out_sar[1:k]), numeric(1)),
  MAPE = vapply(seq_len(h), function(k) calc_mape(ym[1:k], y_out_sar[1:k]), numeric(1)),
  MDA  = vapply(seq_len(h), function(k) calc_mda(c(y[n], ym[1:k]), y_out_sar[1:k]), numeric(1))
)

sarma_bundle <- list(
  init_model    = arma_init,
  fit           = sarma_fit,
  coeftest      = lmtest::coeftest(sarma_fit),
  loglik        = as.numeric(ll_sarma),
  k             = k_sarma,
  AIC           = sarma_aic,
  BIC           = sarma_bic,
  HQC           = sarma_hqc,
  DL            = sarma_dl$Cp.pval,
  DL2           = sarma_dl$Kp.pval,
  shapiro       = sarma_sf,
  Ljung         = sarma_lb,
  ar_roots      = sarma_ar_roots,
  fitted_orig   = y_in_sar,
  forecast_orig = y_out_sar,
  rmseIn        = calc_rmse(y, y_in_sar),
  mapeIn        = calc_mape(y, y_in_sar),
  mdaIn         = calc_mda_one_step(c(NA, y), y_in_sar),
  metrics_out   = sarma_metrics_out
)

# ------------------------------------------------------------------------------
# Save all fitted models and results to results/
# ------------------------------------------------------------------------------

saveRDS(savemodel,    file = file.path("results", "final_models_btsr.rds"))
saveRDS(results,      file = file.path("results", "results_table.rds"))
saveRDS(sarma_bundle, file = file.path("results", "sarma_model.rds"))

cat("\nEstimation complete. Saved:\n")
cat("  -", file.path("results", "final_models_btsr.rds"), "\n")
cat("  -", file.path("results", "results_table.rds"), "\n")
cat("  -", file.path("results", "sarma_model.rds"), "\n")
cat("  -", log_path, "\n")
