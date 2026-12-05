# ==============================================================================
# Shared Helper Functions
#
# Supporting routines for:
#   Pumi, G., Matsuoka, D. H., Prass, T. S., & Palm, B. G. (2026).
#   A Matsuoka-Based GARMA Model for Environmental and Energy Systems:
#   Theory, Estimation, and Applications. Environmetrics, 37, e70095.
#   https://doi.org/10.1002/env.70095
#
# All distribution functions below are parameterized by their location
# parameter mu in (0, 1):
#   - Matsuoka     : mean mu, with canonical parameter kappa = mu^(2/3) / (1 - mu^(2/3))
#   - Beta         : mean mu and precision nu > 0
#   - Kumaraswamy  : median mu and shape nu > 0
# ==============================================================================

# ------------------------------------------------------------------------------
# 1. Distribution densities and cumulative distribution functions
# ------------------------------------------------------------------------------

# Matsuoka density parameterized by mean mu in (0, 1)
dmatsu <- function(x, mu) {
  out <- numeric(length(x))
  ok <- (x > 0) & (x < 1) & (mu > 0) & (mu < 1)
  if (any(ok)) {
    k <- mu^(2 / 3) / (1 - mu^(2 / 3))
    if (length(k) > 1L) k <- k[ok]
    out[ok] <- 2 * sqrt(-k^3 * log(x[ok]) / pi) * x[ok]^(k - 1)
  }
  out
}

# Matsuoka CDF parameterized by mean mu in (0, 1)
# Uses the identity (2 / sqrt(pi)) * Gamma(3/2, -kappa * log(x)) =
#   pgamma(-kappa * log(x), shape = 3/2, lower.tail = FALSE),
# since -log(X) ~ Gamma(3/2, rate = kappa) and Gamma(3/2) = sqrt(pi) / 2.
pmatsu <- function(x, mu, ...) {
  n <- max(length(x), length(mu))
  x <- rep_len(x, n)
  mu <- rep_len(mu, n)
  out <- numeric(n)
  out[x >= 1] <- 1
  ok <- (x > 0) & (x < 1) & (mu > 0) & (mu < 1)
  if (any(ok)) {
    k <- mu[ok]^(2 / 3) / (1 - mu[ok]^(2 / 3))
    out[ok] <- pgamma(-k * log(x[ok]), shape = 1.5, lower.tail = FALSE)
  }
  out
}

# Matsuoka random variate generator parameterized by mean mu in (0, 1)
# Uses -log(X) ~ Gamma(shape = 3/2, rate = kappa), kappa = mu^(2/3) / (1 - mu^(2/3))
rmatsu <- function(n, mu) {
  k <- mu^(2 / 3) / (1 - mu^(2 / 3))
  exp(-stats::rgamma(n, shape = 1.5, rate = k))
}

# Beta density parameterized by mean mu in (0, 1) and precision nu > 0
dbeta_mu <- function(x, mu, nu) {
  dbeta(x, shape1 = mu * nu, shape2 = (1 - mu) * nu)
}

# Beta CDF parameterized by mean mu in (0, 1) and precision nu > 0
pbeta_mu <- function(x, mu, nu) {
  pbeta(x, shape1 = mu * nu, shape2 = (1 - mu) * nu)
}

# Kumaraswamy density parameterized by median mu in (0, 1) and shape nu > 0
dkuma <- function(x, mu, nu) {
  out <- numeric(length(x))
  if (any(mu <= 0 | mu >= 1 | nu <= 0)) return(out)
  b <- log(0.5) / log(1 - mu^nu)
  if (!all(is.finite(b)) || any(b <= 0)) return(out)
  ok <- (x > 0) & (x < 1)
  if (any(ok)) {
    out[ok] <- b * nu * x[ok]^(nu - 1) * (1 - x[ok]^nu)^(b - 1)
  }
  out
}

# Kumaraswamy CDF parameterized by median mu in (0, 1) and shape nu > 0
pkuma <- function(x, mu, nu) {
  expo <- log(0.5) / log(1 - mu^nu)
  1 - (1 - x^nu)^expo
}

# ------------------------------------------------------------------------------
# 2. Numerical stability check for simulated (0, 1)-valued time series
# ------------------------------------------------------------------------------

# Returns TRUE if the simulated series is numerically degenerate (contains
# NA/NaN or values too close to 0 or 1), FALSE otherwise.
test.ts <- function(y, threshold = 1 - 1e-15) {
  if (any(is.na(y)) || any(is.nan(y))) {
    return(TRUE)
  }
  any(y > threshold) || any(y < 1 - threshold)
}

# ------------------------------------------------------------------------------
# 3. Quantile residuals and goodness-of-fit tests (Sections 4.2, 5.3, 6.2)
# ------------------------------------------------------------------------------

# Quantile residuals e_t^(q) = Phi^(-1)(F(y_t | F_{t-1}))
res_quant <- function(y, mu, pdist = pmatsu, ...) {
  u <- pdist(y, mu, ...)
  qnorm(u)
}

# Safe extraction of a scalar p-value from a test call
.safe_pval <- function(expr) {
  val <- try(suppressWarnings(expr), silent = TRUE)
  if (inherits(val, "try-error") || is.null(val) || length(val) != 1L || is.na(val) || is.nan(val)) {
    return(NA_real_)
  }
  as.numeric(val)
}

# Goodness-of-fit diagnostics for MARMA(1, 1):
#   - Ljung-Box test on simple residuals y - mu (lag = 20, fitdf = 2)
#   - Normality tests on finite quantile residuals:
#     Shapiro-Wilk (SWq), Anderson-Darling (ADq), Cramer-von Mises (CVMq),
#     Lilliefors/KS (lq), Shapiro-Francia (SFq)
q.res <- function(y, mu) {
  LB <- .safe_pval(stats::Box.test(y - mu, lag = 20, type = "Ljung-Box", fitdf = 2)$p.value)

  rq <- res_quant(y, mu, pdist = pmatsu)
  rq <- rq[is.finite(rq)]

  SWq  <- .safe_pval(stats::shapiro.test(rq)$p.value)
  ADq  <- .safe_pval(nortest::ad.test(rq)$p.value)
  CVMq <- .safe_pval(nortest::cvm.test(rq)$p.value)
  lq   <- .safe_pval(nortest::lillie.test(rq)$p.value)
  SFq  <- .safe_pval(nortest::sf.test(rq)$p.value)

  c(LB = LB, SWq = SWq, ADq = ADq, CVMq = CVMq, lq = lq, SFq = SFq)
}

# ------------------------------------------------------------------------------
# 4. Link functions and forecast accuracy metrics (Section 6)
# ------------------------------------------------------------------------------

get_link_fun <- function(link_name) {
  switch(
    link_name,
    logit   = function(x) log(x / (1 - x)),
    loglog  = function(x) log(-log(x)),
    cloglog = function(x) log(-log(1 - x)),
    stop("Unsupported link function: ", link_name)
  )
}

calc_rmse <- function(y, y_hat) {
  sqrt(mean((y - y_hat)^2))
}

calc_mape <- function(y, y_hat) {
  mean(abs((y - y_hat) / y))
}

# One-step-ahead in-sample MDA (y must go from t_0 to t_n; y_hat from t_1 to t_n)
calc_mda_one_step <- function(y, y_hat) {
  direction_real <- sign(diff(y))
  direction_pred <- sign(y_hat - y[-length(y)])
  mean(direction_real == direction_pred, na.rm = TRUE)
}

# Cumulative h-step-ahead MDA (y = c(y_n, y_{n+1}, ..., y_{n+h}); y_hat = predictions 1..h)
calc_mda <- function(y, y_hat) {
  sign1 <- sign(y[-1L] - y[1L])
  sign2 <- sign(y_hat - y[1L])
  mean(sign1 == sign2)
}

# ------------------------------------------------------------------------------
# 5. Bootstrap prediction intervals for GARMA models (Sections 4.3 & 6.4)
# ------------------------------------------------------------------------------

# Generates level (1 - alpha) out-of-sample bootstrap prediction intervals via
# recursive simulation of the GARMA systematic component.
boot_IC <- function(fit.object, n.pred, n.boot, newdata = NULL,
                    alpha = 0.1, parallel = FALSE,
                    n_cores = max(1L, parallel::detectCores() - 1L),
                    model0 = "MATSU",
                    g = function(x) log(-log(1 - x)),
                    lower = 0, upper = 1, seed = 1234L, ...) {
  # Inner helper: simulate one h-step-ahead bootstrap path by iteratively
  # predicting mu_{n+j}, drawing Y^(b)_{n+j} from the conditional distribution,
  # and appending it to a local copy of the BTSR fit object (Section 4.3, Eq. 8).
  .aug.pred <- function(fit, n.pred, newdata, g, model0, lower, upper, ntry = 500L, ...) {
    out <- numeric(n.pred)
    has_xreg <- !is.null(newdata)
    if (has_xreg) newdata <- as.matrix(newdata)

    # Dispersion/shape parameter nu is present for KARMA/BARMA, absent for MARMA
    nu <- if ("nu" %in% names(stats::coef(fit))) fit$coefficients["nu"] else NULL

    for (j in seq_len(n.pred)) {
      # Step 1: 1-step-ahead conditional mean/median forecast using current augmented history
      if (has_xreg) {
        pred <- stats::predict(fit, nnew = 1, newdata = matrix(newdata[j, ], nrow = 1))
      } else {
        pred <- stats::predict(fit, nnew = 1)
      }
      mu.pred <- min(max(as.numeric(pred$forecast["mut"]), lower), upper)

      # Step 2: draw a valid observation strictly inside (lower, upper); fall back
      # to mu.pred after ntry failed attempts to avoid infinite loops near boundaries
      fg <- TRUE
      ct <- 0L
      while (fg) {
        ct <- ct + 1L
        if (ct > ntry) {
          y.pred <- mu.pred
          break
        }
        y.pred <- try(
          BTSR::btsr.sim(
            model = model0,
            linkg = "linear",
            coefs = list(alpha = mu.pred, nu = nu),
            n = 1,
            ...
          ),
          silent = TRUE
        )
        if (!inherits(y.pred, "try-error") &&
            min(y.pred) > lower && max(y.pred) < upper) {
          fg <- FALSE
        }
      }

      # Step 3: update the BTSR fit object so the next predict() call conditions on
      # the simulated observation and innovation r_t = g(Y_t) - eta_t.
      # Note: fit$n MUST stay integer for BTSR's underlying FORTRAN routines.
      if (has_xreg) fit$xreg <- rbind(fit$xreg, newdata[j, ])

      out[j] <- y.pred
      eta <- g(mu.pred)
      gy  <- g(y.pred)
      fit$series        <- c(fit$series, y.pred)
      fit$fitted.values <- c(fit$fitted.values, mu.pred)
      fit$error         <- c(fit$error, gy - eta)
      fit$gyt           <- c(fit$gyt, gy)
      fit$etat          <- c(fit$etat, eta)
      fit$n             <- as.integer(fit$n + 1L)
    }
    out
  }

  if (parallel) {
    cl <- parallel::makeCluster(n_cores)
    doParallel::registerDoParallel(cl)
    out <- tryCatch({
      foreach::foreach(
        b = seq_len(n.boot),
        .combine = rbind,
        .packages = c("BTSR"),
        .inorder = FALSE,
        .options.RNG = seed
      ) %dorng% {
        .aug.pred(
          fit = fit.object, n.pred = n.pred, newdata = newdata,
          g = g, model0 = model0, lower = lower, upper = upper, ...
        )
      }
    }, finally = {
      parallel::stopCluster(cl)
    })
  } else {
    set.seed(seed)
    out <- matrix(NA_real_, nrow = n.boot, ncol = n.pred)
    siz <- 0L
    while (siz < n.boot) {
      ptemp <- try(
        .aug.pred(
          fit = fit.object, n.pred = n.pred, newdata = newdata,
          g = g, model0 = model0, lower = lower, upper = upper, ...
        ),
        silent = TRUE
      )
      if (inherits(ptemp, "try-error")) next
      siz <- siz + 1L
      out[siz, ] <- ptemp
    }
  }

  upper.CI  <- apply(out, 2L, stats::quantile, probs = 1 - alpha / 2, names = FALSE)
  lower.CI  <- apply(out, 2L, stats::quantile, probs = alpha / 2, names = FALSE)
  pred.boot <- colMeans(out)
  timestamp <- fit.object$n + seq_len(n.pred)

  cbind(t = timestamp, lower.CI = lower.CI, pred.boot = pred.boot, upper.CI = upper.CI)
}
