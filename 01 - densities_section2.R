# ==============================================================================
# Section 2 - Figure 1: Best L1 Approximations of the Matsuoka Density
#
# Reproduces Figure 1 and the numerical values reported in Section 2 of:
#   Pumi, G., Matsuoka, D. H., Prass, T. S., & Palm, B. G. (2026).
#   A Matsuoka-Based GARMA Model for Environmental and Energy Systems:
#   Theory, Estimation, and Applications. Environmetrics, 37, e70095.
#   https://doi.org/10.1002/env.70095
#
# For a fixed location mu = 0.38, this script finds the shape/precision
# parameter nu > 0 that minimizes the L1 distance
#   d(f, g) = integral_0^1 |f(x) - g(x)| dx
# between the Matsuoka density f_M(.; mu) and:
#   - the Beta density f_B(.; mu, nu) parameterized by its mean mu;
#   - the Kumaraswamy density f_K(.; mu, nu) parameterized by its median mu.
#
# Dependencies:
#   00 - functions.R
#
# Output:
#   figures/densities_MBK.pdf (Figure 1 in the paper)
# ==============================================================================

source("00 - functions.R")

# ------------------------------------------------------------------------------
# L1 distance objective functions
# ------------------------------------------------------------------------------

objective_beta_fixed_mu <- function(nu, mu) {
  integrand <- function(x) abs(dmatsu(x, mu) - dbeta_mu(x, mu, nu))
  tryCatch(
    integrate(integrand, lower = 0, upper = 1, rel.tol = 1e-7, subdivisions = 1000L)$value,
    error = function(e) 1e6
  )
}

objective_kumar_fixed_mu <- function(nu, mu) {
  integrand <- function(x) abs(dmatsu(x, mu) - dkuma(x, mu, nu))
  tryCatch(
    integrate(integrand, lower = 0, upper = 1, rel.tol = 1e-7, subdivisions = 1000L)$value,
    error = function(e) 1e6
  )
}

# ------------------------------------------------------------------------------
# Find the optimal shape/precision parameter nu for a fixed mu
# ------------------------------------------------------------------------------

find_best_nu_for_mu <- function(mu_fixed) {
  cat("\n===========================================\n")
  cat("Analyzing for mu =", mu_fixed, "\n")
  cat("===========================================\n")

  # Optimize nu for the Beta distribution
  cat("\n--- Optimizing for Beta distribution ---\n")
  nu_lower_beta <- 1
  nu_upper_beta <- 100

  result_beta <- optimize(
    objective_beta_fixed_mu,
    interval = c(nu_lower_beta, nu_upper_beta),
    mu = mu_fixed,
    tol = 1e-6
  )

  best_nu_beta <- result_beta$minimum
  best_value_beta <- result_beta$objective

  cat("Best nu for Beta:", best_nu_beta, "\n")
  cat("Minimum L1 integral value:", best_value_beta, "\n")

  alpha_beta <- mu_fixed * best_nu_beta
  beta_beta <- (1 - mu_fixed) * best_nu_beta
  cat("Beta parameters: alpha =", alpha_beta, ", beta =", beta_beta, "\n")

  # Optimize nu for the Kumaraswamy distribution
  # (upper bound 20 avoids numerical underflow of mu^nu for large nu)
  cat("\n--- Optimizing for Kumaraswamy distribution ---\n")
  nu_lower_kumar <- 0.5
  nu_upper_kumar <- 20

  result_kumar <- optimize(
    objective_kumar_fixed_mu,
    interval = c(nu_lower_kumar, nu_upper_kumar),
    mu = mu_fixed,
    tol = 1e-6
  )

  best_nu_kumar <- result_kumar$minimum
  best_value_kumar <- result_kumar$objective

  cat("Best nu for Kumaraswamy:", best_nu_kumar, "\n")
  cat("Minimum L1 integral value:", best_value_kumar, "\n")

  b_kumar <- log(0.5) / log(1 - mu_fixed^best_nu_kumar)
  cat("Kumaraswamy parameter b:", b_kumar, "\n")

  list(
    mu = mu_fixed,
    beta = list(nu = best_nu_beta, value = best_value_beta, alpha = alpha_beta, beta = beta_beta),
    kumar = list(nu = best_nu_kumar, value = best_value_kumar, b = b_kumar)
  )
}

# ------------------------------------------------------------------------------
# Paper Figure 1 (saved in figures/densities_MBK.pdf)
# ------------------------------------------------------------------------------

mu_fixed <- 0.38
results <- find_best_nu_for_mu(mu_fixed)

dir.create("figures", showWarnings = FALSE, recursive = TRUE)

x <- seq(0.0001, 0.999, length.out = 1000)
y_dfm <- dmatsu(x, mu_fixed)
y_dfb <- dbeta_mu(x, mu_fixed, results$beta$nu)
y_dfk <- dkuma(x, mu_fixed, results$kumar$nu)

pdf(file.path("figures", "densities_MBK.pdf"), width = 6, height = 4)
plot(
  x, y_dfm,
  type = "l", col = "black", lwd = 3,
  main = bquote("Estimated densities for" ~ mu == .(mu_fixed)),
  xlab = "x", ylab = "Density",
  ylim = c(1.15, 2), xlim = c(0, 0.4)
)
lines(x, y_dfb, col = "red", lwd = 2, lty = 2)
lines(x, y_dfk, col = "blue", lwd = 2, lty = 3)

beta_label <- as.expression(bquote("Beta" ~ nu == .(round(results$beta$nu, 3))))
kumar_label <- as.expression(bquote("Kuma" ~ nu == .(round(results$kumar$nu, 3))))

legend(
  "topright",
  legend = c("Matsuoka", beta_label, kumar_label),
  col = c("black", "red", "blue"),
  lwd = c(3, 2, 2),
  lty = c(1, 2, 3),
  bty = "n"
)
dev.off()
