# =============================================================================
# Monte Carlo Simulation & Probability Distributions in R
# =============================================================================
# Monte Carlo methods use repeated random sampling to estimate probabilities
# and expectations that are difficult or impossible to compute analytically.
# They are widely used in clinical biostatistics for:
#   - Power calculations and sample size estimation
#   - Permutation-based hypothesis testing
#   - Estimating complex posterior distributions
#
# This script demonstrates four simulation studies:
#   1. Discrete & continuous distribution probabilities (exact vs simulated)
#   2. Chi-squared distribution: simulation from normal components + QQ validation
#   3. Central Limit Theorem verification via simulation
#   4. CLT under non-normality: Poisson-distributed data
#
# Author: Sucharita Roy
# =============================================================================

set.seed(42)  # Reproducibility

# =============================================================================
# PART 1: Exact Probability Calculations — Binomial, Normal, Poisson, Gamma
# =============================================================================
# Before using Monte Carlo, it is useful to compute exact probabilities using
# closed-form distribution functions. These serve as ground truth for validating
# simulation estimates.

cat("=== PART 1: Exact Probability Calculations ===\n\n")

# ── 1A. Binomial Distribution ─────────────────────────────────────────────────
# A clinical trial enrolls n=60 patients; historical response rate p=0.30.
# What is the probability that exactly 15, 16, or 17 patients respond?
n_trial <- 60; p_resp <- 0.30
p_15_17 <- sum(dbinom(15:17, size = n_trial, prob = p_resp))
p_gt20  <- 1 - pbinom(20, size = n_trial, prob = p_resp)

cat("Binomial(n=60, p=0.30):\n")
cat("  P(X in {15,16,17}) =", round(p_15_17, 5), "\n")
cat("  P(X > 20)          =", round(p_gt20,  5), "\n\n")

# ── 1B. Normal Distribution ───────────────────────────────────────────────────
# Biomarker values are normally distributed: mean=6.3, sd=0.7.
# What fraction of patients fall between 6.5 and 7.0?
p_normal <- pnorm(7.0, mean = 6.3, sd = 0.7) - pnorm(6.5, mean = 6.3, sd = 0.7)
cat("Normal(mu=6.3, sd=0.7):\n")
cat("  P(6.5 < X < 7.0) =", round(p_normal, 5), "\n")
cat("  Expected count in n=70:", round(p_normal * 70, 2), "\n\n")

# ── 1C. Poisson Distribution ──────────────────────────────────────────────────
# Adverse events follow Poisson(lambda=25). P(20 <= X <= 30)?
p_pois <- ppois(30, lambda = 25) - ppois(19, lambda = 25)
cat("Poisson(lambda=25):\n")
cat("  P(20 <= X <= 30) =", round(p_pois, 5), "\n\n")

# ── 1D. Gamma Distribution ────────────────────────────────────────────────────
# Time-to-event modeled as Gamma(shape=4, scale=1.5). P(T < 5)?
p_gamma_exact <- pgamma(5, shape = 4, scale = 1.5)
cat("Gamma(shape=4, scale=1.5):\n")
cat("  P(T < 5) [exact] =", round(p_gamma_exact, 5), "\n\n")


# =============================================================================
# PART 2: Monte Carlo Estimation — Gamma Distribution
# =============================================================================
# We estimate P(T < 5) by drawing 20,000 random samples from Gamma(4, 1.5)
# and computing the proportion that fall below 5.
# We also estimate E[T] and compare to the analytical mean (shape * scale = 6.0).

cat("=== PART 2: Monte Carlo — Gamma Distribution ===\n\n")

n_sim <- 20000
gamma_samples <- rgamma(n_sim, shape = 4, scale = 1.5)

p_gamma_mc    <- mean(gamma_samples < 5)
mean_gamma_mc <- mean(gamma_samples)

cat("Monte Carlo with n =", n_sim, "simulations:\n")
cat("  P(T < 5) [MC estimate] =", round(p_gamma_mc, 5),
    " | Exact:", round(p_gamma_exact, 5),
    " | Error:", round(abs(p_gamma_mc - p_gamma_exact), 5), "\n")
cat("  E[T] [MC estimate]     =", round(mean_gamma_mc, 4),
    " | Analytical (shape*scale): 6.0\n\n")

# Visualize
hist(gamma_samples,
     breaks = 50,
     main   = "Monte Carlo Samples: Gamma(shape=4, scale=1.5)\nn = 20,000",
     xlab   = "Simulated Value",
     col    = "steelblue",
     border = "white",
     freq   = FALSE)
curve(dgamma(x, shape = 4, scale = 1.5), add = TRUE, col = "red", lwd = 2)
abline(v = 5, col = "darkgreen", lty = 2, lwd = 2)
legend("topright",
       legend = c("Theoretical density", "Threshold: T=5"),
       col    = c("red", "darkgreen"),
       lty    = c(1, 2), lwd = 2)


# =============================================================================
# PART 3: Chi-Squared via Normal Simulation + QQ Validation
# =============================================================================
# A chi-squared(df=2) random variable can be constructed as:
#   Z = (X/3)^2 + (Y/2)^2
# where X ~ N(0,3) and Y ~ N(0,2).
#
# We simulate Z using this relationship, then validate the result against a
# theoretical chi-squared(df=2) distribution using a QQ plot.
# This demonstrates how complex distributions arise from simpler components.

cat("=== PART 3: Chi-Squared Distribution from Normal Components ===\n\n")

n_sim <- 15000
X <- rnorm(n_sim, mean = 0, sd = 3)
Y <- rnorm(n_sim, mean = 0, sd = 2)
# Standardize: X/3 ~ N(0,1) so (X/3)^2 = X^2/9 ~ chi-sq(1)
#              Y/2 ~ N(0,1) so (Y/2)^2 = Y^2/4 ~ chi-sq(1)
# Sum of two independent chi-sq(1) variables ~ chi-sq(2)
Z <- (1/9) * X^2 + (1/4) * Y^2

cat("E[Z] from simulation:", round(mean(Z), 4),
    " | Theoretical E[chi-sq(2)] = 2\n\n")

# QQ plot against theoretical chi-squared(df=2)
chi_theoretical <- qchisq(ppoints(n_sim), df = 2)
qqplot(chi_theoretical, Z,
       main  = "QQ Plot: Simulated Z vs Chi-Squared(df=2)\nn = 15,000",
       xlab  = "Theoretical Chi-Squared(2) Quantiles",
       ylab  = "Simulated Z Quantiles",
       pch   = 20,
       col   = adjustcolor("steelblue", alpha.f = 0.3),
       cex   = 0.5)
qqline(Z, distribution = function(p) qchisq(p, df = 2), col = "red", lwd = 2)
legend("topleft", legend = "Reference line", col = "red", lty = 1, lwd = 2)


# =============================================================================
# PART 4: Central Limit Theorem — Normal Population
# =============================================================================
# The CLT states that the sample mean X-bar of n iid observations converges
# to a normal distribution as n grows, regardless of the parent distribution.
#
# Setup: X ~ N(0, variance=3), n=81.
# We verify: P(X-bar >= 0.2) using both:
#   (a) Analytical normal approximation
#   (b) Monte Carlo simulation

cat("=== PART 4: CLT — Normal Population ===\n\n")

n       <- 81
var_X   <- 3
mean_X  <- 0
x_bar_threshold <- 0.2

# (a) Analytical
se_xbar    <- sqrt(var_X / n)
p_analytic <- 1 - pnorm(x_bar_threshold, mean = mean_X, sd = se_xbar)

# (b) Monte Carlo
n_sim <- 15000
xbar_sim    <- replicate(n_sim, mean(rnorm(n, mean = mean_X, sd = sqrt(var_X))))
p_mc_normal <- mean(xbar_sim >= x_bar_threshold)

cat("P(X-bar >= 0.2), X ~ N(0,3), n=81:\n")
cat("  Analytical (CLT): ", round(p_analytic, 5), "\n")
cat("  Monte Carlo:      ", round(p_mc_normal, 5), "\n\n")

# Visualize sampling distribution
hist(xbar_sim,
     breaks = 60,
     main   = "Sampling Distribution of X-bar\nX ~ N(0,3), n=81, 15,000 simulations",
     xlab   = "Sample Mean",
     col    = "cornflowerblue",
     border = "white",
     freq   = FALSE)
curve(dnorm(x, mean = 0, sd = se_xbar), add = TRUE, col = "red", lwd = 2)
abline(v = x_bar_threshold, col = "darkgreen", lty = 2, lwd = 2)
legend("topright",
       legend = c("Theoretical N(0, 3/81)", "Threshold: 0.2"),
       col    = c("red", "darkgreen"),
       lty    = c(1, 2), lwd = 2)


# =============================================================================
# PART 5: CLT Under Non-Normality — Poisson Population
# =============================================================================
# The CLT applies even when the parent distribution is non-normal.
# Here: observations follow Poisson(lambda=3), shifted to have mean 0.
# With n=81 (large enough), X-bar should still be approximately normal.
#
# We estimate P(X-bar >= 0.2) purely by simulation and compare to the
# CLT-based normal approximation.

cat("=== PART 5: CLT Under Non-Normality — Poisson Population ===\n\n")

n_sim    <- 15000
lambda   <- 3
xbar_pois <- replicate(n_sim, mean(rpois(n, lambda = lambda) - lambda))
p_mc_pois <- mean(xbar_pois >= x_bar_threshold)

# CLT approximation: Poisson(lambda) has variance=lambda
se_pois    <- sqrt(lambda / n)
p_clt_pois <- 1 - pnorm(x_bar_threshold, mean = 0, sd = se_pois)

cat("P(X-bar >= 0.2), X ~ Poisson(3)-3, n=81:\n")
cat("  CLT approximation:  ", round(p_clt_pois, 5), "\n")
cat("  Monte Carlo:        ", round(p_mc_pois,  5), "\n")
cat("  Close agreement confirms CLT holds for non-normal parent distribution.\n\n")

# Side-by-side sampling distributions
par(mfrow = c(1, 2))

hist(xbar_sim,
     breaks = 50,
     main   = "Normal Parent\nN(0, 3), n=81",
     xlab   = "Sample Mean",
     col    = "cornflowerblue", border = "white", freq = FALSE)
curve(dnorm(x, 0, se_xbar), add = TRUE, col = "red", lwd = 2)

hist(xbar_pois,
     breaks = 50,
     main   = "Poisson Parent\nPoisson(3)-3, n=81",
     xlab   = "Sample Mean",
     col    = "salmon", border = "white", freq = FALSE)
curve(dnorm(x, 0, se_pois), add = TRUE, col = "red", lwd = 2)

par(mfrow = c(1, 1))

cat("=== Simulation Complete ===")