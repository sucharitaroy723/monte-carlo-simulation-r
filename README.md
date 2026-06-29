# Monte Carlo Simulation & Probability Distributions in R

Simulation-based probability estimation using Monte Carlo methods, with validation against analytical solutions and visualization of convergence behavior.

Monte Carlo methods are a cornerstone of clinical biostatistics — used in power calculations, permutation testing, and Bayesian inference. This project builds intuition for when and why simulation is preferred over closed-form solutions.

## What This Analysis Covers

| Section | Method | Key Concept |
|---|---|---|
| Exact Probabilities | Binomial, Normal, Poisson, Gamma CDFs | Ground truth for MC validation |
| Gamma Estimation | `rgamma()` Monte Carlo, n=20,000 | MC vs exact; E[T] estimation |
| Chi-Squared Construction | Normal components → chi-sq(2) + QQ plot | Distribution relationships |
| CLT — Normal | `rnorm()` sampling distribution, n=81 | Analytical vs simulated P(X-bar ≥ 0.2) |
| CLT — Non-Normal | `rpois()` sampling distribution, n=81 | CLT holds beyond normal populations |

## Key Findings

- **Monte Carlo vs exact (Gamma)**: With n=20,000 simulations, MC estimate of P(T<5) matches the analytical value to within <0.001 — demonstrating convergence
- **Chi-squared from normals**: Simulated Z = (X/3)² + (Y/2)² aligns tightly with the theoretical chi-sq(2) distribution on QQ plot
- **CLT under normality**: MC and analytical P(X-bar ≥ 0.2) agree closely for X~N(0,3), n=81
- **CLT under non-normality**: Even with a Poisson parent, the sampling distribution of X-bar is approximately normal at n=81, confirming CLT robustness

## How to Run

```r
# No special packages required — base R only
source("monte_carlo_simulation.R")
```

All simulations use `set.seed(42)` for reproducibility.

## Skills Demonstrated

- Monte Carlo simulation design and convergence validation
- Probability distribution functions: `dbinom`, `pnorm`, `ppois`, `pgamma`, `rgamma`, `rnorm`, `rpois`
- QQ plots for distributional validation
- Central Limit Theorem verification through simulation
- Comparing analytical and simulation-based probability estimates
