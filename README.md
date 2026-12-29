# DCCA: Detrended Fluctuation and Detrended Cross-Correlation Analysis

[![CRAN status](https://www.r-pkg.org/badges/version/DCCA)](https://CRAN.R-project.org/package=DCCA)
[![License: GPL v3](https://img.shields.io/badge/License-GPLv3-blue.svg)](https://www.gnu.org/licenses/gpl-3.0)
[![DOI (JMVA 2021)](https://img.shields.io/badge/DOI-10.1016%2Fj.jmva.2020.104703-blue)](https://doi.org/10.1016/j.jmva.2020.104703)

## Overview

**DCCA** provides a unified R framework for **Detrended Fluctuation Analysis (DFA)**, **Detrended Cross-Correlation Analysis (DCCA)**, and the **detrended cross-correlation coefficient** ($\rho_{\mathrm{DCCA}}$), together with point estimation, parametric bootstrap inference, exact finite-sample expectations and autocovariances, asymptotic limits for $\nu \ge 0$ and $d_k \in (-1, 1/2)$, and ARFIMA simulation and theoretical autocovariance tools.

Core numerical routines — polynomial detrending via an orthonormal discrete basis, $O(m)$ Toeplitz and $O(m^2)$ trace expectation evaluations, Kronecker-free autocovariance contractions, shifted Legendre asymptotic constants $C_\nu(d_1, d_2)$, and radix-2 FFT ARFIMA simulation — are implemented in a modular **Fortran** backend for high speed and numerical stability.

## Key Features

- **Empirical DFA, DCCA, and $\rho_{\mathrm{DCCA}}$:** Compute $F^2_{\mathrm{DFA}}(m)$, $F_{\mathrm{DCCA}}(m)$, and $\rho_{\mathrm{DCCA}}(m)$ via `F2dfa()`, `Fdcca()`, and `rhodcca()` for any polynomial detrending order $\nu \ge 0$, using overlapping or disjoint windows.
- **Unified estimation and bootstrap inference:** Estimate memory parameters $d_k \in (-1/2, 1/2)$ and innovation (cross-)covariances $S_k^\varepsilon$, $S_{12}^\varepsilon$ (`estimate()`), run parametric bootstrap inference (`bootstrap()`, `boot.control()`), apply zero-in-CI parameter restrictions (`update()`), and inspect results with S3 `print()` and `summary()` methods.
- **Exact expectations, covariances, and asymptotic limits:** Evaluate exact finite-sample expectations (`F2dfaE()`, `FdccaE()`, `rhoE()`), autocovariances (`F2dfaCov()`, `FdccaCov()`), and $m \to \infty$ asymptotic limits (`F2dfaLim()`, `FdccaLim()`, `rhoLim()`) for any $\nu \ge 0$ and across all stationary regimes $d_k \in (-1, 1/2)$.
- **ARFIMA simulation and theoretical properties:** Simulate univariate or multivariate ARFIMA($p, d, q$) series (`arfima.sim()`) with radix-2 FFT convolution and evaluate Wold expansions (`arfima.expansion()`), $\Pi(\ell_1, \ell_2)$ coefficients (`arfima.Pi()`), and exact/truncated autocovariance and cross-covariance functions (`arfima.acf()`, `arfima.ccf()`).
- **Fast modular Fortran backend:** Uses a two-pass Modified Gram-Schmidt orthonormal polynomial basis (avoiding Vandermonde ill-conditioning at large $m$ or $\nu$), an $O(m)$ Toeplitz fast path for $\nu = 0$, and direct $K_{m+1}$ contractions without Kronecker products.

## Installation

Install the released version from CRAN:

```r
install.packages("DCCA")
```

Or install the development version from GitHub:

```r
# install.packages("remotes")
remotes::install_github("tsprass/DCCA")
```

## Quick Example

```r
library(DCCA)

# Simulate a bivariate ARFIMA(0, d, 0) series with correlated innovations
set.seed(123)
n <- 1000
Sigma <- matrix(c(1, 0.5, 0.5, 1), nrow = 2)
Z <- matrix(rnorm((n + 2001) * 2), ncol = 2) %*% chol(Sigma)
X <- cbind(
  Series1 = arfima.sim(n = n, d = 0.25, innov = Z[, 1], trunc = 2000),
  Series2 = arfima.sim(n = n, d = 0.30, innov = Z[, 2], trunc = 2000)
)

# Joint point estimation and parametric bootstrap inference
est <- estimate(X, type = "joint")
print(est)

ctrl <- boot.control(n_boot = 200, seed = 123, report = FALSE)
boot <- bootstrap(est, boot_control = ctrl)
summary(boot)

# Impose zero-in-CI restrictions without rerunning the bootstrap
upd <- update(boot, rerun_boot = FALSE)
print(upd)
```

Compare empirical $\rho_{\mathrm{DCCA}}(m)$ with its theoretical asymptotic limit:

```r
m_grid <- c(10, 20, 40, 80, 160)
emp <- rhodcca(X[, 1], X[, 2], m = m_grid, nu = 1, overlap = TRUE)
lim <- rhoLim(
  m = m_grid, d1 = 0.25, var.innov1 = Sigma[1, 1],
  d2 = 0.30, var.innov2 = Sigma[2, 2], cov.innov = Sigma[1, 2],
  only.rho = TRUE, nu = 1
)
cbind(m = emp$m, rho_emp = emp$rhodcca, rho_lim = lim)
```

## Main Functions

| Function | Description |
| :--- | :--- |
| `F2dfa()`, `Fdcca()`, `rhodcca()` | Empirical DFA, DCCA, and $\rho_{\mathrm{DCCA}}$ fluctuation functions |
| `estimate()` | Point estimation of $d_k$, $S_k^\varepsilon$, and $S_{12}^\varepsilon$ (`"marginal"` or `"joint"`) |
| `bootstrap()`, `boot.control()` | Parametric bootstrap inference (`boot.dS()`, `boot.S12()`, `boot.dS12()`) |
| `update()` | Re-estimate restricted models when bootstrap CIs contain zero |
| `F2dfaE()`, `FdccaE()`, `rhoE()` | Exact finite-sample expectations and theoretical $\rho_{\mathcal{E}}(m)$ |
| `F2dfaCov()`, `FdccaCov()` | Exact finite-sample autocovariances of $F^2_{\mathrm{DFA}}(m)$ and $F_{\mathrm{DCCA}}(m)$ |
| `F2dfaLim()`, `FdccaLim()`, `rhoLim()` | Asymptotic ($m \to \infty$) limits for $\nu \ge 0$ and $d_k \in (-1, 1/2)$ |
| `arfima.sim()`, `arfima.acf()`, `arfima.ccf()` | ARFIMA simulation and autocovariance/cross-covariance functions |
| `arfima.expansion()`, `arfima.Pi()` | Wold MA($\infty$) coefficients and $\Pi(\ell_1, \ell_2)$ fractions |
| `Jn()`, `Pm()`, `Qm()`, `Km()` | Building-block projection and fluctuation kernel matrices |

## References

- Prass, T. S., & Pumi, G. (2021). *On the behavior of the DFA and DCCA in trend-stationary processes*. Journal of Multivariate Analysis, 182, 104703. <https://doi.org/10.1016/j.jmva.2020.104703>
- Prass, T. S., & Pumi, G. (2026). *DFA and DCCA beyond short memory: asymptotics for bivariate trend-stationary processes* (submitted for publication).
- Prass, T. S., & Pumi, G. (2026). *DCCA: Detrended Fluctuation and Detrended Cross-Correlation Analysis in R* (forthcoming).

## Reproducible Paper Code

- **Paper 1 (JMVA, 2021):** <https://github.com/tsprass/Codes_DCCA_JMVA>
- **Paper 2 (Asymptotics & bootstrap):** <https://github.com/tsprass/Codes_DCCA_ARFIMA>
- **Paper 3 (R package):** <https://github.com/tsprass/Codes_DCCA_package>

## Citation

To cite `DCCA` in publications, run `citation("DCCA")` in R.

## License

GPL (>= 3)
