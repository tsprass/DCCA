# DCCA 1.0.0 (2026-12-13)

This release adds a complete point-estimation and parametric-bootstrap
inference framework on top of the DFA/DCCA statistics already provided by the
package, implementing the methodology of Prass and Pumi (2026, forthcoming;
see `?DCCA`). It is the first CRAN submission since 0.1.1; the changes below
cover everything since that release.

## Breaking changes

* A few existing functions kept their name but changed the shape of their
  return value (a package startup message points here on `library(DCCA)`):
  - `rhoE()`'s list is now named `m`/`F2dfa1`/`F2dfa2`/`Fdcca`/`rhodcca` (was
    `EF2dfa1`/`EF2dfa2`/`EFdcca`/`rhoE`, without `m`); accessing the old
    names now silently returns `NULL` instead of erroring. This matches the
    field names already used by `rhodcca()` and the new `rhoLim()`.
  - `F2dfaCov()`/`FdccaCov()` (formerly `covF2dfa()`/`covFdcca()`, see
    below) no longer set `"m=<m>"`/`"h=<h>"` row/column names on the
    returned matrix; the window sizes and lags used are now in
    `attr(x, "m")`/`attr(x, "h")`.
  - `F2dfa()`'s and `Fdcca()`'s first argument was renamed from `y`/`y1,y2`
    to `x`/`x1,x2`; calls using the old argument name now error.
  - `F2dfa()`, `Fdcca()`, `rhodcca()`, `F2dfaE()`, `FdccaE()`, `EF2dfa()`
    and `EFdcca()` now attach a class to their (otherwise unchanged)
    numeric-vector return value, which can affect `identical()` or
    `class(x) == "numeric"` checks.
  - `rhodcca()` gained a new `m` element, prepended to its returned list
    (named access such as `result$F2dfa1` is unaffected; positional access
    such as `result[[1]]` is not).
  - `EF2dfa()`, `EFdcca()`, `covF2dfa()` and `covFdcca()` are deprecated in
    favor of `F2dfaE()`, `FdccaE()`, `F2dfaCov()` and `FdccaCov()`
    (renamed for naming-convention consistency); the old names still work
    but emit a deprecation warning on every call.

## New features

* **Unified estimation API (`estimate()`):** Computes, from one or more time
  series, the memory parameters $d_k \in (-1/2, 1/2)$ and innovation
  variances $S_k^\varepsilon$ for every series (`type = "marginal"`) and,
  additionally, the innovation cross-covariances $S_{12}^\varepsilon$ for
  every pair (`type = "joint"`), together with the underlying
  DFA/DCCA/$\rho_{\mathrm{DCCA}}$ fluctuation functions for any detrending
  order $\nu \ge 0$. Estimates of $d_k$ outside $(-1/2, 1/2)$ are retained
  untruncated, while `Seps`/`S12eps` are set to `NA` with a warning.

* **Parametric bootstrap API (`bootstrap()`, `boot.control()`):** Runs the
  parametric bootstrap of Prass and Pumi (2026) directly on an `estimate()`
  result for any detrending order $\nu \ge 0$, automatically dispatching to:
  - `boot.dS()` for the marginal parameters of any number of series;
  - `boot.dS12()`, the bivariate bootstrap, for a joint analysis of exactly
    two series (all five parameters re-estimated on every replication);
  - the two-stage procedure (`boot.dS()` for the marginals, then
    `boot.S12()` for every pair with the marginals held fixed) for a joint
    analysis of more than two series.

  `boot.control()` centralizes and validates the bootstrap configuration
  (window sizes, detrending order, overlap, ARFIMA truncation order, number
  of replications, parallel processing, progress reporting and random seed).
  Pairs violating the Cauchy-Schwarz inequality $|S_{12}| \le \sqrt{S_1 S_2}$
  are automatically excluded, with a warning, and replications yielding
  $\hat{d}_k \notin (-1/2, 1/2)$ or $S_k^\varepsilon \le 0$ are discarded.

* **`update()` methods (`update.marginal_estimates_boot`,
  `update.joint_estimates_boot`):** Implement the zero-in-confidence-interval
  restriction of Prass and Pumi (2026): parameters whose bootstrap CI
  contains zero are set to zero and the dependent parameters are
  re-estimated, with the option to rerun the affected bootstrap
  distributions and, for a joint analysis, to impose the restrictions
  sequentially or simultaneously.

* **`print()`/`summary()` methods** for every object returned by
  `estimate()`, `bootstrap()` and `update()`, reporting the point estimates,
  bootstrap mean/standard error/percentile confidence intervals and,
  optionally, the point estimates alongside the bootstrap summaries for the
  raw DFA/DCCA/$\rho_{\mathrm{DCCA}}$ curves (aligned by `m` with `NA` where
  estimation and bootstrap window grids do not overlap).

* **ARFIMA simulation and theoretical-properties functions**
  (`arfima.sim()`, `arfima.expansion()`, `arfima.Pi()`, `arfima.acf()`,
  `arfima.ccf()`, with `print()`/`plot()` methods), supporting the full
  stationary range $d_k \in (-1, 1/2)$ and radix-2 FFT convolution in
  `arfima.sim()`.

* **Asymptotic limit functions** (`F2dfaLim()`, `FdccaLim()`, `rhoLim()`),
  providing the $m \to \infty$ approximations directly from the ARFIMA
  parameters without building a covariance matrix. Supports any detrending
  order $\nu \ge 0$ (via exact shifted Legendre evaluation of
  $C_\nu(d_1, d_2)$) and all stationary regimes $d_k \in (-1, 1/2)$
  (power-law scaling for $d_k + d_l > -1$, logarithmic scaling for
  $d_k + d_l = -1$, finite constant limits for $d_k + d_l < -1$, and the
  $\operatorname{sign}(d_1 + 1/2) = \operatorname{sign}(d_2 + 1/2)$ indicator
  in `rhoLim()`).

* **New vignette:** `vignette("DCCA-introduction")`, walking through every
  exported function, from ARFIMA simulation and the low-level DFA/DCCA
  statistics to the full estimate/bootstrap/update workflow.

## Changes and improvements

* Renamed `covF2dfa()`/`covFdcca()` to `F2dfaCov()`/`FdccaCov()` for
  consistency with the naming convention used throughout the package
  (`covF2dfa` and `covFdcca` are kept as deprecated aliases).
* Replaced Vandermonde/LU matrix inversion in `Pm()`, `Qm()`, and `Km()`
  with a closed-form centrosymmetric expression for $\nu = 0$ and a two-pass
  Modified Gram-Schmidt orthonormal polynomial basis for $\nu > 0$, preventing
  numerical ill-conditioning at large $m$ or $\nu$.
* Improved runtime performance across the Fortran and R codebase:
  $O(n m (\nu + 2))$ empirical evaluation in `F2dfa()`/`Fdcca()`, $O(m^2)$
  `Km()`, an $O(m)$ Toeplitz fast path in `F2dfaE()`/`FdccaE()`/`rhoE()`
  for $\nu = 0$, Kronecker-free contractions in `F2dfaCov()`/`FdccaCov()`,
  and pre-allocated replication binding in the bootstrap engine.
* Modularized the Fortran backend into `src/00_kinds.f90`–`src/99_interface.f90`.

## Bug fixes

* Fixed a bug where passing a vector of integer values to the DFA and DCCA
  functions would return random results.

## Documentation and maintenance

* Replaced the arXiv reference by the published JMVA (2021) paper, added
  the forthcoming Paper 2 reference, and changed `y` to `x` in the DFA/DCCA
  functions to match the notation of the published paper.
* Moved `inst/NEWS.md` and `inst/README.md` to `NEWS.md` and `README.md` in
  the package root and expanded `README.md`.
* Improved help files throughout, added comments to internal R and Fortran
  routines, and added a `testthat` test suite.

# DCCA 0.1.1 (2020-01-01)

* Minor fix.
* Fixed typos and examples.

# DCCA 0.1.0 (2019-12-16)

* First version (submission date: 2019-12-16).
