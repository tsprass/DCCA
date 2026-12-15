# DCCA: map of the code

This file documents the architecture of the `DCCA` package, how R functions map
to the Fortran modules, and how the implementation aligns with the theory in:

- **Paper 1 (JMVA 2021):** Prass, T.S. and Pumi, G. (2021). *On the behavior of
  the DFA and DCCA in trend-stationary processes*, Journal of Multivariate
  Analysis, 182, 104703.
- **Paper 2 (2026):** Prass, T.S. and Pumi, G. (2026). *DFA and DCCA beyond
  short memory: asymptotics and bootstrap inference for bivariate
  trend-stationary processes* (`Overleaf/DCCA/Paper 2/paper.tex`).

## Layers

```
R user level     F2dfa(), Fdcca(), rhodcca(), dfadcca.multi(),
                 F2dfaE(), FdccaE(), rhoE(), F2dfaCov(), FdccaCov(),
                 F2dfaLim(), FdccaLim(), rhoLim(),
                 arfima.*(), estimate(), bootstrap(), update()
      |          (input checks, S3 methods, bootstrap orchestration)
C registration   src/DCCA_init.c: R_registerRoutines(), R_useDynamicSymbols(FALSE)
      |
Fortran entry    src/99_interface.f90 (external F77-callable wrappers)
      |
Fortran modules  kinds -> fft -> matrices -> arfima -> dfadcca / expectation / asymptotics
```

## R files (`R/`)

| File | Contents |
|---|---|
| `dcca.R` | package documentation (`useDynLib`) |
| `dcca_matrices.R` | `Jn()`, `Pm()`, `Qm()`, `Km()`, `Kkronm()` |
| `dcca_detrended.R` | `F2dfa()`, `Fdcca()`, `rhodcca()`, `dfadcca.multi()` |
| `dcca_expectation.R` | `F2dfaE()`, `FdccaE()`, `rhoE()`, `F2dfaCov()`, `FdccaCov()`, deprecated aliases |
| `dcca_asymptotics.R` | `F2dfaLim()`, `FdccaLim()`, `rhoLim()` (supporting any $\nu \ge 0$ and $d_k \in (-1, 1/2)$) |
| `arfima_main.R` | `arfima.expansion()`, `arfima.Pi()`, `arfima.sim()`, `arfima.acf()`, `arfima.ccf()`, S3 `print`/`plot` |
| `estimates_main.R`, `estimates_internals.R` | `estimate()`, `.Cfunc()` via `cfuncnu`, `print`/`summary` |
| `main_boot.R`, `boot_internals.R`, `bootstrap_main.R` | `boot.control()`, `boot.dS()`, `boot.S12()`, `boot.dS12()`, `bootstrap()`, `update()` |
| `internals_misc.R`, `zzz.R` | validation helpers, `.Cfunc()`, `.onAttach()` |

## Fortran modules (`src/`, compiled in this order)

| File | Module | Contents | Paper reference |
|---|---|---|---|
| `00_kinds.f90` | `dcca_kinds` | `dp`, `pi` | |
| `01_fft.f90` | `dcca_fft` | radix-2 Cooley-Tukey FFT (`fft_radix2`) | |
| `02_matrices.f90` | `dcca_matrices` | `cumsum`, `J`, `P` (closed form for $\nu=0$; orthonormal basis $U$ for $\nu>0$), `Q`, $O(m^2)$ `K`, `Kkron` | Paper 1; Paper 2 Sec. 2.1 |
| `03_arfima.f90` | `dcca_arfima` | $\pi_j$, $\psi_j$, $\Pi(\ell_1,\ell_2)$, FFT-accelerated `arfimaSimRep`, exact/truncated `arfimaccf` | Paper 2 Sec. 3.3, App. B |
| `04_dfadcca.f90` | `dcca_dfadcca` | `Fm` ($O(nm(\nu+2))$ via orthonormal basis $U$), `dfadcca` | Paper 2 Sec. 2.1 |
| `05_expectation.f90` | `dcca_expectation` | `Em` ($O(m^2)$), `Expectms` ($O(m)$ Toeplitz fast path for $\nu=0$), Kronecker-free `Covamh` & `CovFms` | Paper 2 Lemma 2.1, Eq. (4), Lemma 2.2 |
| `06_asymptotics.f90` | `dcca_asymptotics` | `eval_cfunc_nu` (shifted Legendre expansion of $\Phi_\nu$), `eval_neg_regime_const`, `fdlim` across $d_k \in (-1, 1/2)$ | Paper 2 Thm. 2.1, Cor. 2.1, Cor. 3.2, Cor. 3.3 |
| `99_interface.f90` | (entry points) | F77-callable wrappers matching `src/DCCA_init.c` | |

## Conventions

- **Memory parameter ranges:**
  - `arfima.*()` and `F2dfaLim()`/`FdccaLim()`/`rhoLim()` support the full Hypothesis **M1** range $d_k \in (-1, 1/2)$, covering power-law ($d_k+d_l > -1$), logarithmic ($d_k+d_l = -1$), and bounded ($d_k+d_l < -1$) regimes plus the $\operatorname{sign}(d_1+1/2) = \operatorname{sign}(d_2+1/2)$ indicator.
  - `estimate()` and `bootstrap()` require $-1/2 < d_k < 1/2$: power-law scaling fails for $d_k \le -1/2$. `estimate()` never truncates $\hat{d}_k$, warns when $\hat{d}_k \notin (-1/2, 1/2)$, and sets $\hat{S}^\epsilon_{kk}$ / affected $\hat{S}^\epsilon_{12}$ to `NA`. Bootstrap entry functions exclude/reject series outside $(-1/2, 1/2)$.
- **Detrending order $\nu \ge 0$:** supported across all functions, including `F2dfaLim`/`FdccaLim`/`rhoLim`, `estimate()`, `bootstrap()`, and `update()`.
- **No OpenMP:** Fortran core is 100% sequential; optional parallel bootstrap runs at the R level via `boot.control(parallel = TRUE)`.

## Checking a change

```r
# Run unit tests
# (from tests/ with DCCA installed)
Rscript testthat.R

# Full CRAN check
R CMD build . && R CMD check --no-manual --as-cran DCCA_*.tar.gz
```
