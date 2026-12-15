test_that("arfima functions support d in (-1, 1/2) and reject d <= -1 or d >= 0.5", {
  expect_true(is.numeric(arfima.Pi(1, 2, d1 = -0.75, d2 = -0.5)))
  expect_length(arfima.expansion(d = -0.8, trunc = 20), 21)
  expect_length(arfima.acf(lag.max = 10, d = -0.75)$acf, 11)
  expect_length(arfima.ccf(lag.max = 10, d1 = -0.75, d2 = -0.5, cov.innov = 0.5)$ccf, 21)

  set.seed(1)
  innov <- rnorm(100 + 200 + 1)
  expect_length(arfima.sim(n = 100, d = -0.75, trunc = 200, innov = innov), 100)

  expect_error(arfima.Pi(0, 1, d1 = -1.0, d2 = 0))
  expect_error(arfima.Pi(0, 1, d1 = -1.2, d2 = 0))
  expect_error(arfima.Pi(0, 1, d1 = 0.5, d2 = 0))
  expect_error(arfima.acf(lag.max = 5, d = -1.0))
  expect_error(arfima.acf(lag.max = 5, d = 0.5))
})

test_that("F2dfaLim covers d = -0.5 (log) and d < -0.5 (constant) for any nu", {
  ms <- c(100, 200, 400)
  for (nu in 0:2) {
    # d = -0.5: (S_eps / pi) * log(m)
    lim_half <- as.numeric(F2dfaLim(m = ms, d = -0.5, var.innov = 2.0, nu = nu))
    expect_equal(lim_half, (2.0 / pi) * log(ms), tolerance = 1e-12)
  }

  # d = -0.75: positive constant matching F2dfaE at m = 400
  m <- 400
  acf_vals <- arfima.acf(lag.max = m, d = -0.75, var.innov = 1.5)$acf
  G <- stats::toeplitz(acf_vals)
  lim_const0 <- as.numeric(F2dfaLim(m = c(200, 400), d = -0.75, var.innov = 1.5, nu = 0))
  lim_const1 <- as.numeric(F2dfaLim(m = c(200, 400), d = -0.75, var.innov = 1.5, nu = 1))
  expect_equal(lim_const0[1], lim_const0[2], tolerance = 1e-12)
  expect_equal(lim_const0, lim_const1, tolerance = 1e-12)
  expect_gt(lim_const0[1], 0)
  e_val <- as.numeric(F2dfaE(m = m, nu = 0, G = G))
  expect_lt(abs(e_val - lim_const0[2]) / lim_const0[2], 0.08)
})

test_that("FdccaLim covers d1 + d2 = -1 (logarithmic) and d1 + d2 < -1 (constant)", {
  ms <- c(100, 200)
  # d1 + d2 = -1: -pi^{-1} sin(pi d1) S12_eps log(m)
  lim_log <- as.numeric(FdccaLim(
    m = ms, d1 = -0.3, d2 = -0.7, cov.innov = 0.8, nu = 1
  ))
  expect_equal(lim_log, -(sin(pi * (-0.3)) / pi) * 0.8 * log(ms), tolerance = 1e-12)

  # d1 + d2 < -1: matches FdccaE at m = 400
  m <- 400
  d1 <- -0.7
  d2 <- -0.8
  cov_innov <- 0.8
  ccf_vals <- arfima.ccf(lag.max = m, d1 = d1, d2 = d2, cov.innov = cov_innov)$ccf
  idx <- outer(seq_len(m + 1), seq_len(m + 1), function(i, j) j - i + m + 1)
  G12 <- matrix(ccf_vals[idx], nrow = m + 1, ncol = m + 1)
  e12 <- as.numeric(FdccaE(m = m, nu = 0, G = G12))
  l12 <- as.numeric(FdccaLim(m = m, d1 = d1, d2 = d2, cov.innov = cov_innov, nu = 0))
  expect_lt(abs(e12 - l12) / abs(l12), 0.08)
})

test_that("rhoLim implements sign(H1) == sign(H2) indicator across all regimes", {
  # Opposite signs -> 0
  expect_equal(as.numeric(rhoLim(m = 100, d1 = 0.2, d2 = -0.7, cov.innov = 0.8, only.rho = TRUE)), 0)
  # One at -0.5 (H=0), other > -0.5 (H>0) -> 0
  expect_equal(as.numeric(rhoLim(m = 100, d1 = -0.5, d2 = 0.2, cov.innov = 0.8, only.rho = TRUE)), 0)
  # Both at -0.5 -> sign(Psi_12) * rho_eps
  expect_equal(as.numeric(rhoLim(m = 100, d1 = -0.5, d2 = -0.5, cov.innov = 0.6, only.rho = TRUE)), 0.6, tolerance = 1e-12)
  # Both < -0.5 and equal -> rho_eps
  expect_equal(as.numeric(rhoLim(m = 100, d1 = -0.75, d2 = -0.75, cov.innov = 0.6, only.rho = TRUE)), 0.6, tolerance = 1e-12)

  # Both < -0.5 and unequal: matches rhoE at m = 400
  m <- 400
  d1 <- -0.7
  d2 <- -0.8
  cov_innov <- 0.8
  G1 <- stats::toeplitz(arfima.acf(lag.max = m, d = d1)$acf)
  G2 <- stats::toeplitz(arfima.acf(lag.max = m, d = d2)$acf)
  ccf_vals <- arfima.ccf(lag.max = m, d1 = d1, d2 = d2, cov.innov = cov_innov)$ccf
  idx <- outer(seq_len(m + 1), seq_len(m + 1), function(i, j) j - i + m + 1)
  G12 <- matrix(ccf_vals[idx], nrow = m + 1, ncol = m + 1)
  re <- as.numeric(rhoE(m = m, nu = 0, G1 = G1, G2 = G2, G12 = G12, only.rho = TRUE))
  rl <- as.numeric(rhoLim(m = m, d1 = d1, d2 = d2, cov.innov = cov_innov, only.rho = TRUE))
  expect_lt(abs(re - rl), 0.03)
})

test_that("M2-M3 root checks work as specified in Paper 2", {
  # M3: MA root on unit circle rejected in F2dfaLim/FdccaLim/rhoLim
  expect_error(F2dfaLim(m = 10, d = 0.2, ma = -1))
  expect_error(F2dfaLim(m = 10, d = 0.2, ma = c(0, 1)))

  # Common roots between AR and MA warn rather than error
  expect_warning(arfima.acf(lag.max = 5, ar = 0.5, ma = -0.5, d = 0.1))
})

test_that("estimate() and bootstrap() enforce -0.5 < d < 0.5 boundary cleanly", {
  # Construct a synthetic Fs object where series Anti has d_hat <= -0.5 (slope <= 0)
  ms <- c(10, 20, 40, 80)
  Fs_mock <- structure(
    list(
      m = ms,
      F2dfa = cbind(Anti = c(1.0, 0.9, 0.8, 0.7), WN = ms / 15),
      Fdcca = cbind(Anti_WN = c(0.2, 0.15, 0.1, 0.05))
    ),
    series_names = c("Anti", "WN"),
    n = 1000L,
    nu = 0L,
    overlap = TRUE,
    type = c("dfa", "dcca")
  )

  expect_warning(
    est <- DCCA:::.estimate.all(Fs_mock)
  )
  expect_lte(est$d["Anti"], -0.5)
  expect_true(is.na(est$Seps["Anti"]))
  expect_false(is.na(est$Seps["WN"]))
  expect_true(is.na(est$S12eps["Anti_WN"]))

  # Bootstrap entry validation rejects d <= -0.5 and d >= 0.5
  expect_error(boot.dS12(n = 200, d = c(-0.5, 0.1), Seps = c(1, 1), S12eps = 0.2))
  expect_error(boot.dS12(n = 200, d = c(0.5, 0.1), Seps = c(1, 1), S12eps = 0.2))
  expect_error(suppressWarnings(boot.dS(n = 200, d = c(-0.6), Seps = c(1))))
  expect_error(suppressWarnings(boot.S12(
    n = 200, d = c(X1 = -0.5, X2 = 0.1), Seps = c(X1 = 1, X2 = 1), S12eps = c(X1_X2 = 0.2)
  )))
})
