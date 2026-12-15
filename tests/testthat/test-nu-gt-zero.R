test_that("Pm is symmetric, idempotent, and has trace nu + 2 for large m and nu <= 5", {
  m <- 300
  for (nu in 0:5) {
    P <- Pm(m = m, nu = nu)
    expect_equal(P, t(P), tolerance = 1e-13)
    expect_equal(P %*% P, P, tolerance = 1e-12)
    expect_equal(sum(diag(P)), nu + 2, tolerance = 1e-12)
  }
})

test_that("F2dfa and Fdcca are invariant to polynomial trends of degree nu", {
  set.seed(123)
  n <- 300
  t_idx <- seq_len(n) / n
  x1 <- rnorm(n)
  x2 <- 0.7 * x1 + rnorm(n, sd = 0.5)

  for (nu in 0:2) {
    trend1 <- if (nu == 0) rep(3.5, n) else 3.5 + 2.1 * t_idx^nu
    trend2 <- if (nu == 0) rep(-1.2, n) else -1.2 - 1.4 * t_idx^nu
    ms <- c(10, 25, 50)
    expect_equal(
      F2dfa(x1 + trend1, m = ms, nu = nu),
      F2dfa(x1, m = ms, nu = nu),
      tolerance = 1e-10
    )
    expect_equal(
      Fdcca(x1 + trend1, x2 + trend2, m = ms, nu = nu),
      Fdcca(x1, x2, m = ms, nu = nu),
      tolerance = 1e-10
    )
  }
})

test_that("F2dfaLim matches F2dfaE for nu = 0, 1, 2 at large m", {
  m <- 400
  for (nu in 0:2) {
    for (d in c(-0.25, 0, 0.3)) {
      acf_vals <- arfima.acf(lag.max = m, d = d)$acf
      G <- stats::toeplitz(acf_vals)
      e_val <- as.numeric(F2dfaE(m = m, nu = nu, G = G))
      lim_val <- as.numeric(F2dfaLim(m = m, d = d, nu = nu))
      rel_err <- abs(e_val - lim_val) / lim_val
      tol <- if (d < 0) 0.08 else 0.02
      expect_lt(rel_err, tol)
    }
  }

  # K_nu = F2dfaLim(m = 1, d = 0, nu = nu) is positive and decreases with nu
  k0 <- as.numeric(F2dfaLim(m = 10, d = 0, nu = 0)) / 10
  k1 <- as.numeric(F2dfaLim(m = 10, d = 0, nu = 1)) / 10
  k2 <- as.numeric(F2dfaLim(m = 10, d = 0, nu = 2)) / 10
  expect_equal(k0, 1 / 15, tolerance = 1e-13)
  expect_gt(k1, 0)
  expect_gt(k2, 0)
  expect_lt(k1, k0)
  expect_lt(k2, k1)
})

test_that("FdccaLim and rhoLim work for nu > 0 and match rhoE at large m", {
  m <- 400
  d1 <- 0.35
  d2 <- -0.15
  cov_innov <- 0.8

  G1 <- stats::toeplitz(arfima.acf(lag.max = m, d = d1)$acf)
  G2 <- stats::toeplitz(arfima.acf(lag.max = m, d = d2)$acf)
  ccf_vals <- arfima.ccf(lag.max = m, d1 = d1, d2 = d2, cov.innov = cov_innov)$ccf
  # Gamma_12[i, j] = gamma_12(j - i)
  idx <- outer(seq_len(m + 1), seq_len(m + 1), function(i, j) j - i + m + 1)
  G12 <- matrix(ccf_vals[idx], nrow = m + 1, ncol = m + 1)

  for (nu in 1:2) {
    re <- rhoE(m = m, nu = nu, G1 = G1, G2 = G2, G12 = G12, only.rho = TRUE)
    rl <- rhoLim(m = m, d1 = d1, d2 = d2, cov.innov = cov_innov, only.rho = TRUE, nu = nu)
    expect_lt(abs(as.numeric(re) - as.numeric(rl)), 0.02)
  }

  # rhoLim differs between nu = 0 and nu = 1 when d1 != d2, and equals cov_innov when d1 == d2
  r0 <- as.numeric(rhoLim(m = 100, d1 = d1, d2 = d2, cov.innov = cov_innov, only.rho = TRUE, nu = 0))
  r1 <- as.numeric(rhoLim(m = 100, d1 = d1, d2 = d2, cov.innov = cov_innov, only.rho = TRUE, nu = 1))
  expect_false(isTRUE(all.equal(r0, r1, tolerance = 1e-4)))
  expect_equal(
    as.numeric(rhoLim(m = 100, d1 = 0.25, d2 = 0.25, cov.innov = cov_innov, only.rho = TRUE, nu = 2)),
    cov_innov,
    tolerance = 1e-12
  )
})

test_that("estimate() and update() recover Seps and S12eps accurately with nu > 0", {
  set.seed(2026)
  n <- 5000
  z1 <- rnorm(n)
  z2 <- rnorm(n)
  rho <- 0.7
  x <- cbind(X1 = z1, X2 = rho * z1 + sqrt(1 - rho^2) * z2)

  est <- estimate(x, type = "joint", m = seq(50, 250, by = 25), nu = 1)
  expect_equal(unname(est$d), c(0, 0), tolerance = 0.08)
  expect_equal(unname(est$Seps), c(1, 1), tolerance = 0.25)
  expect_equal(unname(est$S12eps), rho, tolerance = 0.15)

  # update under d = 0 restriction uses C_nu(0, 0) for nu = 1
  upd <- DCCA:::.update.estimates_d0(est, c("X1", "X2"))
  expect_equal(unname(upd$d), c(0, 0))
  expect_equal(unname(upd$Seps), c(1, 1), tolerance = 0.12)
})
