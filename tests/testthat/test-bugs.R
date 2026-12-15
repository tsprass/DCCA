test_that("arfima.sim matches direct MA(inf) convolution with d, ar, ma", {
  set.seed(42)
  n <- 80
  trunc <- 500
  d <- 0.25
  ar <- c(0.4, -0.2)
  ma <- c(0.3, 0.15)
  innov <- rnorm(n + trunc + 1)

  x_sim <- arfima.sim(n = n, d = d, ar = ar, ma = ma, trunc = trunc, innov = innov)
  psi <- arfima.expansion(ar = ar, ma = ma, d = d, trunc = trunc)
  x_ref <- arfima.sim(n = n, psi = psi, innov = innov)

  expect_equal(x_sim, x_ref, tolerance = 1e-12)
})

test_that("arfima.acf and arfima.ccf scale all lags by tau12 for pure MA(q)", {
  ma1 <- c(0.6, -0.3)
  ma2 <- c(-0.2, 0.5, 0.1)
  var_innov <- 2.5
  cov_innov <- -1.7

  # Univariate MA(2)
  acf_out <- arfima.acf(lag.max = 4, ma = ma1, d = 0, var.innov = var_innov)$acf
  th1 <- c(1, ma1)
  acf_ref <- vapply(0:4, function(h) {
    idx <- 0:(length(th1) - 1 - h)
    if (h >= length(th1)) return(0)
    var_innov * sum(th1[idx + 1] * th1[idx + 1 + h])
  }, numeric(1))
  expect_equal(acf_out, acf_ref, tolerance = 1e-12)

  # Bivariate MA(2) and MA(3)
  ccf_out <- arfima.ccf(lag.max = 4, ma1 = ma1, ma2 = ma2, d1 = 0, d2 = 0,
                        cov.innov = cov_innov)$ccf
  th2 <- c(1, ma2)
  ccf_ref <- vapply(-4:4, function(h) {
    val <- 0
    for (i in seq_along(th1)) {
      j <- i + h
      if (j >= 1 && j <= length(th2)) val <- val + th1[i] * th2[j]
    }
    cov_innov * val
  }, numeric(1))
  expect_equal(ccf_out, ccf_ref, tolerance = 1e-12)
})

test_that("arfima.ccf for asymmetric ARMA(1,1) matches MA(inf) expansion", {
  ar1 <- 0.6
  ma1 <- 0.3
  ar2 <- -0.4
  ma2 <- 0.7
  cov_innov <- 0.8
  lag_max <- 5

  ccf_out <- arfima.ccf(
    lag.max = lag_max,
    ar1 = ar1, ma1 = ma1, d1 = 0,
    ar2 = ar2, ma2 = ma2, d2 = 0,
    cov.innov = cov_innov
  )$ccf

  trunc <- 500
  psi1 <- arfima.expansion(ar = ar1, ma = ma1, d = 0, trunc = trunc)
  psi2 <- arfima.expansion(ar = ar2, ma = ma2, d = 0, trunc = trunc)
  ccf_ref <- vapply((-lag_max):lag_max, function(h) {
    if (h >= 0) {
      cov_innov * sum(psi1[1:(trunc + 1 - h)] * psi2[(1 + h):(trunc + 1)])
    } else {
      hh <- -h
      cov_innov * sum(psi1[(1 + hh):(trunc + 1)] * psi2[1:(trunc + 1 - hh)])
    }
  }, numeric(1))

  expect_equal(ccf_out, ccf_ref, tolerance = 1e-10)
})

test_that("rhoLim respects sign(Psi_12) when d1 = d2 = 0", {
  rho_neg <- rhoLim(
    d1 = 0, d2 = 0,
    ma1 = -1.5, ma2 = 0.2,
    var.innov1 = 1, var.innov2 = 1,
    cov.innov = 0.8, only.rho = TRUE
  )
  expect_equal(as.numeric(rho_neg), -0.8, tolerance = 1e-12)

  rho_pos <- rhoLim(
    d1 = 0, d2 = 0,
    ma1 = 0.5, ma2 = 0.2,
    var.innov1 = 1, var.innov2 = 1,
    cov.innov = 0.8, only.rho = TRUE
  )
  expect_equal(as.numeric(rho_pos), 0.8, tolerance = 1e-12)
})
