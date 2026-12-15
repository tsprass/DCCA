test_that("Fm with orthonormal basis U matches explicit Qm reference", {
  set.seed(11)
  n <- 120
  x1 <- rnorm(n)
  x2 <- 0.6 * x1 + rnorm(n, sd = 0.8)
  R1 <- cumsum(x1)
  R2 <- cumsum(x2)
  ms <- c(8, 15, 30)

  ref_calc <- function(m, nu, overlap) {
    Q <- Qm(m = m, nu = nu)
    starts <- if (overlap) seq_len(n - m) else seq(1, n - m, by = m + 1)
    f1 <- numeric(length(starts))
    f2 <- numeric(length(starts))
    f12 <- numeric(length(starts))
    for (k in seq_along(starts)) {
      i <- starts[k]
      e1 <- Q %*% R1[i:(i + m)]
      e2 <- Q %*% R2[i:(i + m)]
      f1[k] <- sum(e1^2) / m
      f2[k] <- sum(e2^2) / m
      f12[k] <- sum(e1 * e2) / m
    }
    c(f1 = mean(f1), f2 = mean(f2), f12 = mean(f12), rho = mean(f12) / sqrt(mean(f1) * mean(f2)))
  }

  for (overlap in c(TRUE, FALSE)) {
    for (nu in 0:2) {
      res <- dfadcca.multi(cbind(X1 = x1, X2 = x2), m = ms, nu = nu, overlap = overlap)
      for (im in seq_along(ms)) {
        ref <- ref_calc(ms[im], nu, overlap)
        expect_equal(unname(res$F2dfa[im, 1]), unname(ref["f1"]), tolerance = 1e-11)
        expect_equal(unname(res$F2dfa[im, 2]), unname(ref["f2"]), tolerance = 1e-11)
        expect_equal(unname(res$Fdcca[im, 1]), unname(ref["f12"]), tolerance = 1e-11)
        expect_equal(unname(res$rhodcca[im, 1]), unname(ref["rho"]), tolerance = 1e-11)
      }
    }
  }
})

test_that("arfima.sim FFT path matches direct convolution in R", {
  set.seed(2027)
  # Direct small path (trunc <= 64)
  psi_s <- arfima.expansion(d = 0.25, ar = 0.3, ma = -0.2, trunc = 20)
  eps_s <- rnorm(50 + 20 + 1)
  sim_s <- arfima.sim(n = 50, psi = psi_s, innov = eps_s)
  ref_s <- vapply(1:50, function(t) sum(psi_s * eps_s[(t + 21):(t + 1)]), numeric(1))
  expect_equal(sim_s, ref_s, tolerance = 1e-12)

  # FFT path (trunc > 64 and n * (trunc + 1) > 8192)
  trunc <- 2000
  n <- 300
  psi_l <- arfima.expansion(d = 0.35, ar = -0.4, ma = 0.2, trunc = trunc)
  eps_l <- rnorm(n + trunc + 1)
  sim_l <- arfima.sim(n = n, psi = psi_l, innov = eps_l)
  ref_l <- vapply(1:n, function(t) sum(psi_l * eps_l[(t + trunc + 1):(t + 1)]), numeric(1))
  expect_equal(sim_l, ref_l, tolerance = 1e-11)
})

test_that("bootstrap pre-allocation works for n_boot = 1 and n_boot = 4", {
  ctrl1 <- boot.control(m = c(10, 20), n_boot = 1, parallel = FALSE, report = FALSE, trunc = 200)
  b1 <- boot.dS(n = 150, d = c(X1 = 0.1, X2 = -0.1), Seps = c(X1 = 1, X2 = 1), boot_control = ctrl1)
  expect_equal(dim(b1$d), c(1, 2))
  expect_equal(colnames(b1$d), c("X1", "X2"))

  ctrl4 <- boot.control(m = c(10, 20), n_boot = 4, parallel = FALSE, report = FALSE, trunc = 200)
  b4 <- boot.dS12(n = 150, d = c(0.1, -0.1), Seps = c(1, 1), S12eps = 0.3, boot_control = ctrl4)
  expect_equal(dim(b4$d), c(4, 2))
  expect_length(b4$S12eps, 4)
})
