test_that("Km O(m^2) matches explicit t(J) %*% Q %*% J", {
  for (m in c(10, 50)) {
    J <- Jn(m + 1)
    for (nu in 0:2) {
      Q <- Qm(m = m, nu = nu)
      K_fast <- Km(m = m, nu = nu)
      K_ref <- t(J) %*% Q %*% J
      expect_equal(K_fast, K_ref, tolerance = 1e-12)
    }
  }
})

test_that("F2dfaE, FdccaE, and rhoE match tr(K G) / m for Toeplitz and non-Toeplitz G", {
  ms <- c(5, 12, 25)
  mmax <- max(ms)

  # Toeplitz (stationary) case
  G1 <- stats::toeplitz(arfima.acf(lag.max = mmax, d = 0.3)$acf)
  G2 <- stats::toeplitz(arfima.acf(lag.max = mmax, d = -0.2)$acf)
  ccf_vals <- arfima.ccf(lag.max = mmax, d1 = 0.3, d2 = -0.2, cov.innov = 0.6)$ccf
  idx <- outer(seq_len(mmax + 1), seq_len(mmax + 1), function(i, j) j - i + mmax + 1)
  G12 <- matrix(ccf_vals[idx], nrow = mmax + 1, ncol = mmax + 1)

  for (nu in 0:2) {
    res <- rhoE(m = ms, nu = nu, G1 = G1, G2 = G2, G12 = G12)
    ref1 <- vapply(ms, function(m) sum(diag(Km(m, nu) %*% G1[1:(m + 1), 1:(m + 1)])) / m, numeric(1))
    ref2 <- vapply(ms, function(m) sum(diag(Km(m, nu) %*% G2[1:(m + 1), 1:(m + 1)])) / m, numeric(1))
    ref12 <- vapply(ms, function(m) sum(diag(Km(m, nu) %*% G12[1:(m + 1), 1:(m + 1)])) / m, numeric(1))
    expect_equal(res$F2dfa1, ref1, tolerance = 1e-12)
    expect_equal(res$F2dfa2, ref2, tolerance = 1e-12)
    expect_equal(res$Fdcca, ref12, tolerance = 1e-12)
    expect_equal(res$rhodcca, ref12 / sqrt(ref1 * ref2), tolerance = 1e-12)
  }

  # Non-Toeplitz (non-stationary) case
  w <- seq(1, 2, length.out = mmax + 1)
  G_nt <- outer(w, w) * G1
  for (nu in 0:1) {
    e_nt <- as.numeric(F2dfaE(m = ms, nu = nu, G = G_nt))
    ref_nt <- vapply(ms, function(m) sum(diag(Km(m, nu) %*% G_nt[1:(m + 1), 1:(m + 1)])) / m, numeric(1))
    expect_equal(e_nt, ref_nt, tolerance = 1e-12)
  }
})

test_that("F2dfaCov and FdccaCov without Kronecker match explicit Kkronm formula", {
  m <- 4
  h_vals <- c(0, 2)
  # Build full stationary covariance matrices up to max_dim = (m+1)*(max(h)+1)
  max_dim <- (m + 1) * (max(h_vals) + 1)
  acf1 <- arfima.acf(lag.max = max_dim, d = 0.25)$acf
  acf2 <- arfima.acf(lag.max = max_dim, d = -0.15)$acf
  ccf12 <- arfima.ccf(lag.max = max_dim, d1 = 0.25, d2 = -0.15, cov.innov = 0.7)$ccf
  G1 <- stats::toeplitz(acf1[1:max_dim])
  G2 <- stats::toeplitz(acf2[1:max_dim])
  idx <- outer(seq_len(max_dim), seq_len(max_dim), function(i, j) j - i + max_dim + 1)
  G12 <- matrix(ccf12[idx], nrow = max_dim, ncol = max_dim)

  set.seed(99)
  nrowGleft <- m + 1
  ncolGleft <- max_dim
  nCum <- nrowGleft * ncolGleft
  M_rand <- matrix(rnorm(nCum^2, sd = 0.05), nrow = nCum, ncol = nCum)
  Cum1 <- M_rand + t(M_rand)
  Cum2 <- 0.5 * Cum1
  Cum12 <- 0.3 * Cum1

  for (overlap in c(TRUE, FALSE)) {
    for (nu in 0:1) {
      K <- Km(m = m, nu = nu)
      # Without cumulants
      cov_g1 <- F2dfaCov(m = m, nu = nu, h = h_vals, overlap = overlap, G = G1)
      cov_g12 <- FdccaCov(m = m, nu = nu, h = h_vals, overlap = overlap, G1 = G1, G2 = G2, G12 = G12)
      # With cumulants
      cov_c1 <- F2dfaCov(m = m, nu = nu, h = h_vals, overlap = overlap, G = G1, Cumulants = Cum1)
      cov_c12 <- FdccaCov(
        m = m, nu = nu, h = h_vals, overlap = overlap,
        G1 = G1, G2 = G2, G12 = G12, Cumulants = Cum12
      )

      for (ih in seq_along(h_vals)) {
        h <- h_vals[ih]
        mm <- (m + 1) * (h + 1) - m * h * overlap
        Kkron <- Kkronm(m = m, h = h, overlap = overlap, K = K)

        G1_0h <- G1[1:(m + 1), (mm - m):mm]
        G2_0h <- G2[1:(m + 1), (mm - m):mm]
        p2_1 <- sum(diag(K %*% G1_0h %*% K %*% t(G1_0h)))
        ref_g1 <- 2 * p2_1 / m^2
        expect_equal(as.numeric(cov_g1[1, ih]), ref_g1, tolerance = 1e-12)

        G12_0h <- G12[1:(m + 1), (mm - m):mm]
        G12_h0 <- G12[(mm - m):mm, 1:(m + 1)]
        p2_12 <- sum(diag(K %*% G1_0h %*% K %*% t(G2_0h)))
        p3_12 <- sum(diag(K %*% G12_0h %*% K %*% G12_h0))
        ref_g12 <- (p2_12 + p3_12) / m^2
        expect_equal(as.numeric(cov_g12[1, ih]), ref_g12, tolerance = 1e-12)

        nk <- mm * (m + 1)
        p1_1 <- sum(diag(Kkron %*% Cum1[1:nk, 1:nk]))
        p1_12 <- sum(diag(Kkron %*% Cum12[1:nk, 1:nk]))
        expect_equal(as.numeric(cov_c1[1, ih]), (p1_1 + 2 * p2_1) / m^2, tolerance = 1e-12)
        expect_equal(as.numeric(cov_c12[1, ih]), (p1_12 + p2_12 + p3_12) / m^2, tolerance = 1e-12)
      }
    }
  }
})
