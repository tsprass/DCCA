#' @importFrom stats lm coef setNames quantile rnorm sd
#' @importFrom utils txtProgressBar setTxtProgressBar
#' @import parallel
#' @import doSNOW
#' @import doRNG
#' @import foreach
#' @importFrom graphics plot lines abline points segments
NULL

# ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~--
# Internal.
# Computes the DFA/DCCA Fluctuation Functions for one or more time series.
# It is the only place where dfadcca.multi() is called, for both point
# estimation and bootstrap replications.
#  - data: matrix
#  - Fs_configs: list with m, nu, overlap (e.g. boot_control)
#  - type: quantities to compute, as in dfadcca.multi()
# ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~--
.compute.Fs <- function(data, Fs_configs, type = c("dfa", "dcca", "rho")) {
  names_data <- colnames(data)
  nc <- ncol(data)
  if (is.null(names_data)) names_data <- paste0("X", 1:nc)

  type <- match.arg(type, several.ok = TRUE)
  out <- dfadcca.multi(
    x = data,
    m = Fs_configs$m,
    nu = Fs_configs$nu,
    overlap = Fs_configs$overlap,
    type = type
  )

  structure(
    out,
    series_names = names_data,
    n = nrow(data),
    nu = Fs_configs$nu,
    overlap = Fs_configs$overlap,
    type = type
  )
}

# ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~--
# Internal.
# Estimates the long-memory parameter d and Seps by performing a log-log
# linear regression on the DFA fluctuation function results.
# ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~--
.estimate.dS <- function(object_F, warn = TRUE) {
  # Lists for regression fits
  fit <- list()
  names_data <- attr(object_F, "series_names")

  # Fit log-log regression
  fit <- setNames(
    lapply(
      names_data,
      function(s) lm(log(object_F$F2dfa[, s, drop = TRUE]) ~ log(object_F$m))
    ),
    names_data
  )

  # Recover the long memory parameter (untruncated)
  d <- setNames(sapply(fit, function(f) (coef(f)[2] - 1) / 2), names_data)

  # Recover sums of innovation autocovariances using C_nu(d, d) only for -0.5 < d < 0.5
  nu <- attr(object_F, "nu")
  if (is.null(nu)) nu <- 0L
  beta0_hat <- sapply(fit, function(f) coef(f)[1])
  out_of_range <- !is.finite(d) | d <= -0.5 | d >= 0.5
  Seps <- setNames(rep(NA_real_, length(d)), names_data)
  if (any(!out_of_range)) {
    Seps[!out_of_range] <- exp(beta0_hat[!out_of_range]) / .Cfunc(d[!out_of_range], d[!out_of_range], nu = nu)
  }
  if (warn && any(out_of_range)) {
    .warning.message(paste0(
      "Estimated d is outside (-0.5, 0.5) for: ",
      paste(names_data[out_of_range], collapse = ", "),
      ". Seps was set to NA (power-law scaling does not hold for d <= -0.5 or d >= 0.5)."
    ))
  }

  # Return results
  list(d = d, Seps = Seps)
}

# ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
# Internal.
# Estimate Seps under the d = 0 restriction.
# ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
.estimate.S_with_d0 <- function(F2dfa_col, m, nu = 0L) {
  # with d = 0: log(F^2) - log(m) = log(C_nu(0,0) * S) + error
  logS_hat <- mean(log(F2dfa_col) - log(m), na.rm = TRUE)
  exp(logS_hat) / .Cfunc(0, 0, nu = nu)
}

# ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
# Internal.
# Update dS estimates for series with d = 0.
# ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
.update.estimates_d0 <- function(estimates, zero_series) {
  if (is.null(estimates$Fs)) {
    .stop.message(paste0(
      "Cannot update S_k^epsilon under the d = 0 restriction: `estimates$Fs` ",
      "is not available (the estimates were created with `curves = FALSE` in ",
      "`estimate()`). Re-run `estimate()` keeping the curves to use `update()`."
    ))
  }
  nu <- attr(estimates$Fs, "nu")
  if (is.null(nu)) nu <- attr(estimates, "settings")$nu
  if (is.null(nu)) nu <- 0L
  # Update only affected series, using the window sizes the estimates were
  # computed with
  for (s in zero_series) {
    estimates$d[s] <- 0
    estimates$Seps[s] <- .estimate.S_with_d0(
      F2dfa_col = estimates$Fs$F2dfa[, s], m = estimates$Fs$m, nu = nu)
  }

  # Create updated estimates object
  attr(estimates, "updated_from_zero_ci") <- zero_series
  estimates
}

# ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~--
# Internal
# Estimates S12eps for every pair of series from the DCCA fluctuation function
# and d1, d2 (mean of Fdcca / (C_nu(d1,d2) * m^(d1+d2+1)) over m, per Prass and
# Pumi 2026, "Estimation of S12"). Returns a numeric vector named by pair.
# ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~--
.estimate.S12 <- function(object_dS, object_F, warn = TRUE) {
  # identify the time series pairs
  pairs <- colnames(object_F$Fdcca)
  pair_series <- strsplit(pairs, "_")

  nu <- attr(object_F, "nu")
  if (is.null(nu)) nu <- 0L
  d1 <- vapply(pair_series, function(s) object_dS$d[s[1]], numeric(1))
  d2 <- vapply(pair_series, function(s) object_dS$d[s[2]], numeric(1))
  valid <- is.finite(d1) & is.finite(d2) & d1 > -0.5 & d1 < 0.5 & d2 > -0.5 & d2 < 0.5

  S12eps <- rep(NA_real_, length(pairs))
  if (any(valid)) {
    C12 <- .Cfunc(d1[valid], d2[valid], nu = nu)
    idx_valid <- which(valid)
    S12eps[idx_valid] <- vapply(seq_along(idx_valid), function(k) {
      i <- idx_valid[k]
      mean(
        object_F$Fdcca[, pairs[i]] / (C12[k] * object_F$m^(d1[i] + d2[i] + 1)),
        na.rm = TRUE
      )
    }, numeric(1))
  }
  if (warn && any(!valid)) {
    .warning.message(paste0(
      "Estimated d is outside (-0.5, 0.5) for pair(s): ",
      paste(pairs[!valid], collapse = ", "),
      ". S12eps was set to NA."
    ))
  }

  names(S12eps) <- pairs
  S12eps
}

# ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~--
# Internal
# All point estimates available in object_F: d and Seps from the DFA and, if
# the DCCA fluctuation function was computed, S12eps for every pair. Used for
# the point estimates and for each replication of the bivariate bootstrap.
# ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~--
.estimate.all <- function(object_F, warn = TRUE) {
  out <- .estimate.dS(object_F, warn = warn)
  if (!is.null(object_F$Fdcca)) {
    out$S12eps <- .estimate.S12(object_dS = out, object_F = object_F, warn = warn)
  }
  out
}


