# ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
# Internal.
# Rerun and update bootstrap results.
# ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
.update.boot <- function(boot_results, estimates, zero_series) {
  boot_control <- attr(boot_results, "boot_control")
  n <- attr(boot_results, "series_size")
  curves <- !identical(attr(boot_results, "curves"), FALSE)

  # Run bootstrap only for updated series
  boot_new <- boot.dS(
    n = n,
    series_names = zero_series,
    d = estimates$d[zero_series],
    Seps = estimates$Seps[zero_series],
    boot_control = boot_control, curves = curves
  )

  # Replace the columns (and DFA matrices) of the updated series
  for (s in zero_series) {
    boot_results$d[, s] <- boot_new$d[, s]
    boot_results$Seps[, s] <- boot_new$Seps[, s]
    boot_results[[s]] <- boot_new[[s]]
  }

  # Update metadata
  attr(boot_results, "updated_series") <- zero_series
  boot_results
}

# ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
# Internal
# Names of the pair-level curves stored by the bootstraps of a pair.
# ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
.pair_curve_names <- c("F2dfa1", "F2dfa2", "Fdcca", "rho")

# ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
# Internal
# Bootstrap engine, shared by all bootstraps. Runs the cluster setup (if
# parallel) and the RNG seed, then evaluates `expr`. `expr` is lazily
# evaluated here, so the cluster is available to .boot.run() and is stopped
# when `expr` finishes.
# ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
.boot.with_cluster <- function(boot_control, expr) {
  if (boot_control$parallel) {
    cl <- makeCluster(boot_control$n_cores, type = "SOCK")
    registerDoSNOW(cl)
    registerDoRNG(boot_control$seed)
    on.exit(stopCluster(cl), add = TRUE)
  } else {
    set.seed(boot_control$seed)
  }
  expr
}

# ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
# Internal
# Row-binds a list of per-replication named lists field by field in a single
# do.call(rbind, ...) pass per field.
# ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
.boot.bind_reps <- function(reps, fields) {
  setNames(
    lapply(fields, function(f) do.call(rbind, lapply(reps, `[[`, f))),
    fields
  )
}

# ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
# Internal
# Bootstrap engine, shared by all bootstraps. Loops over b = 1:n_boot,
# calling `replication(boot_control, config)` and row-binding, field by field,
# the named lists it returns (rows = replications). `fields` are the names of
# the elements returned by `replication`. Runs in parallel (foreach/%dopar%)
# or serially according to boot_control$parallel; the cluster must have been
# set up by .boot.with_cluster().
# ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
.boot.run <- function(replication, fields, boot_control, config) {
  n_boot <- boot_control$n_boot

  # running serial
  if (!boot_control$parallel) {
    reps <- vector("list", n_boot)
    if (boot_control$report) pb <- txtProgressBar(min = 0, max = n_boot, style = 3)
    for (b in 1:n_boot) {
      reps[[b]] <- replication(boot_control, config)
      if (boot_control$report) setTxtProgressBar(pb, b)
    }
    if (boot_control$report) close(pb)
    return(.boot.bind_reps(reps, fields))
  }

  # running in parallel
  opts <- list()
  if (boot_control$report) {
    opts$progress <- function(n) {
      setTxtProgressBar(txtProgressBar(min = 0, max = n_boot, style = 3), n)
    }
  }
  reps <- foreach(
    b = 1:n_boot,
    .packages = c("DCCA"),
    .inorder = FALSE,
    .errorhandling = "stop",
    .options.snow = opts
  ) %dopar% {
    replication(boot_control, config)
  }

  rng <- attr(reps, "rng")
  out <- .boot.bind_reps(reps, fields)
  if (!is.null(rng)) attr(out, "rng") <- do.call(rbind, rng)
  out
}

# ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
# Internal
# Simulates one sample of ARFIMA(0,d,0) series, one per element of `psi`
# (the fractional integration coefficients). `Sigma` is the covariance matrix
# of the innovations: diagonal for independent series or a full matrix for
# correlated series (e.g. a pair).
# ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
.boot.simulate <- function(n, trunc, psi, Sigma) {
  k <- length(psi)
  E <- matrix(rnorm((n + trunc + 1) * k), ncol = k)

  # Correlate the innovations only when needed: for independent series just
  # rescale, avoiding a k x k product on every replication
  if (any(Sigma[upper.tri(Sigma)] != 0)) {
    E <- E %*% chol(Sigma)
  } else {
    E <- sweep(E, 2, sqrt(diag(Sigma)), "*")
  }

  x <- vapply(
    seq_len(k),
    function(j) arfima.sim(n = n, innov = E[, j], trunc = trunc, psi = psi[[j]]),
    FUN.VALUE = numeric(n)
  )
  colnames(x) <- colnames(Sigma)
  x
}

# ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
# Internal
# Pair-level curves (F2dfa of each series, Fdcca and rho) of a two-series
# fluctuation object, as stored by the bootstraps of a pair.
# ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
.boot.pair.curves <- function(Fs) {
  list(
    F2dfa1 = Fs$F2dfa[, 1], F2dfa2 = Fs$F2dfa[, 2],
    Fdcca = Fs$Fdcca[, 1], rho = Fs$rhodcca[, 1]
  )
}

# ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
# Internal
# One replication of the marginal bootstrap (boot.dS): simulates all series
# independently, computes the DFA and estimates d and Seps. config carries n,
# Sigma (diagonal), psi and curves.
# ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
.boot.rep.dS <- function(boot_control, config) {
  data <- .boot.simulate(config$n, boot_control$trunc, config$psi, config$Sigma)
  Fs <- .compute.Fs(data, boot_control, type = "dfa")
  est <- .estimate.dS(Fs, warn = FALSE)

  res <- list(d = est$d, Seps = est$Seps)
  if (config$curves) {
    series_names <- colnames(data)
    res <- c(
      setNames(lapply(series_names, function(s) Fs$F2dfa[, s]), series_names),
      res
    )
  }
  res
}

# ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
# Internal
# One replication of the bootstrap of a pair with fixed marginals
# (boot.S12): d and Seps are held fixed, only S12eps is re-estimated from
# this replication's own Fdcca(m), using the fixed d. Since a series may belong
# to several pairs, re-estimating its marginal parameters here would give
# non-reconciled distributions (see boot.dS for the marginal bootstrap).
# config carries n, Sigma (2 x 2), psi, d (named as Sigma) and curves.
# ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
.boot.rep.S12 <- function(boot_control, config) {
  data <- .boot.simulate(config$n, boot_control$trunc, config$psi, config$Sigma)
  Fs <- .compute.Fs(
    data, boot_control,
    # rho needs the DFA in its denominator; S12eps only needs the DCCA
    type = if (config$curves) c("dfa", "dcca", "rho") else "dcca"
  )

  res <- if (config$curves) .boot.pair.curves(Fs) else list()
  res$S12eps <- .estimate.S12(object_dS = list(d = config$d), object_F = Fs, warn = FALSE)
  res
}

# ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
# Internal
# One replication of the bivariate bootstrap (boot.dS12, Prass and Pumi
# 2026, steps B1-B4): nothing is held fixed. d, Seps and S12eps are
# re-estimated from this replication's own DFA and DCCA. config carries n,
# Sigma (2 x 2), psi and curves.
# ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
.boot.rep.dS12 <- function(boot_control, config) {
  data <- .boot.simulate(config$n, boot_control$trunc, config$psi, config$Sigma)
  Fs <- .compute.Fs(
    data, boot_control,
    type = if (config$curves) c("dfa", "dcca", "rho") else c("dfa", "dcca")
  )

  res <- .estimate.all(Fs, warn = FALSE)
  if (config$curves) res <- c(res, .boot.pair.curves(Fs))
  res
}

# ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
# Internal
# Computes mean, standard error and percentile CI (95% by default) from a
# vector (d, Seps, S12eps) or matrix (DFA/DCCA/rho, one column per m) of
# bootstrap values, optionally attaching the original point estimate.
# ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
.get.summary <- function(data_boot, estimate = NULL, alpha = 0.05) {
  probs <- c(alpha / 2, 1 - alpha / 2)

  # For DFA, DCCA and rho
  if (is.matrix(data_boot)) {
    result <- data.frame(
      boot_mean = colMeans(data_boot, na.rm = TRUE),
      boot_se = apply(data_boot, 2, sd, na.rm = TRUE),
      boot_ci_lower = apply(data_boot, 2, quantile, probs[1], na.rm = TRUE),
      boot_ci_upper = apply(data_boot, 2, quantile, probs[2], na.rm = TRUE),
      row.names = NULL
    )
    if (!is.null(estimate)) result$point_estimate <- estimate
    return(result)
  }

  # For d, S and S12eps
  ci <- quantile(data_boot, probs, na.rm = TRUE)

  result <- data.frame(
    boot_mean = mean(data_boot, na.rm = TRUE),
    boot_se = sd(data_boot, na.rm = TRUE),
    boot_ci_lower = ci[1],
    boot_ci_upper = ci[2],
    row.names = NULL
  )
  if (!is.null(estimate)) result$point_estimate <- estimate
  return(result)
}

# ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
# Internal
# Aligns a curve of point estimates (e.g. Fs$F2dfa[, series]), indexed by
# ref_m, to the bootstrap's own window-size grid boot_m. boot.dS/boot.S12/
# boot.dS12 do not require the `estimates`/`Fs` passed to summary() to
# share the same `m` as the bootstrap's `boot_control$m` (e.g. `estimate()`
# and `boot.dS()` each have their own default `m`), so the two grids can
# differ, or even have different lengths. This aligns by VALUE of `m`,
# returning NA wherever boot_m has no match in ref_m, instead of silently
# misaligning by position or erroring when the lengths differ.
# ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
.align_point_estimate <- function(boot_m, ref_m, values) {
  unname(values[match(boot_m, ref_m)])
}

# ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
# Internal
# Warns once per summary() call if the window sizes of the supplied point
# estimates (ref_m) do not match the bootstrap's boot_control$m, since
# .align_point_estimate() then returns NA wherever they do not overlap.
# ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
.warn.mismatched_m <- function(boot_m, ref_m) {
  if (!identical(boot_m, ref_m)) {
    .warning.message(paste0(
      "The window sizes `m` used for the point estimates do not match ",
      "`boot_control$m`; `point_estimate` is NA wherever they do not overlap."
    ))
  }
}

# ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
# Internal
# Names of the pairs (in "series1_series2" form) that involve any of `series`.
# ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
.pairs_with <- function(pair_names, series) {
  pair_series <- strsplit(pair_names, "_")
  pair_names[vapply(pair_series, function(s) any(s %in% series), logical(1))]
}

# ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
# Internal
# Updates the estimates of a joint analysis under zero restrictions: d = 0 and
# Seps re-estimated for `zero_series`; S12eps recomputed for the pairs that
# involve those series (their d changed) and set to 0 for `zero_pairs`.
# ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
.update.joint.estimates <- function(estimates, zero_series, zero_pairs) {
  if (length(zero_series) > 0) {
    estimates <- .update.estimates_d0(estimates, zero_series)
    S12_new <- .estimate.S12(object_dS = estimates, object_F = estimates$Fs)
    affected <- .pairs_with(names(S12_new), zero_series)
    estimates$S12eps[affected] <- S12_new[affected]
  }
  estimates$S12eps[zero_pairs] <- 0
  estimates
}

# ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
# Internal
# Reruns the bootstrap of a pair set (S12_bootstrap) for `pairs`, with the
# updated estimates, and merges the results into `boot_pairs`. If every pair
# in `pairs` now violates Cauchy-Schwarz (boot.S12 only tolerates *some*
# pairs failing, not all), the old bootstraps for those pairs are kept
# instead of letting the error abort the update.
# ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
.update.boot.S12 <- function(boot_pairs, estimates, pairs) {
  boot_new <- tryCatch(
    boot.S12(
      n = attr(boot_pairs, "series_size"),
      d = estimates$d, Seps = estimates$Seps, S12eps = estimates$S12eps[pairs],
      boot_control = attr(boot_pairs, "boot_control"),
      curves = isTRUE(attr(boot_pairs, "curves"))
    ),
    error = function(e) {
      .warning.message(paste0(
        "Could not rerun the bootstrap for ", paste(pairs, collapse = ", "),
        ": ", conditionMessage(e),
        "The previous bootstrap distributions were kept for these pairs."
      ))
      NULL
    }
  )
  if (is.null(boot_new)) return(boot_pairs)

  # A pair excluded by the new run (Cauchy-Schwarz) is removed
  for (p in pairs) boot_pairs[[p]] <- boot_new[[p]]
  attr(boot_pairs, "pairs") <- names(boot_pairs)
  attr(boot_pairs, "excluded_pairs") <- union(
    setdiff(attr(boot_pairs, "excluded_pairs"), pairs),
    attr(boot_new, "excluded_pairs")
  )
  boot_pairs
}

# ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
# Internal
# Reruns the bootstrap of a joint analysis with the updated estimates. For two
# series (dS12_bootstrap) the whole bootstrap is rerun. For more than two
# (joint_bootstrap) only the marginal bootstrap of `zero_series` and the pairs
# in `changed_pairs` are rerun.
#
# For two series, restricting d (and hence re-estimating Seps) can leave the
# updated S12eps violating |S12eps| <= sqrt(S1*S2) with the new Seps, even
# though the original estimates satisfied it: unlike boot.S12 (which simply
# excludes an offending pair and keeps the others), there is no "other pair"
# to fall back on here. Rather than letting boot.dS12's error abort the whole
# update, the estimates are still updated but the bootstrap is left as is.
# ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
.update.joint.boot <- function(boot, estimates, zero_series, changed_pairs) {
  if (inherits(boot, "dS12_bootstrap")) {
    return(tryCatch(
      boot.dS12(
        n = attr(boot, "series_size"), series_names = attr(boot, "series_names"),
        d = estimates$d, Seps = estimates$Seps, S12eps = estimates$S12eps,
        boot_control = attr(boot, "boot_control"),
        curves = isTRUE(attr(boot, "curves"))
      ),
      error = function(e) {
        .warning.message(paste0(
          "Could not rerun the bivariate bootstrap with the updated estimates: ",
          conditionMessage(e),
          "The previous bootstrap distributions were kept; only the point ",
          "estimates were updated."
        ))
        boot
      }
    ))
  }
  if (length(zero_series) > 0) {
    boot$marginal <- .update.boot(boot$marginal, estimates, zero_series)
  }
  if (length(changed_pairs) > 0) {
    boot$pairs <- .update.boot.S12(boot$pairs, estimates, changed_pairs)
  }
  boot
}

# ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
# Internal
# One update step of a joint analysis: updates the estimates and, if `rerun`,
# the affected bootstrap distributions. Returns list(estimates, bootstrap).
# ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
.update.joint.step <- function(estimates, boot, zero_series, zero_pairs, rerun) {
  changed <- length(zero_series) > 0 || length(zero_pairs) > 0
  estimates <- .update.joint.estimates(estimates, zero_series, zero_pairs)
  if (rerun && changed) {
    changed_pairs <- union(
      zero_pairs, .pairs_with(names(estimates$S12eps), zero_series)
    )
    boot <- .update.joint.boot(boot, estimates, zero_series, changed_pairs)
  }
  list(estimates = estimates, bootstrap = boot)
}
