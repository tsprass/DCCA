#' @title Bootstrap Control Parameters
#'
#' @description
#' Creates a list of validated control parameters for the bootstrap
#' procedures implemented in the package.
#'
#' @details
#' This function centralizes the default bootstrap configuration. It is
#' primarily intended for users who wish to inspect or customize the default
#' settings before passing them to a bootstrap routine.
#'
#' Bootstrap functions also accept a regular list through the
#' `boot_control` argument, so calling `boot.control()` is entirely optional.
#'
#' @param m Integer vector specifying the window sizes used for DFA/DCCA. By
#'   default, `m = seq(10, 30, by = 2)`. This smaller range is used by default
#'   for computational efficiency; for actual applications, consider using
#'   `seq(100, 300, by = 10)`.
#'
#' @param nu Non-negative integer specifying the polynomial degree. By default
#' `nu = 0` (linear detrending).
#'
#' @param overlap Logical indicating whether overlapping windows are used. By
#' default `overlap = TRUE`, providing more robust estimates.
#'
#' @param trunc Positive integer specifying the truncation point for ARFIMA
#'   expansions. By default `trunc = 50000`, which is sufficiently large to
#'   ensure accuracy in most cases.
#'
#' @param n_boot Positive integer specifying the number of bootstrap
#'   replications. By default `n_boot = 4`. This small default is only for
#'  testing; use 1000+ for actual inference.
#'
#' @param n_cores Positive integer specifying the number of processor cores.
#' By default `n_cores = 4`. Consider decreasing this value if you only have 4
#' cores available.
#'
#' @param parallel Logical indicating whether parallel processing is used. When
#'   `TRUE` (default), computations are distributed across multiple cores using
#'   `n_cores`. When `FALSE`, computations run sequentially, which is useful for
#'   debugging or small datasets.
#'
#' @param report Logical indicating whether a progress bar is displayed. Default
#'   is `TRUE`.
#'
#' @param seed Integer specifying the random seed. Default is `seed = 12345`.
#'
#' @param ... Additional arguments accepted for internal compatibility.
#'
#' @return
#' A named list containing the validated bootstrap control parameters.
#'
#' @examples
#' # Default configuration
#' boot.control()
#'
#' # Modify selected parameters
#' boot.control(
#'   n_boot = 1000,
#'   m = seq(100, 300, by = 10),
#'   parallel = FALSE
#' )
#'
#' @export
boot.control <- function(m = seq(10, 30, by = 2), nu = 0, overlap = TRUE,
                         trunc = 50000, n_boot = 4, n_cores = 4, parallel = TRUE,
                         report = TRUE, seed = 12345, ...) {
  nu = as.integer(nu)
  if (length(nu) != 1 || nu < 0) {
    .stop.message("`nu` cannot be a negative value")
  }
  # `loop_type` was removed: the bootstrap always loops over the replications
  if ("loop_type" %in% names(list(...))) {
    .warning.message("`loop_type` is no longer used and will be ignored")
  }
  list(
    m = .check.convert.m(m, nu),
    nu = nu,
    overlap = .check.logical(overlap, "overlap"),
    trunc = .check.positive(trunc, "trunc"),
    n_boot = .check.positive(n_boot, "n_boot"),
    n_cores = .check.positive(n_cores, "n_cores"),
    parallel = .check.logical(parallel, "parallel"),
    report = .check.logical(report, "report"),
    seed = .check.positive(seed, "seed")
  )
}

#' @title Parametric Bootstrap for Parameters Estimated from DFA
#'
#' @description
#' Performs a parametric bootstrap for the parameters \eqn{d_k} and
#' \eqn{S_k^\epsilon} obtained from DFA-based analysis of one or more time
#' series. Each replication simulates all series independently.
#'
#' @param n Integer. Sample size of the original time series.
#'
#' @param series_names Optional character vector. Names of the time series.
#'   If `NULL`, generic names of the form `"X1"`, `"X2"`, ... are generated
#'   automatically.
#'
#' @param d Numeric vector. Values of the memory parameter \eqn{d} for each
#'   series. In typical applications, these values are obtained from
#'   [estimate].
#'
#' @param Seps Numeric vector. Values of the sum of innovation autocovariances
#'   \eqn{S_k^\epsilon} for each series. In typical applications, these values
#'   are obtained from [estimate].
#'
#' @param boot_control List. Bootstrap configuration parameters, usually from
#'   [boot.control]. See Details for available options.
#'
#' @param curves Logical; if `TRUE` (default), the per-replication DFA
#'   fluctuation function matrices (`F2dfa`) are kept in the returned object
#'   (used by [summary.dS_bootstrap] to report bootstrap bands for the raw
#'   curves). Set to `FALSE` to drop them and save memory -- they are the
#'   largest part of the bootstrap output and are not needed to obtain `d`
#'   and `Seps`.
#'
#' @details
#' The bootstrap is performed by generating new time series from an
#' ARFIMA\eqn{(0,d,0)} model with innovation variance \eqn{S_k^\epsilon} for
#' each series. The supplied values of `d` and `Seps` are used as the parameters
#' of the bootstrap-generating process.
#'
#' In typical applications, `d` and `Seps` are obtained from [estimate].
#' However, [boot.dS] does not require these values to originate from
#' [estimate] and treats them simply as the parameter values defining the
#' bootstrap-generating process.
#'
#' The DFA window sizes used in the bootstrap are determined by
#' `boot_control$m`. They do not need to match the window sizes used to obtain
#' `d` and `Seps`, since these values are supplied independently of any DFA
#' object.
#'
#' Each iteration processes one full bootstrap replication (all series
#' simultaneously). When `parallel = TRUE`, the replications are distributed
#' across workers; when `parallel = FALSE`, they run sequentially.
#'
#' The bootstrap configuration list `boot_control` supports the following
#' components:
#' \describe{
#'   \item{m}{Numeric vector of window sizes for DFA.}
#'   \item{nu}{Integer; polynomial order for detrending (default 0).}
#'   \item{overlap}{Logical; use overlapping windows (default TRUE).}
#'   \item{trunc}{Integer; truncation point for ARFIMA expansions (default
#'   50000).}
#'   \item{n_boot}{Integer; number of bootstrap replications.}
#'   \item{n_cores}{Integer; number of cores for parallel processing.}
#'   \item{parallel}{Logical; use parallel processing.}
#'   \item{report}{Logical; show progress bar.}
#'   \item{seed}{Integer; random seed for reproducibility.}
#' }
#'
#' @section Validity of the bootstrap distributions:
#' The bootstrap replications are generated from an ARFIMA\eqn{(0,d,0)}
#' process, i.e. with no short-range (ARMA) dependence beyond what is
#' captured by \eqn{d_k} and \eqn{S_k^\epsilon}. This assumption affects the
#' two outputs of [boot.dS] differently.
#'
#' \eqn{d_k} is estimated from the scaling exponent of
#' \eqn{F^2_{k,DFA}(m)}, which depends only on \eqn{d_k} regardless of any
#' short-range component (Prass and Pumi, 2026); the
#' bootstrap distribution of \eqn{\hat d_k} is therefore expected to remain
#' informative about the sampling variability of the estimator even when the
#' series has additional short-range dependence. The same log-log fit that
#' produces \eqn{\hat S_k^\epsilon} matches the leading-order (\eqn{m \to
#' \infty}) scale of the \emph{observed} \eqn{F^2_{k,DFA}(m)}, so
#' \eqn{\hat S_k^\epsilon} remains a consistent estimator of that leading
#' scale whatever its source.
#'
#' By contrast, when `curves = TRUE` causes the
#' bootstrapped \eqn{F^2_{k,DFA}(m)} values themselves to be returned (one
#' row per replication), those values reflect only the
#' sampling variability of a pure ARFIMA\eqn{(0,d,0)} process. If the
#' observed series has additional short-range (ARMA) dependence, its true
#' finite-\eqn{m} variability around \eqn{F^2_{k,DFA}(m)} need not match
#' this bootstrap distribution, even though its leading-order scale is
#' matched correctly. Confidence bands built directly from these bootstrapped
#' fluctuation values should therefore be read as valid under the working
#' assumption that \eqn{(d_k, S_k^\epsilon)} adequately summarizes the
#' short-range dependence of the series (see [boot.S12] for the analogous,
#' more detailed discussion for \eqn{F_{DCCA}(m)} and \eqn{\rho_{DCCA}(m)}).
#'
#' @return
#' An object of class `"dS_bootstrap"`, a list with elements:
#'
#' - `<series_names>`: matrices of DFA values (rows = replications, columns =
#'   window sizes `m`), present when `curves = TRUE`.
#' - `d`: matrix of \eqn{d} values (rows = replications, columns = series).
#' - `Seps`: matrix of \eqn{S_k^\epsilon} values (rows = replications,
#'   columns = series).
#'
#' The object also has attributes:
#'
#' - `boot_control`: the bootstrap configuration used.
#' - `series_names`: names of the series included in the bootstrap.
#' - `excluded_series`: names of the series excluded from the bootstrap
#'   because their supplied memory parameter was not admissible for the
#'   stationary ARFIMA\eqn{(0,d,0)} bootstrap model.
#' - `series_size`: sample size of the original time series.
#' - `curves`: whether the per-replication `F2dfa` matrices were kept.
#' - `rng`: (parallel only) matrix of RNG states for reproducibility.
#'
#' @seealso
#' [boot.control] for the bootstrap configuration.
#'
#' [estimate] for obtaining values of \eqn{d} and \eqn{S^\epsilon}.
#'
#' [update.dcca_estimates_boot] for handling parameters with confidence intervals containing zero.
#'
#' [print.dS_bootstrap] and [summary.dS_bootstrap] for output methods.
#'
#' @examples
#' \dontrun{
#' # Simulate an ARFIMA(1, 0.3, 1) time series
#' trunc <- 10000
#' n <- 1000
#' innov <- rnorm(n + trunc + 1)
#'
#' my_data <- arfima.sim(
#'   n = n, d = 0.3, ar = 0.5, ma = -0.4,
#'   innov = innov, trunc = trunc
#' )
#' my_data <- as.matrix(my_data)
#'
#' # Obtain values of d and Seps from DFA-based analysis
#' dS <- estimate(my_data)
#' print(dS)
#' summary(dS)
#'
#' # Bootstrap using the same window sizes as the estimates (boot.dS's own
#' # default `m` -- from boot.control() -- is a *different*, smaller grid,
#' # meant for quick bootstrap-only use; passing `estimates`/`Fs` computed
#' # on a different `m` to summary() below still works, but the curve
#' # point estimates are then NA wherever the two grids do not overlap)
#' config <- boot.control(m = dS$Fs$m, n_boot = 1000)
#' boot_results <- boot.dS(
#'   n = nrow(my_data), series_names = names(dS$d),
#'   d = dS$d, Seps = dS$Seps, boot_control = config
#' )
#'
#' # Examine results, with the original point estimates attached
#' print(boot_results)
#' summary(boot_results, estimates = dS)
#' }
#'
#' @export
boot.dS <- function(n = 100, series_names = NULL, d, Seps, boot_control = boot.control(),
                    curves = TRUE) {
  # validate inputs
  if (length(d) != length(Seps)) {
    .stop.message("`d` and `Seps` must have the same length")
  }
  if (is.null(series_names)) {
    series_names <- paste0("X", seq_along(d))
  } else if (length(series_names) != length(d)) {
    .stop.message("`series_names` must have the same length as `d`")
  }

  # check if all d are valid
  d <- setNames(d, series_names)
  Seps <- setNames(Seps, series_names)
  series_check <- .validate.boot_d(series_names = series_names, d = d, Seps = Seps)
  series_names <- series_check$valid
  excluded_series <- series_check$excluded

  # Merge user-provided configs with defaults
  boot_control <- .validate.boot_control(boot_control)

  # Independent series: diagonal innovation covariance. The ARFIMA(0,d,0)
  # coefficients are pre-computed once for each series.
  Sigma <- diag(unname(Seps[series_names]), nrow = length(series_names))
  dimnames(Sigma) <- list(series_names, series_names)
  config <- list(
    n = n, curves = curves, Sigma = Sigma,
    psi = setNames(lapply(
      series_names,
      function(series) arfima.expansion(d = d[series], trunc = boot_control$trunc)
    ), series_names)
  )

  # Perform the bootstrap loop; the per-replication F2dfa curves (the largest
  # part of the output) are only kept when requested
  fields <- c(if (curves) series_names, "d", "Seps")
  boot_results <- .boot.with_cluster(
    boot_control, .boot.run(.boot.rep.dS, fields, boot_control, config)
  )

  # Add metadata
  attr(boot_results, "boot_control") <- boot_control
  attr(boot_results, "series_names") <- series_names
  attr(boot_results, "excluded_series") <- excluded_series
  attr(boot_results, "series_size") <- n
  attr(boot_results, "curves") <- curves
  class(boot_results) <- c("dS_bootstrap", class(boot_results))
  boot_results
}

#' @title Print method for bootstrap results
#'
#' @param x An object of class `"dS_bootstrap"` returned by [boot.dS]
#' @param ... Additional arguments
#'
#' @export
print.dS_bootstrap <- function(x, ...) {
  boot_control <- attr(x, "boot_control")
  series_names <- attr(x, "series_names")
  excluded_series <- attr(x, "excluded_series")

  cat("\n")
  cat("Parametric Bootstrap for DFA\n")
  cat("============================\n\n")

  cat(sprintf("%-18s %d\n", "Number of series:", length(series_names)))
  cat(sprintf("%-18s %d\n", "Replications:", boot_control$n_boot))

  if (boot_control$parallel) {
    cat(sprintf(
      "%-18s yes (%d cores)\n",
      "Parallel:",
      boot_control$n_cores
    ))
  } else {
    cat(sprintf("%-18s no\n", "Parallel:"))
  }

  cat(sprintf(
    "%-18s %d to %d (%d values)\n",
    "Window sizes:",
    min(boot_control$m),
    max(boot_control$m),
    length(boot_control$m)
  ))

  cat(sprintf("%-18s %d\n", "Detrending order:", boot_control$nu))
  cat(sprintf("%-18s %s\n", "Overlap:", boot_control$overlap))
  cat(sprintf("%-18s %d\n", "Random seed:", boot_control$seed))

  cat("\nSeries:\n")
  cat("  ", paste(series_names, collapse = ", "), "\n")

  if (length(excluded_series)) {
    cat("\nExcluded series:\n")
    cat("  ", paste(excluded_series, collapse = ", "), "\n")
  }

  cat("\n")
  cat("Use summary() for bootstrap statistics.\n")

  invisible(x)
}

#' @title
#' Summary method for `dS_bootstrap` objects
#'
#' @param object An object of class `"dS_bootstrap"` returned by [boot.dS]
#'
#' @param estimates Optional; a list (typically from [estimate]) containing
#'   the original point estimates for \eqn{d}, \eqn{S^\epsilon} and
#'   \eqn{F^2_{DFA}}. If provided, these are included in the summary. Only the
#'   entries `d`, `Seps` and `Fs` (with `F2dfa` inside) are used; the class is
#'   not checked.
#'
#' @param ... Additional arguments (not used)
#'
#' @return
#' An object of class `"summary_dS_bootstrap"`, a list with:
#'   \item{parameters}{Data frame with bootstrap summaries (mean, standard
#'   error, percentile CI and, if `estimates` was supplied, `point_estimate`)
#'   for `d` and `Seps`, one row per series and parameter.}
#'   \item{dfa}{Data frame with the same summaries for the DFA fluctuation
#'   function at each window size `m`, one row per series and `m`; `NULL` if
#'   the bootstrap was run with `curves = FALSE`.}
#'   \item{has_estimates}{Logical; whether `estimates` was supplied.}
#'   \item{boot_control, n_series, series_names, excluded_series}{As in the
#'   `"dS_bootstrap"` object (see [boot.dS]).}
#' @export
summary.dS_bootstrap <- function(object, estimates = NULL, ...) {
  boot_control <- attr(object, "boot_control")
  series_names <- attr(object, "series_names")
  excluded_series <- attr(object, "excluded_series")

  if (is.null(estimates)) {
    estimates <- list()
    est <- NULL
  } else {
    if (!is.list(estimates)) .stop.message("estimates must be a list")
    est <- "point_estimate"
  }
  dfa_est_col <- if (!is.null(estimates$Fs)) "point_estimate" else NULL

  ## Parameter summaries
  params_sm <- do.call(
    rbind,
    lapply(series_names, function(series) {
      d_data <- object$d[, series]
      Seps_data <- object$Seps[, series]
      d_est <- if (!is.null(estimates$d)) estimates$d[series] else NULL
      Seps_est <- if (!is.null(estimates$Seps)) estimates$Seps[series] else NULL
      rbind(
        cbind(series = series, parameter = "d", .get.summary(d_data, d_est)),
        cbind(series = series, parameter = "Seps", .get.summary(Seps_data, Seps_est))
      )
    })
  )
  rownames(params_sm) <- NULL

  ## DFA summaries (NULL if the bootstrap was run with curves = FALSE)
  dfa_sm <- if (identical(attr(object, "curves"), FALSE)) {
    NULL
  } else {
    if (!is.null(estimates$Fs)) .warn.mismatched_m(boot_control$m, estimates$Fs$m)
    dfa_sm <- do.call(
      rbind,
      lapply(series_names, function(series) {
        dfa_data <- object[[series]]
        dfa_est <- if (!is.null(estimates$Fs)) {
          .align_point_estimate(boot_control$m, estimates$Fs$m, estimates$Fs$F2dfa[, series])
        } else NULL
        ans <- .get.summary(dfa_data, dfa_est)
        ans$series <- series
        ans$m <- boot_control$m
        ans[, c("series", "m", "boot_mean", "boot_se", "boot_ci_lower", "boot_ci_upper", dfa_est_col)]
      })
    )
    rownames(dfa_sm) <- NULL
    dfa_sm
  }

  out <- list(
    has_estimates = !is.null(est),
    parameters = params_sm,
    dfa = dfa_sm,
    boot_control = boot_control,
    n_series = length(series_names),
    series_names = series_names,
    excluded_series = excluded_series
  )

  class(out) <- "summary_dS_bootstrap"
  out
}

#' @title Print method for bootstrap summary objects
#'
#' @description
#' Prints a concise summary of a `"summary_dS_bootstrap"` object produced by
#' [summary.dS_bootstrap]. The output includes bootstrap summaries for the
#' memory parameter \eqn{d} and the sum of innovation autocovariances
#' \eqn{S^\epsilon}. The bootstrap summaries of the DFA fluctuation functions
#' are not printed to avoid excessively long output but remain available in the
#' returned object.
#'
#' @param x An object of class `"summary_dS_bootstrap"`.
#' @param digits Integer; number of significant digits to display. Default is `4`.
#' @param ... Additional arguments (currently ignored).
#'
#' @return
#' The input object is returned invisibly.
#'
#' @export
print.summary_dS_bootstrap <- function(x, digits = 4, ...) {
  cat("\n")
  cat("Summary of Parametric Bootstrap for DFA\n")
  cat("=======================================\n\n")

  cat(sprintf("%-20s %d\n", "Number of series:", x$n_series))
  cat(sprintf("%-20s %d\n", "Replications:", x$boot_control$n_boot))

  if (length(x$excluded_series)) {
    cat("\nExcluded series:\n")
    cat("  ", paste(x$excluded_series, collapse = ", "), "\n")
  }

  sel_cols <- c(
    "series",
    if (x$has_estimates) "point_estimate",
    "boot_mean", "boot_se", "boot_ci_lower", "boot_ci_upper"
  )

  cat("\nMemory parameter (d)\n")
  cat("--------------------\n")
  dtab <- x$parameters[x$parameters$parameter == "d", sel_cols]
  print(dtab, digits = digits, row.names = FALSE)

  cat("\nSum of innovation autocovariances (Seps)\n")
  cat("------------------------------------------\n")
  stab <- x$parameters[x$parameters$parameter == "Seps", sel_cols]
  print(stab, digits = digits, row.names = FALSE)

  if (is.null(x$dfa)) {
    cat(
      "\nBootstrap DFA fluctuation function curves were not stored\n",
      "(`curves = FALSE`).\n",
      sep = ""
    )
  } else {
    cat(
      "\nThe estimated DFA fluctuation functions are omitted from \n",
      "the printed summary because they may be large.\n",
      "Use the 'dfa' component to access them.\n",
      sep = ""
    )
  }
  invisible(x)
}

#' @title Parametric Bootstrap of S12 for Pairs of Series
#'
#' @description
#' Performs the pairwise bootstrap (step MB2 for more than two series) described
#' in Prass and Pumi (2026) to obtain confidence intervals for
#' \eqn{S_{12}^\epsilon}, \eqn{F^2_{k,DFA}(m)}, \eqn{F_{DCCA}(m)} and
#' \eqn{\rho_{DCCA}(m)}. Unlike [boot.dS], which bootstraps each series
#' independently, this function generates correlated bivariate
#' ARFIMA\eqn{(\boldsymbol{0},\boldsymbol{d},\boldsymbol{0})} samples for each
#' pair, using the estimated covariance matrix \eqn{\Sigma =
#' [[S_1,S_{12}],[S_{12},S_2]]}, holds the marginal parameters fixed and
#' recomputes DFA, DCCA and \eqn{\rho_{DCCA}} on every replication. For two
#' series where the marginal parameters must also be re-estimated, see
#' [boot.dS12].
#'
#' @param n Integer. Sample size of the original time series.
#'
#' @param d,Seps Numeric vectors, named by series. Memory parameters
#'   \eqn{d_k} and innovation variances \eqn{S_k^\epsilon} for every series
#'   involved in `S12eps`. In typical applications, these are exactly `d` and
#'   `Seps` as returned by [estimate].
#'
#' @param S12eps Numeric vector, named in `"series1_series2"` form (e.g. as
#'   returned by `estimate(..., type = "joint")$S12eps`). Innovation cross-covariance
#'   \eqn{S_{12}^\epsilon} of each pair; the two series named in each entry
#'   must have matching entries in `d` and `Seps`. Pairs violating the
#'   Cauchy-Schwarz inequality \eqn{|S_{12}| \leq \sqrt{S_1 S_2}} are
#'   automatically excluded from the bootstrap.
#'
#' @param boot_control List. Bootstrap configuration parameters, usually from
#'   [boot.control]. Pairs are always processed serially (the outer loop is
#'   never parallelized, only the replications within each pair); when
#'   `boot_control$report = TRUE`, a "Pair i/n: series1_series2" message is
#'   printed before each pair's progress bar, so a bar that restarts partway
#'   through is expected -- it means a new pair has started, not an error.
#'
#' @param curves Logical; if `TRUE` (the default), returns bootstrap
#'   confidence bands for the raw empirical curves \eqn{F^2_{1,DFA}(m)},
#'   \eqn{F^2_{2,DFA}(m)}, \eqn{F_{DCCA}(m)} and \eqn{\rho_{DCCA}(m)} across
#'   the window-size grid. Set to `FALSE` to keep only the bootstrap
#'   distribution of \eqn{\hat S_{12}^\epsilon}, which is cheaper since it skips
#'   the DFA and \eqn{\rho_{DCCA}} computation.
#'
#' @details
#' On every replication, \eqn{\hat S_{12}^\epsilon} is re-estimated from the
#' replication's own \eqn{F_{DCCA}(m)} curve, using the same formula as
#' [estimate] with \eqn{\hat d_1, \hat d_2} held fixed at the values
#' supplied in `d` (never re-estimated inside this loop).
#'
#' Only \eqn{S_{12}^\epsilon} is ever re-estimated inside this function's
#' bootstrap loop; \eqn{d_1, d_2, S_1^\epsilon, S_2^\epsilon} are always held
#' fixed at the values supplied in `d`/`Seps`. This is deliberate, not a
#' simplification: \eqn{S_{12}^\epsilon} belongs to a pair, so re-estimating
#' it inside a per-pair bootstrap loop is unambiguous. \eqn{d_k} and
#' \eqn{S_k^\epsilon} belong to a single series, which may appear in more
#' than one pair (e.g. \eqn{d_1} in both the \eqn{X_1\_X_2} and
#' \eqn{X_1\_X_3} bootstraps); re-estimating them here would yield multiple,
#' independently-simulated, non-reconciled bootstrap distributions for the
#' same series-level parameter, with no canonical way to combine them. For a
#' single, canonical bootstrap distribution of \eqn{d_k, S_k^\epsilon} (one
#' per series, regardless of how many pairs it appears in), use [boot.dS]
#' instead.
#'
#' In typical applications, `d`, `Seps` and `S12eps` are all obtained from
#' [estimate] (with `type = "joint"`). However, [boot.S12] does not require
#' these values to originate from those functions and treats them simply as
#' the parameter values defining the bootstrap-generating process for each
#' pair.
#'
#' For each valid pair and each bootstrap replication \eqn{b = 1,\ldots,B}:
#' \enumerate{
#'   \item Bivariate Gaussian white noise
#'   \eqn{\{(\epsilon_{1,t}^{(b)}, \epsilon_{2,t}^{(b)})\}_{t=1}^{n+T}} is
#'   generated with covariance matrix \eqn{\Sigma}, where \eqn{T} is
#'   `boot_control$trunc`.
#'   \item The bootstrap series \eqn{\{(X_{1,t}^{(b)}, X_{2,t}^{(b)})\}} are
#'   constructed via fractional integration of these innovations with memory
#'   parameters \eqn{\hat d_1, \hat d_2}.
#'   \item \eqn{F^{2,(b)}_{k,DFA}(m)}, \eqn{F_{DCCA}^{(b)}(m)} and
#'   \eqn{\rho^{(b)}_{DCCA}(m)} are computed from the bootstrap sample using
#'   [dfadcca.multi] (only \eqn{F_{DCCA}^{(b)}(m)} if `curves = FALSE`).
#'   \item \eqn{\hat S_{12}^{\epsilon,(b)}} is re-estimated from
#'   \eqn{F_{DCCA}^{(b)}(m)}.
#' }
#' Percentile confidence intervals for each window size `m` are obtained
#' from these bootstrap distributions via [summary.S12_bootstrap].
#'
#' # Validity of the bootstrap confidence intervals
#'
#' The bootstrap samples are generated from a bivariate
#' ARFIMA\eqn{(\boldsymbol{0},\boldsymbol{d},\boldsymbol{0})} process with
#' covariance matrix \eqn{\Sigma =
#' [[S_1^\epsilon,S_{12}^\epsilon],[S_{12}^\epsilon,S_2^\epsilon]]}, i.e.
#' with no short-range (ARMA) dependence beyond what
#' \eqn{(d_1,d_2,S_1^\epsilon,S_2^\epsilon,S_{12}^\epsilon)} capture. The
#' reliability of the resulting intervals differs across the quantities
#' returned.
#'
#' \strong{The DFA and DCCA fluctuation functions,} \eqn{F^2_{k,DFA}(m)} and
#' \eqn{F_{DCCA}(m)}. If the observed
#' series follow a general ARFIMA\eqn{(p_k,d_k,q_k)} process, their
#' leading-order expectations acquire a multiplicative scale factor
#' \eqn{\Psi_{kk}} (respectively \eqn{\Psi_{12}}) arising from the ARMA
#' polynomials (Prass and Pumi, 2026, discussion of simulation scenario
#' SC2). Because \eqn{\hat S_k^\epsilon} (respectively \eqn{\hat
#' S_{12}^\epsilon}, from [estimate]) is obtained by matching the same
#' leading-order scale observed in the data, it consistently estimates
#' \eqn{\Psi_{kk}\sigma^2_{\epsilon,k}} (respectively the analogous cross
#' quantity) rather than a short-memory-free innovation (co)variance.
#' Consequently, the \emph{center} of the bootstrap distribution for
#' \eqn{F^2_{k,DFA}(m)} and \eqn{F_{DCCA}(m)} is expected to remain
#' asymptotically well calibrated regardless of any ARMA component. The
#' \emph{width} of the interval, however, reflects only the sampling
#' variability of a pure ARFIMA\eqn{(0,d,0)} process; the theory does not
#' establish that this variability matches that of a series with
#' additional short-range dependence. The confidence intervals for
#' \eqn{F^2_{k,DFA}(m)} and \eqn{F_{DCCA}(m)} should therefore be read as
#' valid under the working assumption that
#' \eqn{(d_1,d_2,S_1^\epsilon,S_2^\epsilon,S_{12}^\epsilon)} adequately
#' summarize the short-range dependence of the series.
#'
#' \strong{The DCCA cross-correlation,} \eqn{\rho_{DCCA}(m)}. Prass and Pumi (2026)
#' show that the probability limit of \eqn{\rho_{DCCA}(m)}, as \eqn{n,m
#' \to \infty}, depends on the process only through \eqn{d_1}, \eqn{d_2}
#' and \eqn{\rho_{12}^\epsilon = \mathrm{Corr}(\epsilon_{1,t},\epsilon_{2,t})}:
#' the scale factors \eqn{\Psi_{kk}} and \eqn{\Psi_{12}} cancel exactly in
#' the ratio that defines this limit. Since \eqn{\hat S_{12}^\epsilon /
#' \sqrt{\hat S_1^\epsilon \hat S_2^\epsilon}} estimates this same ratio
#' consistently, the bootstrap distribution of \eqn{\rho_{DCCA}(m)} is
#' centered at the correct asymptotic target irrespective of any ARMA
#' component in the data. This cancellation, however, is established only
#' as an \eqn{m \to \infty} limit: Prass and Pumi (2026) do not provide a
#' formal result on the finite-\eqn{m} sampling distribution of
#' \eqn{\rho_{DCCA}(m)} under general short-range dependence, and the close
#' agreement they report for finite \eqn{m} in scenario SC2 is empirical
#' (Monte Carlo), for one specific ARMA\eqn{(1,1)} configuration. The width
#' of the confidence interval for \eqn{\rho_{DCCA}(m)} is, like those for
#' \eqn{F^2_{k,DFA}(m)} and \eqn{F_{DCCA}(m)}, only guaranteed under the
#' working ARFIMA\eqn{(0,d,0)} assumption — though, unlike those two, its
#' \emph{center} carries a proven asymptotic guarantee against ARMA-induced
#' scale nuisance that the raw fluctuation functions do not share.
#'
#' @return
#' An object of class `"S12_bootstrap"`: a named list with one element per
#' valid pair, each a list containing: matrices `F2dfa1`, `F2dfa2`, `Fdcca` and
#' `rho` (rows = replications, columns = window sizes `m`), present when
#' `curves = TRUE`; and a single-column matrix `S12eps` (rows = replications).
#'
#' The object also has attributes `boot_control`, `pairs`, `excluded_pairs`,
#' `series_size` and `curves`.
#'
#' @seealso
#' [estimate] for obtaining `d`, `Seps` and `S12eps`,
#' [boot.dS] for the marginal bootstrap of \eqn{d_k} and \eqn{S_k^\epsilon},
#' [summary.S12_bootstrap] and [print.S12_bootstrap] for output methods.
#'
#' @examples
#' \dontrun{
#' my_data <- matrix(rnorm(1000 * 2), ncol = 2)
#' colnames(my_data) <- c("Series1", "Series2")
#'
#' est <- estimate(my_data, type = "joint")
#'
#' # Bootstrap for the S12eps estimator and the confidence bands for the curves
#' boot_result <- boot.S12(
#'   n = nrow(my_data), d = est$d, Seps = est$Seps, S12eps = est$S12eps
#' )
#' print(boot_result)
#' summary(boot_result)
#'
#' # Bootstrap CI for the S12eps estimator only (cheaper: skips DFA/rho)
#' boot_S12 <- boot.S12(
#'   n = nrow(my_data), d = est$d, Seps = est$Seps, S12eps = est$S12eps,
#'   curves = FALSE
#' )
#' }
#'
#' @export
boot.S12 <- function(n, d, Seps, S12eps, boot_control = boot.control(),
                         curves = TRUE) {
  pair_names <- names(S12eps)
  if (is.null(pair_names)) {
    .stop.message(paste0(
      "`S12eps` must be a named numeric vector, with names in \"series1_series2\" ",
      "form (e.g. from `estimate(..., type = \"joint\")$S12eps`)."
    ))
  }
  pair_series <- strsplit(pair_names, "_")
  if (any(lengths(pair_series) != 2)) {
    .stop.message("Every name of `S12eps` must be in \"series1_series2\" form.")
  }
  series1 <- vapply(pair_series, `[`, character(1), 1)
  series2 <- vapply(pair_series, `[`, character(1), 2)

  known_series <- intersect(names(d), names(Seps))
  missing_series <- setdiff(c(series1, series2), known_series)
  if (length(missing_series)) {
    .stop.message(paste0(
      "The following series named in `S12eps` are missing from `d`/`Seps`: ",
      paste(unique(missing_series), collapse = ", ")
    ))
  }

  d1 <- unname(d[series1])
  d2 <- unname(d[series2])
  S1 <- unname(Seps[series1])
  S2 <- unname(Seps[series2])
  S12eps <- unname(S12eps)

  # Bootstrap validity: -0.5 < d < 0.5, positive Seps, and Cauchy-Schwarz
  valid <- is.finite(d1) & is.finite(d2) & d1 > -0.5 & d1 < 0.5 & d2 > -0.5 & d2 < 0.5 &
    is.finite(S1) & is.finite(S2) & is.finite(S12eps) & S1 > 0 & S2 > 0 &
    abs(S12eps) <= sqrt(S1 * S2)
  excluded_pairs <- pair_names[!valid]
  if (length(excluded_pairs)) {
    .warning.message(paste0(
      "The following pairs violate -0.5 < d < 0.5, Seps > 0, or ",
      "|S12eps| <= sqrt(S1 * S2) and were excluded from the bootstrap: ",
      paste(excluded_pairs, collapse = ", ")
    ))
  }
  pair_names <- pair_names[valid]
  d1 <- d1[valid]
  d2 <- d2[valid]
  S1 <- S1[valid]
  S2 <- S2[valid]
  S12eps <- S12eps[valid]
  if (length(pair_names) == 0) {
    .stop.message("No valid pairs available for the bootstrap.")
  }

  boot_control <- .validate.boot_control(boot_control)

  # Bootstrap of a single pair: marginals (d, Seps) fixed, S12eps re-estimated
  fields <- c(if (curves) .pair_curve_names, "S12eps")
  npairs <- length(pair_names)
  boot_pair <- function(i) {
    if (boot_control$report) {
      cat(sprintf("\nPair %d/%d: %s\n", i, npairs, pair_names[i]))
    }
    x_names <- c("X1", "X2")
    config <- list(
      n = n, curves = curves,
      d = setNames(c(d1[i], d2[i]), x_names),
      Sigma = matrix(
        c(S1[i], S12eps[i], S12eps[i], S2[i]), nrow = 2,
        dimnames = list(x_names, x_names)
      ),
      psi = list(
        arfima.expansion(d = d1[i], trunc = boot_control$trunc),
        arfima.expansion(d = d2[i], trunc = boot_control$trunc)
      )
    )
    res <- .boot.run(.boot.rep.S12, fields, boot_control, config)

    for (fld in intersect(names(res), .pair_curve_names)) {
      colnames(res[[fld]]) <- paste0("m", boot_control$m)
    }
    colnames(res$S12eps) <- "S12eps"
    res
  }

  # Pairs are processed serially; one cluster serves all of them
  out <- .boot.with_cluster(
    boot_control, setNames(lapply(seq_len(npairs), boot_pair), pair_names)
  )

  attr(out, "boot_control") <- boot_control
  attr(out, "pairs") <- pair_names
  attr(out, "excluded_pairs") <- excluded_pairs
  attr(out, "series_size") <- n
  attr(out, "curves") <- curves
  class(out) <- c("S12_bootstrap", class(out))
  out
}

#' @title Print method for DCCA bootstrap results
#'
#' @param x An object of class `"S12_bootstrap"` returned by [boot.S12]
#' @param ... Additional arguments
#'
#' @export
print.S12_bootstrap <- function(x, ...) {
  boot_control <- attr(x, "boot_control")
  pairs <- attr(x, "pairs")
  excluded_pairs <- attr(x, "excluded_pairs")

  cat("\n")
  cat("Joint Parametric Bootstrap for DCCA and rho_DCCA\n")
  cat("=================================================\n\n")

  cat(sprintf("%-18s %d\n", "Number of pairs:", length(pairs)))
  cat(sprintf("%-18s %d\n", "Replications:", boot_control$n_boot))

  if (boot_control$parallel) {
    cat(sprintf("%-18s yes (%d cores)\n", "Parallel:", boot_control$n_cores))
  } else {
    cat(sprintf("%-18s no\n", "Parallel:"))
  }

  cat(sprintf(
    "%-18s %d to %d (%d values)\n", "Window sizes:",
    min(boot_control$m), max(boot_control$m), length(boot_control$m)
  ))
  cat(sprintf("%-18s %d\n", "Detrending order:", boot_control$nu))
  cat(sprintf("%-18s %s\n", "Overlap:", boot_control$overlap))
  cat(sprintf("%-18s %d\n", "Random seed:", boot_control$seed))
  cat(sprintf("%-18s %s\n", "Curves (bands):", if (isTRUE(attr(x, "curves"))) "yes" else "no"))

  cat("\nPairs:\n")
  cat("  ", paste(pairs, collapse = ", "), "\n")

  if (length(excluded_pairs)) {
    cat("\nExcluded pairs (Cauchy-Schwarz violated):\n")
    cat("  ", paste(excluded_pairs, collapse = ", "), "\n")
  }

  cat("\n")
  cat("Use summary() for bootstrap statistics.\n")

  invisible(x)
}

#' @title Summary method for `S12_bootstrap` objects
#'
#' @description
#' Computes bootstrap mean, standard error and 95% percentile confidence
#' intervals for the quantities in a `"S12_bootstrap"` object, for every
#' pair: the scalar \eqn{\hat S_{12}^\epsilon} estimator and, for each window
#' size `m`, \eqn{F^2_{1,DFA}(m)}, \eqn{F^2_{2,DFA}(m)}, \eqn{F_{DCCA}(m)} and
#' \eqn{\rho_{DCCA}(m)} (when `boot.S12` was called with
#' `curves = TRUE`).
#'
#' @param object An object of class `"S12_bootstrap"` from [boot.S12].
#'
#' @param Fs Optional; the result of [dfadcca.multi] (with `type =
#'   c("dfa", "dcca", "rho")`), computed on the original data with the same
#'   window sizes `m` used in `object`. When provided, the original point
#'   estimates are attached to the curve summaries.
#'
#' @param S12eps Optional; a named numeric vector as returned by
#'   `estimate(..., type = "joint")$S12eps`, giving the original point estimate of
#'   \eqn{\hat S_{12}^\epsilon} for each pair. When provided, it is attached to
#'   the `S12eps` summary.
#'
#' @param ... Additional arguments (currently ignored).
#'
#' @return
#' A named list (one element per pair), each a list containing, depending on
#' what `object` holds: data.frames `F2dfa1`, `F2dfa2`, `Fdcca` and `rho`,
#' with columns `m`, `boot_mean`, `boot_se`, `boot_ci_lower`, `boot_ci_upper`
#' and (if `Fs` supplied) `point_estimate`; and a one-row data.frame `S12eps`
#' with columns `boot_mean`, `boot_se`, `boot_ci_lower`, `boot_ci_upper` and
#' (if `S12eps` supplied) `point_estimate`.
#'
#' @seealso [print.summary_S12_bootstrap]
#'
#' @export
summary.S12_bootstrap <- function(object, Fs = NULL, S12eps = NULL, ...) {
  pairs <- attr(object, "pairs")
  boot_control <- attr(object, "boot_control")
  if (!is.null(Fs)) .warn.mismatched_m(boot_control$m, Fs$m)

  out <- setNames(
    lapply(pairs, function(pair) {
      s <- strsplit(pair, "_")[[1]]
      boot_pair <- object[[pair]]

      pe <- list(F2dfa1 = NULL, F2dfa2 = NULL, Fdcca = NULL, rho = NULL)
      if (!is.null(Fs)) {
        pe <- list(
          F2dfa1 = .align_point_estimate(boot_control$m, Fs$m, Fs$F2dfa[, s[1]]),
          F2dfa2 = .align_point_estimate(boot_control$m, Fs$m, Fs$F2dfa[, s[2]]),
          Fdcca = .align_point_estimate(boot_control$m, Fs$m, Fs$Fdcca[, pair]),
          rho = .align_point_estimate(boot_control$m, Fs$m, Fs$rhodcca[, pair])
        )
      }

      res <- list()
      if (!is.null(boot_pair$F2dfa1)) {
        res$F2dfa1 <- cbind(m = boot_control$m, .get.summary(boot_pair$F2dfa1, pe$F2dfa1))
        res$F2dfa2 <- cbind(m = boot_control$m, .get.summary(boot_pair$F2dfa2, pe$F2dfa2))
      }
      if (!is.null(boot_pair$Fdcca)) {
        res$Fdcca <- cbind(m = boot_control$m, .get.summary(boot_pair$Fdcca, pe$Fdcca))
      }
      if (!is.null(boot_pair$rho)) {
        res$rho <- cbind(m = boot_control$m, .get.summary(boot_pair$rho, pe$rho))
      }
      if (!is.null(boot_pair$S12eps)) {
        pe_S12 <- if (!is.null(S12eps) && pair %in% names(S12eps)) unname(S12eps[pair]) else NULL
        res$S12eps <- .get.summary(boot_pair$S12eps[, 1], pe_S12)
      }
      res
    }),
    pairs
  )

  attr(out, "boot_control") <- boot_control
  attr(out, "pairs") <- pairs
  class(out) <- "summary_S12_bootstrap"
  out
}

#' @title Print method for `summary_S12_bootstrap` objects
#'
#' @description
#' Prints, for each pair, the bootstrap summary of \eqn{\rho_{DCCA}(m)} (the
#' central quantity of interest for inference) when present, and the
#' bootstrap summary of the \eqn{\hat S_{12}^\epsilon} point estimator when
#' present. The summaries for \eqn{F^2_{1,DFA}(m)}, \eqn{F^2_{2,DFA}(m)} and
#' \eqn{F_{DCCA}(m)} are available in the returned object but are not
#' printed, to avoid excessively long output.
#'
#' @param x An object of class `"summary_S12_bootstrap"`.
#' @param digits Integer; number of significant digits to display. Default `4`.
#' @param ... Additional arguments (currently ignored).
#'
#' @return The input object is returned invisibly.
#'
#' @export
print.summary_S12_bootstrap <- function(x, digits = 4, ...) {
  cat("\n")
  cat("Summary of Joint Parametric Bootstrap for DCCA and rho_DCCA\n")
  cat("=============================================================\n\n")

  pairs <- attr(x, "pairs")
  for (pair in pairs) {
    cat("Pair:", pair, "\n")
    if (!is.null(x[[pair]]$rho)) {
      cat("rho_DCCA(m):\n")
      print(x[[pair]]$rho, row.names = FALSE, digits = digits)
    }
    if (!is.null(x[[pair]]$S12eps)) {
      cat("S12eps (point estimator):\n")
      print(x[[pair]]$S12eps, row.names = FALSE, digits = digits)
    }
    cat("\n")
  }

  cat(
    "F2dfa1, F2dfa2 and Fdcca summaries (when present) are omitted from the\n",
    "printed output but remain available for each pair in the returned\n",
    "object (see object[[pair]]$F2dfa1, $F2dfa2, $Fdcca).\n",
    sep = ""
  )
  invisible(x)
}



#' @title Bivariate Parametric Bootstrap for DFA and DCCA Parameters
#'
#' @description
#' Performs the bivariate parametric bootstrap of Prass and Pumi (2026) for a
#' single pair of series. Correlated bivariate ARFIMA\eqn{(\boldsymbol{0},
#' \boldsymbol{d},\boldsymbol{0})} samples are generated with covariance matrix
#' \eqn{\Sigma = [[S_1^\epsilon,S_{12}^\epsilon],[S_{12}^\epsilon,S_2^\epsilon]]}
#' and, on every replication, \eqn{d_1, d_2, S_1^\epsilon, S_2^\epsilon} are
#' re-estimated from the DFA regressions and \eqn{S_{12}^\epsilon} from the
#' DCCA fluctuation function using the replication's own \eqn{\hat d_1^{(b)},
#' \hat d_2^{(b)}}. This yields joint bootstrap distributions for all five
#' parameters and, optionally, for \eqn{F^2_{k,DFA}(m)}, \eqn{F_{DCCA}(m)} and
#' \eqn{\rho_{DCCA}(m)}.
#'
#' @param n Integer. Sample size of the original time series.
#'
#' @param series_names Optional character vector of length 2. Names of the
#'   time series. If `NULL`, `"X1"` and `"X2"` are used.
#'
#' @param d Numeric vector of length 2. Memory parameters \eqn{d_k} of the two
#'   series (each must be smaller than 0.5). In typical applications, these
#'   values are obtained from [estimate].
#'
#' @param Seps Numeric vector of length 2. Sums of innovation autocovariances
#'   \eqn{S_k^\epsilon} of the two series. In typical applications, these
#'   values are obtained from [estimate].
#'
#' @param S12eps Numeric scalar. Innovation cross-covariance
#'   \eqn{S_{12}^\epsilon}, typically obtained from [estimate]. It must
#'   satisfy the Cauchy-Schwarz inequality \eqn{|S_{12}^\epsilon| \leq
#'   \sqrt{S_1^\epsilon S_2^\epsilon}}; otherwise \eqn{\Sigma} is not positive
#'   semidefinite, the bootstrap cannot be performed and an error is raised.
#'
#' @param boot_control List. Bootstrap configuration, usually from
#'   [boot.control].
#'
#' @param curves Logical; if `TRUE` (default), the bootstrap replicates of
#'   \eqn{F^2_{1,DFA}(m)}, \eqn{F^2_{2,DFA}(m)}, \eqn{F_{DCCA}(m)} and
#'   \eqn{\rho_{DCCA}(m)} are also returned. Set to `FALSE` to save memory and
#'   computing time when only the parameters are of interest.
#'
#' @details
#' Because the two series form a single pair, re-estimating \eqn{d_k} and
#' \eqn{S_k^\epsilon} on each replication is well defined. For more than two
#' series, a series belongs to several pairs and this would produce
#' non-reconciled bootstrap distributions for the same marginal parameters;
#' use [boot.dS] for the marginal parameters and [boot.S12] for the pairs
#' in that case.
#'
#' @return
#' An object of class `"dS12_bootstrap"`, a list of matrices with one row
#' per replication: `d` and `Seps` (columns = series), `S12eps` (one column)
#' and, when `curves = TRUE`, `F2dfa1`, `F2dfa2`, `Fdcca` and `rho` (columns =
#' window sizes `m`). Attributes: `boot_control`, `series_names`, `pair`,
#' `series_size`, `curves` and `estimates` (the `d`, `Seps` and `S12eps`
#' supplied).
#'
#' @seealso
#' [estimate] for the point estimates, [boot.dS] and [boot.S12] for the
#' multi-series bootstrap, [summary.dS12_bootstrap] for output.
#'
#' @examples
#' \dontrun{
#' my_data <- matrix(rnorm(1000 * 2), ncol = 2)
#' colnames(my_data) <- c("Series1", "Series2")
#'
#' est <- estimate(my_data, type = "joint")
#' boot_result <- boot.dS12(
#'   n = nrow(my_data), series_names = names(est$d),
#'   d = est$d, Seps = est$Seps, S12eps = est$S12eps
#' )
#' print(boot_result)
#' summary(boot_result)
#' }
#'
#' @export
boot.dS12 <- function(n = 100, series_names = NULL, d, Seps, S12eps,
                           boot_control = boot.control(), curves = TRUE) {
  # validate inputs
  if (length(d) != 2 || length(Seps) != 2 || length(S12eps) != 1) {
    .stop.message("`d` and `Seps` must have length 2 and `S12eps` length 1")
  }
  if (is.null(series_names)) {
    series_names <- c("X1", "X2")
  } else if (length(series_names) != 2) {
    .stop.message("`series_names` must have length 2")
  }
  d <- unname(d)
  Seps <- unname(Seps)
  S12eps <- unname(S12eps)
  if (any(!is.finite(d) | d <= -0.5 | d >= 0.5)) {
    .stop.message("Both `d` values must satisfy -0.5 < d < 0.5")
  }
  if (any(!is.finite(Seps) | Seps <= 0)) {
    .stop.message("Both `Seps` values must be finite and positive")
  }

  # Cauchy-Schwarz: Sigma must be positive semidefinite
  if (abs(S12eps) > sqrt(prod(Seps))) {
    .stop.message(paste0(
      "|S12eps| exceeds sqrt(S1 * S2) (Cauchy-Schwarz violated): the ",
      "covariance matrix is not positive semidefinite and the bivariate ",
      "bootstrap cannot be performed."
    ))
  }

  boot_control <- .validate.boot_control(boot_control)
  pair <- paste(series_names, collapse = "_")

  # Nothing is held fixed: d, Seps and S12eps are re-estimated on every
  # replication
  x_names <- c("X1", "X2")
  config <- list(
    n = n, curves = curves,
    Sigma = matrix(
      c(Seps[1], S12eps, S12eps, Seps[2]), nrow = 2,
      dimnames = list(x_names, x_names)
    ),
    psi = list(
      arfima.expansion(d = d[1], trunc = boot_control$trunc),
      arfima.expansion(d = d[2], trunc = boot_control$trunc)
    )
  )
  fields <- c("d", "Seps", "S12eps", if (curves) .pair_curve_names)
  out <- .boot.with_cluster(
    boot_control, .boot.run(.boot.rep.dS12, fields, boot_control, config)
  )

  # Name the columns of the results
  colnames(out$d) <- colnames(out$Seps) <- series_names
  colnames(out$S12eps) <- "S12eps"
  for (fld in intersect(names(out), .pair_curve_names)) {
    colnames(out[[fld]]) <- paste0("m", boot_control$m)
  }

  # Add metadata
  attr(out, "boot_control") <- boot_control
  attr(out, "series_names") <- series_names
  attr(out, "pair") <- pair
  attr(out, "series_size") <- n
  attr(out, "curves") <- curves
  attr(out, "estimates") <- list(
    d = setNames(d, series_names), Seps = setNames(Seps, series_names),
    S12eps = setNames(S12eps, pair)
  )
  class(out) <- c("dS12_bootstrap", class(out))
  out
}

#' @title Print method for bivariate bootstrap results
#'
#' @param x An object of class `"dS12_bootstrap"` from [boot.dS12].
#' @param ... Additional arguments (currently ignored).
#'
#' @export
print.dS12_bootstrap <- function(x, ...) {
  boot_control <- attr(x, "boot_control")

  cat("\n")
  cat("Bivariate Parametric Bootstrap for DFA and DCCA\n")
  cat("===============================================\n\n")
  cat(sprintf("%-18s %s\n", "Pair:", attr(x, "pair")))
  cat(sprintf("%-18s %d\n", "Replications:", boot_control$n_boot))
  if (boot_control$parallel) {
    cat(sprintf("%-18s yes (%d cores)\n", "Parallel:", boot_control$n_cores))
  } else {
    cat(sprintf("%-18s no\n", "Parallel:"))
  }
  cat(sprintf(
    "%-18s %d to %d (%d values)\n", "Window sizes:",
    min(boot_control$m), max(boot_control$m), length(boot_control$m)
  ))
  cat(sprintf("%-18s %d\n", "Detrending order:", boot_control$nu))
  cat(sprintf("%-18s %s\n", "Overlap:", boot_control$overlap))
  cat(sprintf("%-18s %d\n", "Random seed:", boot_control$seed))
  cat(sprintf("%-18s %s\n", "Curves stored:", if (isTRUE(attr(x, "curves"))) "yes" else "no"))
  cat("\nUse summary() for bootstrap statistics.\n")
  invisible(x)
}

#' @title Summary method for `dS12_bootstrap` objects
#'
#' @description
#' Computes bootstrap mean, standard error and 95% percentile confidence
#' intervals for \eqn{d_k}, \eqn{S_k^\epsilon} and \eqn{S_{12}^\epsilon} and,
#' when the curves were stored, for \eqn{F^2_{k,DFA}(m)}, \eqn{F_{DCCA}(m)} and
#' \eqn{\rho_{DCCA}(m)} at each window size `m`.
#'
#' @param object An object of class `"dS12_bootstrap"`.
#'
#' @param Fs Optional; the result of [dfadcca.multi] (with `type =
#'   c("dfa", "dcca", "rho")`) on the original data, with the same window
#'   sizes as `object`. When provided, the original point estimates are
#'   attached to the curve summaries.
#'
#' @param ... Additional arguments (currently ignored).
#'
#' @return
#' An object of class `"summary_dS12_bootstrap"`: a list with a
#' data.frame `parameters` (one row per parameter) and, when curves were
#' stored, data.frames `F2dfa1`, `F2dfa2`, `Fdcca` and `rho` (one row per `m`).
#'
#' @export
summary.dS12_bootstrap <- function(object, Fs = NULL, ...) {
  boot_control <- attr(object, "boot_control")
  series <- attr(object, "series_names")
  pair <- attr(object, "pair")
  est <- attr(object, "estimates")

  parameters <- do.call(rbind, c(
    lapply(1:2, function(k) {
      cbind(parameter = "d", series = series[k],
            .get.summary(object$d[, k], unname(est$d[k])))
    }),
    lapply(1:2, function(k) {
      cbind(parameter = "Seps", series = series[k],
            .get.summary(object$Seps[, k], unname(est$Seps[k])))
    }),
    list(cbind(parameter = "S12eps", series = pair,
               .get.summary(object$S12eps[, 1], unname(est$S12eps))))
  ))
  rownames(parameters) <- NULL

  out <- list(parameters = parameters)
  if (isTRUE(attr(object, "curves"))) {
    if (!is.null(Fs)) .warn.mismatched_m(boot_control$m, Fs$m)
    pe <- list(F2dfa1 = NULL, F2dfa2 = NULL, Fdcca = NULL, rho = NULL)
    if (!is.null(Fs)) {
      pe <- list(
        F2dfa1 = .align_point_estimate(boot_control$m, Fs$m, Fs$F2dfa[, series[1]]),
        F2dfa2 = .align_point_estimate(boot_control$m, Fs$m, Fs$F2dfa[, series[2]]),
        Fdcca = .align_point_estimate(boot_control$m, Fs$m, Fs$Fdcca[, pair]),
        rho = .align_point_estimate(boot_control$m, Fs$m, Fs$rhodcca[, pair])
      )
    }
    for (fld in c("F2dfa1", "F2dfa2", "Fdcca", "rho")) {
      out[[fld]] <- cbind(m = boot_control$m, .get.summary(object[[fld]], pe[[fld]]))
    }
  }

  attr(out, "boot_control") <- boot_control
  attr(out, "pair") <- pair
  class(out) <- "summary_dS12_bootstrap"
  out
}

#' @title Print method for `summary_dS12_bootstrap` objects
#'
#' @description
#' Prints the bootstrap summary of the parameters and, when stored, of
#' \eqn{\rho_{DCCA}(m)}. The summaries of \eqn{F^2_{k,DFA}(m)} and
#' \eqn{F_{DCCA}(m)} remain available in the returned object.
#'
#' @param x An object of class `"summary_dS12_bootstrap"`.
#' @param digits Integer; number of significant digits to display. Default `4`.
#' @param ... Additional arguments (currently ignored).
#'
#' @return The input object is returned invisibly.
#'
#' @export
print.summary_dS12_bootstrap <- function(x, digits = 4, ...) {
  cat("\n")
  cat("Summary of Bivariate Parametric Bootstrap\n")
  cat("=========================================\n\n")
  cat("Pair:", attr(x, "pair"), "\n\n")
  print(x$parameters, row.names = FALSE, digits = digits)
  if (!is.null(x$rho)) {
    cat("\nrho_DCCA(m):\n")
    print(x$rho, row.names = FALSE, digits = digits)
    cat(
      "\nF2dfa1, F2dfa2 and Fdcca summaries are omitted from the printed\n",
      "output but remain available in the returned object.\n",
      sep = ""
    )
  }
  invisible(x)
}
