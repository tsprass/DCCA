#' @title Point estimates for one or multiple time series
#'
#' @description
#' Computes the DFA (and, for `type = "joint"`, the DCCA and
#' \eqn{\rho_{DCCA}}) fluctuation functions for `data` and, from them, the point
#' estimates of Prass and Pumi (2026): the memory parameters \eqn{d_k} and the
#' sums of innovation autocovariances \eqn{S_k^\epsilon} of every series and,
#' for `type = "joint"`, the innovation cross-covariances
#' \eqn{S_{12}^\epsilon} of every pair of series. No bootstrap is performed;
#' use [bootstrap] on the result for inference.
#'
#' @param data Numeric vector or matrix (or data.frame) with time series as
#'   columns.
#'
#' @param type Character; the type of analysis. `"marginal"` (default) estimates
#'   only \eqn{d_k} and \eqn{S_k^\epsilon}, for any number of series, computing
#'   only the DFA. `"joint"` also estimates \eqn{S_{12}^\epsilon} for every pair
#'   of series (which requires at least two series) and computes the DCCA and
#'   \eqn{\rho_{DCCA}}.
#'
#' @param m Numeric vector of window sizes. Default is `seq(100, 300, by =
#'   10)`.
#'
#' @param nu Integer; polynomial order for detrending. Default is `0`.
#'
#' @param overlap Logical; if `TRUE` (default), use overlapping windows.
#'
#' @param curves Logical; if `TRUE` (default), the fluctuation functions
#'   (`Fs`) are returned together with the estimates. Set to `FALSE` to return
#'   only the estimates and save memory. Note that [update()] needs `Fs` to
#'   re-estimate the parameters under the restrictions \eqn{d_k = 0}.
#'
#' @return
#' An object of class `"marginal_estimates"` or `"joint_estimates"` (both
#' inherit from `"dcca_estimates"`), a list with:
#' \describe{
#'   \item{`Fs`}{DFA (and DCCA and \eqn{\rho_{DCCA}}) results from
#'   [dfadcca.multi] (omitted if `curves = FALSE`).}
#'   \item{`d`, `Seps`}{Named vectors (by series).}
#'   \item{`S12eps`}{Named vector (by pair, `"series1_series2"`) of the
#'   estimated \eqn{S_{12}^\epsilon} (only for `type = "joint"`).}
#' }
#' The sample size and the window sizes, detrending order and overlap used are
#' stored in the attribute `settings`.
#'
#' @seealso
#' [bootstrap] for bootstrap inference based on these estimates.
#'
#' @examples
#' \dontrun{
#' my_data <- matrix(rnorm(1000 * 3), ncol = 3)
#' colnames(my_data) <- c("Series1", "Series2", "Series3")
#'
#' # Memory parameters only
#' est <- estimate(my_data)
#' print(est)
#' summary(est)
#'
#' # Memory parameters and cross-covariances of every pair
#' est_joint <- estimate(my_data, type = "joint")
#'
#' # Estimates only, without the fluctuation functions
#' est_small <- estimate(my_data, type = "joint", curves = FALSE)
#' }
#'
#' @export
estimate <- function(data, type = c("marginal", "joint"),
                     m = seq(100, 300, by = 10), nu = 0, overlap = TRUE,
                     curves = TRUE) {
  type <- match.arg(type)

  # Validate and convert input data to a numeric matrix
  data <- .check.numeric.matrix(x = data, name = "data")
  if (type == "joint" && ncol(data) < 2) {
    .stop.message("`type = \"joint\"` requires at least two series")
  }

  # DFA fluctuation functions, plus DCCA and rho for the joint analysis
  Fs_configs <- list(m = m, nu = nu, overlap = overlap)
  Fs <- .compute.Fs(
    data = data, Fs_configs = Fs_configs,
    type = if (type == "joint") c("dfa", "dcca", "rho") else "dfa"
  )

  # d and Seps from the DFA and, for the joint analysis, S12eps for every pair
  # from the DCCA function
  out <- .estimate.all(Fs)

  # Optionally return the fluctuation functions together with the estimates
  if (curves) out <- c(list(Fs = Fs), out)
  attr(out, "settings") <- list(
    n = nrow(data), m = Fs$m, nu = as.integer(nu), overlap = overlap
  )
  class(out) <- c(paste0(type, "_estimates"), "dcca_estimates")
  out
}

# ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
# Internal
# Prints the tables of estimates of a dcca_estimates object. Shared by
# print.dcca_estimates and print.dcca_estimates_boot so both render them
# identically.
# ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
.print.estimates_table <- function(x, digits = 4) {
  series <- data.frame(
    Series = names(x$d), d = unname(x$d), Seps = unname(x$Seps),
    check.names = FALSE
  )
  title <- if (is.null(x$S12eps)) "Estimated d and Seps" else "Estimated d, Seps and S12eps"
  cat("\n", title, "\n", strrep("=", nchar(title)), "\n\n", sep = "")
  cat(sprintf("%-18s %d\n", "Number of series:", nrow(series)))
  if (is.null(x$S12eps)) {
    cat("\n")
    print(series, row.names = FALSE, digits = digits)
  } else {
    pairs <- data.frame(
      Pair = names(x$S12eps), S12eps = unname(x$S12eps),
      check.names = FALSE
    )
    cat(sprintf("%-18s %d\n\n", "Number of pairs:", nrow(pairs)))
    print(series, row.names = FALSE, digits = digits)
    cat("\n")
    print(pairs, row.names = FALSE, digits = digits)
  }
}

#' @title Print method for `dcca_estimates` objects
#'
#' @param x An object of class `"dcca_estimates"` from [estimate].
#' @param digits Integer; number of significant digits to display. Default `4`.
#' @param ... Additional arguments (currently ignored).
#'
#' @return The input object is returned invisibly.
#'
#' @export
print.dcca_estimates <- function(x, digits = 4, ...) {
  .print.estimates_table(x, digits = digits)
  cat("\nUse summary() for additional information.\n")
  invisible(x)
}

#' @title Summary method for `dcca_estimates` objects
#'
#' @description
#' Summarizes an object of class `"dcca_estimates"`, as returned by
#' [estimate]: the estimation settings (sample size, window sizes, detrending
#' order, overlap), the estimated \eqn{d} and \eqn{S^\epsilon} for each series
#' and, for `type = "joint"`, \eqn{S_{12}^\epsilon} for each pair and, if the
#' fluctuation functions were kept (`curves = TRUE`), the DFA (and DCCA and
#' \eqn{\rho_{DCCA}}) curves in long format.
#'
#' @param object An object of class `"dcca_estimates"`.
#' @param ... Currently ignored.
#'
#' @return
#' An object of class `"summary_dcca_estimates"`, a list with `settings`,
#' `parameters`, `pairs`, and the data frames `dfa`, `dcca` and `rho` (`NULL`
#' if not available), among others.
#'
#' @export
summary.dcca_estimates <- function(object, ...) {
  Fs <- object$Fs

  # Reshape a (m x series/pairs) curve matrix into a long data frame
  long_curve <- function(mat, id, value) {
    if (is.null(mat)) return(NULL)
    out <- data.frame(
      rep(colnames(mat), each = nrow(mat)),
      rep(Fs$m, times = ncol(mat)),
      as.vector(mat)
    )
    names(out) <- c(id, "m", value)
    out
  }

  out <- list(
    settings = attr(object, "settings"),
    parameters = data.frame(
      series = names(object$d), d = object$d, Seps = object$Seps,
      row.names = NULL
    ),
    pairs = if (is.null(object$S12eps)) NULL else data.frame(
      pair = names(object$S12eps), S12eps = unname(object$S12eps),
      row.names = NULL
    ),
    dfa = if (is.null(Fs)) NULL else long_curve(Fs$F2dfa, "series", "F2dfa"),
    dcca = if (is.null(Fs)) NULL else long_curve(Fs$Fdcca, "pair", "Fdcca"),
    rho = if (is.null(Fs)) NULL else long_curve(Fs$rhodcca, "pair", "rhoDCCA"),
    n_series = length(object$d),
    n_pairs = length(object$S12eps)
  )
  class(out) <- "summary_dcca_estimates"
  out
}

#' @title Print method for `dcca_estimates` summaries
#'
#' @description
#' Prints the estimation settings, the estimates and the first rows of the
#' fluctuation function curves. The complete curves are available in the
#' returned object.
#'
#' @param x An object of class `"summary_dcca_estimates"`.
#' @param digits Integer; number of significant digits to display. Default `4`.
#' @param ... Additional arguments (currently ignored).
#'
#' @return The input object is returned invisibly.
#'
#' @export
print.summary_dcca_estimates <- function(x, digits = 4, ...) {
  title <- if (is.null(x$pairs)) {
    "Summary of Estimated d and Seps"
  } else {
    "Summary of Estimated d, Seps and S12eps"
  }
  cat("\n", title, "\n", strrep("=", nchar(title)), "\n\n", sep = "")
  cat(sprintf("%-20s %d\n", "Number of series:", x$n_series))
  if (!is.null(x$pairs)) cat(sprintf("%-20s %d\n", "Number of pairs:", x$n_pairs))

  if (!is.null(x$settings)) {
    s <- x$settings
    cat(sprintf("%-20s %d\n", "Sample size:", s$n))
    cat(sprintf("%-20s %d to %d (%d values)\n", "Window sizes:",
                min(s$m), max(s$m), length(s$m)))
    cat(sprintf("%-20s %d\n", "Detrending order:", s$nu))
    cat(sprintf("%-20s %s\n", "Overlap:", s$overlap))
  }

  cat("\nEstimated d and Seps\n")
  cat("--------------------\n")
  print(x$parameters, row.names = FALSE, digits = digits)

  if (!is.null(x$pairs)) {
    cat("\nEstimated S12eps\n")
    cat("----------------\n")
    print(x$pairs, row.names = FALSE, digits = digits)
  }

  # First rows of each fluctuation function (full curves are in the object)
  curves <- list(
    "DFA fluctuation function" = x$dfa,
    "DCCA fluctuation function" = x$dcca,
    "DCCA cross-correlation" = x$rho
  )
  if (all(vapply(curves, is.null, logical(1)))) {
    cat("\nFluctuation function curves were not stored (curves = FALSE).\n")
  } else {
    for (nm in names(curves)) {
      if (is.null(curves[[nm]])) next
      cat("\n", nm, " (first 5 rows)\n", sep = "")
      cat(strrep("-", nchar(nm) + 15), "\n", sep = "")
      print(utils::head(curves[[nm]], 5), row.names = FALSE, digits = digits)
    }
    cat("\nUse the 'dfa', 'dcca' and 'rho' components to access all rows.\n")
  }
  invisible(x)
}
