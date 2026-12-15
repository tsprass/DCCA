#' @title Parametric bootstrap for DCCA estimates
#'
#' @description
#' Runs the parametric bootstrap of Prass and Pumi (2026) from the point
#' estimates returned by [estimate]. The procedure depends on the type of
#' analysis chosen in [estimate]:
#' \itemize{
#'   \item `"marginal"`: each series is bootstrapped independently
#'   ([boot.dS]), for any number of series, giving confidence intervals for
#'   \eqn{d_k} and \eqn{S_k^\epsilon}.
#'   \item `"joint"` with two series: the bivariate bootstrap ([boot.dS12]),
#'   which re-estimates \eqn{d_k}, \eqn{S_k^\epsilon} and
#'   \eqn{S_{12}^\epsilon} on every replication.
#'   \item `"joint"` with more than two series: the two-stage bootstrap. First,
#'   the marginal parameters of each series are bootstrapped ([boot.dS]); then,
#'   for each pair, the marginal parameters are held fixed and
#'   \eqn{S_{12}^\epsilon} is re-estimated ([boot.S12]).
#' }
#' To bootstrap from fixed parameter values that were not estimated, use
#' [boot.dS], [boot.S12] or [boot.dS12] directly.
#'
#' @param x An object of class `"marginal_estimates"` or `"joint_estimates"`
#'   from [estimate].
#'
#' @param boot_control List. Bootstrap configuration, usually from
#'   [boot.control]. The window sizes `m`, the detrending order `nu` and
#'   `overlap` are always replaced by those used to obtain the estimates, since
#'   the bootstrap replications must be analyzed exactly as the data.
#'
#' @param curves Logical; if `TRUE` (default), the per-replication fluctuation
#'   function curves are kept in the bootstrap (see [boot.dS], [boot.S12] and
#'   [boot.dS12]). Set to `FALSE` to save memory when only the parameters are
#'   of interest.
#'
#' @param ... Additional arguments (currently ignored).
#'
#' @return
#' A list with class `"marginal_estimates_boot"` or `"joint_estimates_boot"`
#' (both inherit from `"dcca_estimates_boot"`) with components:
#' \describe{
#'   \item{`estimates`}{The `x` object.}
#'   \item{`bootstrap`}{The bootstrap results: a `"dS_bootstrap"` object for
#'   `"marginal"`; a `"dS12_bootstrap"` object for `"joint"` with two series;
#'   and a `"joint_bootstrap"` object, a list with elements `marginal` (a
#'   `"dS_bootstrap"`) and `pairs` (a `"S12_bootstrap"`), for `"joint"` with
#'   more than two series.}
#' }
#' Use [summary()] for the bootstrap statistics and [update()] to restrict the
#' parameters whose confidence interval contains zero.
#'
#' @seealso
#' [estimate], [update.dcca_estimates_boot], [boot.control]
#'
#' @examples
#' \dontrun{
#' my_data <- matrix(rnorm(1000 * 3), ncol = 3)
#' colnames(my_data) <- c("Series1", "Series2", "Series3")
#'
#' # Marginal analysis
#' est <- estimate(my_data)
#' boot <- bootstrap(est, boot_control = boot.control(n_boot = 1000))
#' summary(boot)
#'
#' # Joint analysis
#' est_joint <- estimate(my_data, type = "joint")
#' boot_joint <- bootstrap(est_joint, boot_control = boot.control(n_boot = 1000))
#' summary(boot_joint)
#' }
#'
#' @export
bootstrap <- function(x, ...) UseMethod("bootstrap")

# ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
# Internal
# Bootstrap configuration for the bootstrap of `estimates`: the user
# configuration with the m, nu and overlap used to obtain the estimates.
# ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
.boot.control.estimates <- function(estimates, boot_control) {
  boot_control <- .validate.boot_control(boot_control)
  settings <- attr(estimates, "settings")
  boot_control[c("m", "nu", "overlap")] <- settings[c("m", "nu", "overlap")]
  boot_control
}

# ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
# Internal
# Pairs the estimates with their bootstrap, as returned by bootstrap() and
# update().
# ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
.boot.output <- function(estimates, bootstrap, type) {
  out <- list(estimates = estimates, bootstrap = bootstrap)
  class(out) <- c(paste0(type, "_estimates_boot"), "dcca_estimates_boot")
  out
}

#' @rdname bootstrap
#' @method bootstrap marginal_estimates
#' @export
bootstrap.marginal_estimates <- function(x, boot_control = boot.control(),
                                         curves = TRUE, ...) {
  boot_control <- .boot.control.estimates(x, boot_control)
  boot <- boot.dS(
    n = attr(x, "settings")$n, series_names = names(x$d),
    d = x$d, Seps = x$Seps, boot_control = boot_control, curves = curves
  )
  .boot.output(x, boot, "marginal")
}

#' @rdname bootstrap
#' @method bootstrap joint_estimates
#' @export
bootstrap.joint_estimates <- function(x, boot_control = boot.control(),
                                      curves = TRUE, ...) {
  boot_control <- .boot.control.estimates(x, boot_control)
  n <- attr(x, "settings")$n

  if (length(x$d) == 2) {
    # Two series: bivariate bootstrap, nothing held fixed
    boot <- boot.dS12(
      n = n, series_names = names(x$d), d = x$d, Seps = x$Seps,
      S12eps = x$S12eps, boot_control = boot_control, curves = curves
    )
  } else {
    # More than two series: MB1 (marginal bootstrap of each series) and MB2
    # (bootstrap of each pair with the marginal parameters held fixed)
    boot <- list(
      marginal = boot.dS(
        n = n, series_names = names(x$d), d = x$d, Seps = x$Seps,
        boot_control = boot_control, curves = curves
      ),
      pairs = boot.S12(
        n = n, d = x$d, Seps = x$Seps, S12eps = x$S12eps,
        boot_control = boot_control, curves = curves
      )
    )
    class(boot) <- "joint_bootstrap"
  }
  .boot.output(x, boot, "joint")
}

#' @title Print method for `joint_bootstrap` objects
#'
#' @param x An object of class `"joint_bootstrap"` from [bootstrap].
#' @param ... Additional arguments (currently ignored).
#'
#' @export
print.joint_bootstrap <- function(x, ...) {
  cat("\nJoint Parametric Bootstrap (more than two series)\n")
  cat("=================================================\n")
  cat("\n[1] Marginal bootstrap of each series\n")
  print(x$marginal)
  cat("\n[2] Bootstrap of each pair (marginal parameters fixed)\n")
  print(x$pairs)
  invisible(x)
}

#' @title Summary method for `joint_bootstrap` objects
#'
#' @param object An object of class `"joint_bootstrap"` from [bootstrap].
#' @param estimates Optional; the `"joint_estimates"` object from [estimate].
#'   When provided, the point estimates are included in the summaries.
#' @param ... Additional arguments (currently ignored).
#'
#' @return
#' An object of class `"summary_joint_bootstrap"`, a list with the summaries
#' `marginal` (see [summary.dS_bootstrap]) and `pairs` (see
#' [summary.S12_bootstrap]).
#'
#' @export
summary.joint_bootstrap <- function(object, estimates = NULL, ...) {
  out <- list(
    marginal = summary(object$marginal, estimates = estimates),
    pairs = summary(object$pairs, Fs = estimates$Fs, S12eps = estimates$S12eps)
  )
  class(out) <- "summary_joint_bootstrap"
  out
}

#' @title Print method for `summary_joint_bootstrap` objects
#'
#' @param x An object of class `"summary_joint_bootstrap"`.
#' @param digits Integer; number of significant digits to display. Default `4`.
#' @param ... Additional arguments (currently ignored).
#'
#' @return The input object is returned invisibly.
#'
#' @export
print.summary_joint_bootstrap <- function(x, digits = 4, ...) {
  print(x$marginal, digits = digits)
  print(x$pairs, digits = digits)
  invisible(x)
}

#' @title Print method for `dcca_estimates_boot` objects
#'
#' @param x An object of class `"dcca_estimates_boot"` from [bootstrap] or
#'   [update.dcca_estimates_boot].
#' @param digits Integer; number of significant digits to display. Default `4`.
#' @param ... Additional arguments (currently ignored).
#'
#' @return The input object is returned invisibly.
#'
#' @export
print.dcca_estimates_boot <- function(x, digits = 4, ...) {
  .print.estimates_table(x$estimates, digits = digits)
  updated <- attr(x$estimates, "updated_from_zero_ci")
  if (!is.null(updated)) {
    cat("\nd set to 0 for:", paste(updated, collapse = ", "), "\n")
  }
  cat("\nBootstrap results available ($bootstrap, class \"",
      class(x$bootstrap)[1], "\").\n", sep = "")
  cat("Use summary() for bootstrap statistics.\n")
  invisible(x)
}

#' @title Summary method for `dcca_estimates_boot` objects
#'
#' @description
#' Summarizes the bootstrap of an object returned by [bootstrap] or
#' [update.dcca_estimates_boot], passing along the point estimates so that they
#' are shown alongside the bootstrap statistics. See [summary.dS_bootstrap],
#' [summary.dS12_bootstrap] and [summary.joint_bootstrap].
#'
#' @param object An object of class `"dcca_estimates_boot"`.
#' @param ... Additional arguments passed to the summary of the bootstrap.
#'
#' @export
summary.dcca_estimates_boot <- function(object, ...) {
  boot <- object$bootstrap
  est <- object$estimates
  if (inherits(boot, "dS12_bootstrap")) {
    summary(boot, Fs = est$Fs, ...)
  } else {
    summary(boot, estimates = est, ...)
  }
}

#' @title Update estimates and bootstrap under zero restrictions
#'
#' @description
#' S3 methods for the [stats::update] generic. Check whether the bootstrap
#' confidence intervals contain zero and, if so, restrict the parameters, as
#' described in Prass and Pumi (2026):
#' \itemize{
#'   \item If the interval for \eqn{d_k} contains zero, \eqn{d_k} is set to zero
#'   and \eqn{S_k^\epsilon} is re-estimated under this restriction.
#'   \item For a joint analysis, \eqn{S_{12}^\epsilon} is recomputed for the
#'   pairs involving a series whose \eqn{d_k} changed, and set to zero when its
#'   interval contains zero.
#' }
#' Optionally, the affected bootstrap distributions are rerun with the updated
#' values.
#'
#' For a joint analysis, the restrictions can be imposed simultaneously
#' (default) or sequentially (`sequential = TRUE`). In the sequential approach
#' the restrictions on \eqn{d_k} are imposed first and the bootstrap is rerun,
#' so that the restriction on \eqn{S_{12}^\epsilon} is assessed conditionally
#' on the updated memory parameters; this always requires an extra bootstrap.
#' The simultaneous approach avoids it, but does not reassess
#' \eqn{S_{12}^\epsilon} after the memory parameters are updated.
#'
#' @param object An object of class `"dcca_estimates_boot"` from [bootstrap]
#'   (or from a previous call to `update()`). The estimates must have been
#'   obtained with `curves = TRUE` in [estimate].
#'
#' @param alpha Significance level for the confidence intervals used to check
#'   whether zero is contained in the interval. Default is `0.05`.
#'
#' @param rerun_boot Logical; if `TRUE`, reruns the bootstrap for the affected
#'   parameters with the updated values. Default is `FALSE`.
#'
#' @param sequential Logical; only for joint analyses. If `TRUE`, imposes the
#'   restrictions sequentially (see Description). The bootstrap is then
#'   always rerun after updating \eqn{d_k}, and `rerun_boot` only controls the
#'   rerun after \eqn{S_{12}^\epsilon} is set to zero. Default is `FALSE`.
#'
#' @param ... Additional arguments (currently ignored).
#'
#' @return
#' The `object`, with the components:
#' \describe{
#'   \item{`estimates`}{The updated estimates.}
#'   \item{`bootstrap`}{The bootstrap, rerun for the affected parameters when
#'   applicable.}
#'   \item{`zero_in_ci`}{Which confidence intervals contain zero: a named
#'   logical vector (by series) for a marginal analysis, and a list with `d`
#'   (by series) and `S12eps` (by pair) for a joint analysis.}
#' }
#'
#' @seealso
#' [bootstrap], [estimate]
#'
#' @examples
#' \dontrun{
#' my_data <- matrix(rnorm(1000 * 3), ncol = 3)
#' colnames(my_data) <- c("Series1", "Series2", "Series3")
#'
#' est <- estimate(my_data, type = "joint")
#' boot <- bootstrap(est)
#'
#' # Restrict the parameters whose CI contains zero, without rerunning
#' upd <- update(boot)
#'
#' # Also rerun the bootstrap for the affected parameters
#' upd <- update(boot, rerun_boot = TRUE)
#'
#' # Sequential restrictions
#' upd <- update(boot, rerun_boot = TRUE, sequential = TRUE)
#' }
#'
#' @rdname update.dcca_estimates_boot
#' @aliases update.dcca_estimates_boot
#' @export
update.marginal_estimates_boot <- function(object, alpha = 0.05,
                                           rerun_boot = FALSE, ...) {
  zero_in_ci <- .check.zero_in_ci(object$bootstrap, alpha)

  if (!any(zero_in_ci)) {
    message("No series with d confidence interval containing zero")
    object$zero_in_ci <- zero_in_ci
    return(object)
  }

  zero_series <- names(zero_in_ci)[zero_in_ci]
  message("Series with zero in CI: ", paste(zero_series, collapse = ", "))

  # Set d = 0 and re-estimate Seps for the affected series
  object$estimates <- .update.estimates_d0(object$estimates, zero_series)

  if (rerun_boot) {
    message("Running new bootstrap for series with d = 0...")
    object$bootstrap <- .update.boot(
      object$bootstrap, object$estimates, zero_series
    )
  } else {
    cat(
      "\nEstimates updated for series with d set to 0:",
      paste(zero_series, collapse = ", "),
      "\n  - d = 0 (fixed)",
      "\n  - Seps re-estimated under d = 0",
      "\n\nBootstrap distributions NOT updated.",
      "\n  They still reflect the original d estimates.",
      "\n\nTo also update bootstrap distributions with the new d = 0 values:",
      "\n  update(object, rerun_boot = TRUE)\n"
    )
  }

  object$zero_in_ci <- zero_in_ci
  object
}

#' @rdname update.dcca_estimates_boot
#' @aliases update.dcca_estimates_boot
#' @export
update.joint_estimates_boot <- function(object, alpha = 0.05,
                                        rerun_boot = FALSE,
                                        sequential = FALSE, ...) {
  estimates <- object$estimates
  boot <- object$bootstrap

  # Which d (by series) and S12eps (by pair) have zero in the CI
  zero_in_ci <- .check.zero_joint(boot, alpha)
  zero_series <- names(zero_in_ci$d)[zero_in_ci$d]
  zero_pairs <- names(zero_in_ci$S12eps)[zero_in_ci$S12eps]

  if (length(zero_series) == 0 && length(zero_pairs) == 0) {
    message("No parameter with confidence interval containing zero")
    object$zero_in_ci <- zero_in_ci
    return(object)
  }
  message("Parameters with zero in CI: ",
          paste(c(zero_series, zero_pairs), collapse = ", "))

  # Sequential: restrict d first and rerun the bootstrap, so that S12eps is
  # assessed with the updated memory parameters
  if (sequential && length(zero_series) > 0) {
    message("Running new bootstrap with the updated memory parameters...")
    step <- .update.joint.step(
      estimates, boot, zero_series, character(0), rerun = TRUE
    )
    estimates <- step$estimates
    boot <- step$bootstrap
    zero_series <- character(0)

    zero_in_ci$S12eps <- .check.zero_joint(boot, alpha)$S12eps
    zero_pairs <- names(zero_in_ci$S12eps)[zero_in_ci$S12eps]
  }

  # Restrict the remaining parameters (all of them if not sequential)
  pending <- length(zero_series) > 0 || length(zero_pairs) > 0
  if (rerun_boot && pending) {
    message("Running new bootstrap with the updated estimates...")
  }
  step <- .update.joint.step(
    estimates, boot, zero_series, zero_pairs, rerun = rerun_boot
  )

  if (!rerun_boot && pending) {
    cat(
      "\nEstimates updated for parameters with zero in CI:",
      paste(c(zero_series, zero_pairs), collapse = ", "),
      "\n\nBootstrap distributions NOT updated.",
      "\n  They still reflect the estimates before this update.",
      "\n\nTo also update bootstrap distributions with the new values:",
      "\n  update(object, rerun_boot = TRUE)\n"
    )
  }

  object$estimates <- step$estimates
  object$bootstrap <- step$bootstrap
  object$zero_in_ci <- zero_in_ci
  object
}
