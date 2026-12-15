# ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
# Internal.
# Wrapper around the Fortran routine that computes the asymptotic expected
# values of DFA, DCCA and the DCCA correlation coefficient. Performs parameter
# validation and returns only the requested quantities.
# ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
.limf <- function(m = 3, nu = 0, cov.innov = 0,
                  d1 = 0, ar1 = NULL, ma1 = NULL, var.innov1 = 1,
                  d2 = 0, ar2 = NULL, ma2 = NULL, var.innov2 = 1,
                  dfa1 = FALSE, dfa2 = FALSE, dcca = FALSE, rho = FALSE) {
  # validate nu and m
  nu <- as.integer(nu)
  if (length(nu) != 1L || is.na(nu) || nu < 0L) {
    .stop.message("`nu` must be a non-negative integer")
  }
  m <- .check.convert.m(m = m, nu = nu)
  mmax <- max(m) + 1
  lm <- length(m)

  # validate the parameters (M1-M3)
  param1 <- .check.convert.params(ar = ar1, ma = ma1, d = d1, sigma = var.innov1, check.ma.unit = TRUE)
  param2 <- .check.convert.params(ar = ar2, ma = ma2, d = d2, sigma = var.innov2, check.ma.unit = TRUE)
  idlim <- as.integer(c(dfa1, dfa2, dcca, rho))
  nlim <- as.integer(pmax(1, idlim * lm))

  out <- .Fortran(
    "fdlim",
    taus = c(param1$sigma, param2$sigma, as.double(cov.innov)),
    d1 = param1$d,
    p1 = param1$p,
    ar1 = param1$ar,
    q1 = param1$q,
    ma1 = param1$ma,
    d2 = param2$d,
    p2 = param2$p,
    ar2 = param2$ar,
    q2 = param2$q,
    ma2 = param2$ma,
    nm = lm,
    m = m,
    nu = nu,
    nlim = nlim,
    idlim = idlim,
    F2dfa1 = numeric(nlim[1]),
    F2dfa2 = numeric(nlim[2]),
    Fdcca = numeric(nlim[3]),
    rhodcca = 0.0
  )

  name <- c("F2dfa1", "F2dfa2", "Fdcca", "rhodcca")[c(dfa1, dfa2, dcca, rho)]
  return(out[c("m", name)])
}


#' @title Asymptotic Limits of DFA and DCCA Statistics
#'
#' @name dccaLim
#' @order 1
#'
#' @description
#' Computes the asymptotic expected values of the detrended fluctuation
#' analysis (DFA), detrended cross-covariance analysis (DCCA), and the
#' asymptotic detrended cross-correlation coefficient for ARFIMA processes.
#'
#' @details
#' The functions in this family evaluate the theoretical limiting quantities
#' associated with DFA and DCCA statistics for univariate and bivariate
#' ARFIMA processes.
#'
#' The asymptotic expected values are computed from the theoretical covariance
#' structure of the underlying ARFIMA processes using exact analytical
#' expressions implemented in the underlying Fortran routines.
#'
#' ## Available functions
#'
#' \itemize{
#' \item [F2dfaLim] - asymptotic expected value of the detrended variance
#'   \eqn{F^2_{DFA}(m)}.
#'
#' \item [FdccaLim] - asymptotic expected value of the detrended
#'   cross-covariance \eqn{F_{DCCA}(m)}.
#'
#' \item [rhoLim] - asymptotic theoretical counterpart \eqn{\rho_{\lim}(m)} of
#'   the detrended cross-correlation coefficient \eqn{\rho_{DCCA}(m)}. Under mild
#'   assumptions, the empirical \eqn{\rho_{DCCA}(m)} converges in probability to
#'   this theoretical limit. Returns all limiting quantities simultaneously when
#'   `only.rho = FALSE` (default).
#' }
#'
#' ## Mathematical assumptions
#'
#' All processes are assumed to satisfy the assumptions described in
#' [arfima], including
#' \itemize{
#' \item stationary ARFIMA processes;
#' \item \eqn{d_k \in (-1, 1/2)};
#' \item AR polynomials with roots outside the unit circle;
#' \item MA polynomials with no roots on the unit circle;
#' \item finite innovation variances.
#' }
#'
#' ## Window size
#'
#' The argument `m` specifies the window sizes used for the polynomial
#' detrending procedure.
#'
#' Every requested asymptotic quantity is evaluated separately for each
#' supplied value of `m`.
#'
#' ## Innovation covariance
#'
#' The argument `cov.innov` specifies
#' \eqn{\sigma_{12} = \operatorname{Cov}(\varepsilon_{1t},\varepsilon_{2t})},
#'  while `var.innov1` and `var.innov2` correspond to
#' \eqn{\sigma_1^2} and \eqn{\sigma_2^2}, respectively.
#'
#' ## Computational details
#'
#' All functions are wrappers around the same Fortran routine. Depending on
#' the requested output, only the required limiting quantities are computed.
#'
#' Calling [rhoLim] is more efficient than calling [F2dfaLim] and [FdccaLim]
#' separately since the theoretical quantities are evaluated only once.
NULL

#' @name dccaLim
#' @order 2
#'
#' @param m an integer or integer valued vector indicating the size (or sizes)
#' of the window for the polynomial fit.
#'
#' @param d the fractional differencing parameter of the ARFIMA process.
#'
#' @param ar optional: AR coefficients vector (length p).
#'
#' @param ma optional: MA coefficients vector (length q).
#'
#' @param var.innov innovation variance (default = 1).
#'
#' @param nu non-negative integer denoting the polynomial detrending order (default = 0).
#'
#' @param nu non-negative integer denoting the polynomial detrending order (default = 0).
#'
#' @return
#' [F2dfaLim] returns a numeric vector of length `length(m)` containing the
#' asymptotic expected values evaluated at the window sizes specified by `m`.
#'
#' @examples
#' #-------------------------------------------------
#' # DFA limits
#' #-------------------------------------------------
#' # ARFIMA(0,0.4,0) process
#' F2dfaLim(m = c(10, 20, 50), d = 0.4)
#'
#' # ARFIMA(1,0.3,0) with phi_1 = 0.5
#' F2dfaLim(m = 100, d = 0.3, ar = 0.5)
#'
#' @export
F2dfaLim <- function(m = 3, d = 0, ar = NULL, ma = NULL, var.innov = 1, nu = 0) {
  out <- .limf(
    m = m, nu = nu, d1 = d, ar1 = ar, ma1 = ma, var.innov1 = var.innov,
    dfa1 = TRUE
  )$F2dfa1
  class(out) <- "F2dfaLim"
  out
}

#' @name dccaLim
#' @order 3
#'
#' @param d1,d2 fractional differencing parameters for the two processes.
#'
#' @param ar1,ar2 optional: AR coefficients vectors.
#'
#' @param ma1,ma2 optional: MA coefficients vectors.
#'
#' @param var.innov1,var.innov2 innovation variances (default = 1).
#'
#' @param cov.innov cross-innovation covariance (default = 0).
#'
#' @param nu non-negative integer denoting the polynomial detrending order (default = 0).
#'
#' @param nu non-negative integer denoting the polynomial detrending order (default = 0).
#'
#' @return
#' [FdccaLim] returns a numeric vector of length `length(m)` containing the
#' asymptotic expected values of the detrended cross-covariance evaluated at the
#' window sizes specified by `m`.
#'
#' @examples
#' #-------------------------------------------------
#' # DCCA limits
#' #-------------------------------------------------
#' # Two ARFIMA(0,0.4,0) processes
#' FdccaLim(m = c(10, 20, 50), d1 = 0.4, d2 = 0.4)
#'
#' # ARFIMA(1,0.3,0) and ARFIMA(0,0.2,1)
#' FdccaLim(m = 100, d1 = 0.3, ar1 = 0.5, d2 = 0.2, ma2 = 0.3)
#'
#' @export
FdccaLim <- function(m = 3,
                     d1 = 0, ar1 = NULL, ma1 = NULL, var.innov1 = 1,
                     d2 = 0, ar2 = NULL, ma2 = NULL, var.innov2 = 1,
                     cov.innov = 0, nu = 0) {
  out <- .limf(
    m = m, nu = nu,
    d1 = d1, ar1 = ar1, ma1 = ma1, var.innov1 = var.innov1,
    d2 = d2, ar2 = ar2, ma2 = ma2, var.innov2 = var.innov2,
    cov.innov = cov.innov,
    dcca = TRUE
  )$Fdcca
  class(out) <- "FdccaLim"
  out
}

#' @name dccaLim
#' @order 3
#'
#' @param only.rho Logical. If `TRUE` only the limit for \eqn{\rho_{DCCA}}
#' is return.
#'
#' @return
#' [rhoLim] returns a numeric scalar or a list depending on the value of `only`.
#' If `only.rho = TRUE`, returns a numeric scalar containing the asymptotic
#' limit of the detrended cross-correlation coefficient. Otherwise, it returns a
#' list containing:
#' \item{m}{The window sizes.}
#' \item{F2dfa1}{A numeric vector of length `length(m)` containing the
#' asymptotic expected values of the detrended variances for the first process.}
#' \item{F2dfa2}{A numeric vector of length `length(m)` containing the
#' asymptotic expected values of the detrended variances for the second process.}
#' \item{Fdcca}{A numeric vector of length `length(m)` containing the
#' asymptotic expected values of the detrended cross-covariances.}
#' \item{rhodcca}{A numeric scalar containing the asymptotic limit of the
#' detrended cross-correlation coefficient.}
#'
#' @examples
#' #-------------------------------------------------
#' # rho limits
#' #-------------------------------------------------
#' # Two identical ARFIMA(0,0.4,0) processes
#' result <- rhoLim(m = c(10, 20, 50), d1 = 0.4, d2 = 0.4)
#' print(result) # Should be close to 1
#'
#' # Two independent ARFIMA processes
#' result <- rhoLim(m = 100, d1 = 0.3, d2 = 0.2)
#' print(result) # Should be 0
#'
#' @export
rhoLim <- function(m = 3,
                   d1 = 0, ar1 = NULL, ma1 = NULL, var.innov1 = 1,
                   d2 = 0, ar2 = NULL, ma2 = NULL, var.innov2 = 1,
                   cov.innov = 0, only.rho = FALSE, nu = 0) {
  out <- .limf(
    m = m, nu = nu,
    d1 = d1, ar1 = ar1, ma1 = ma1, var.innov1 = var.innov1,
    d2 = d2, ar2 = ar2, ma2 = ma2, var.innov2 = var.innov2,
    cov.innov = cov.innov,
    dfa1 = TRUE, dfa2 = TRUE, dcca = TRUE, rho = TRUE
  )
  if (only.rho) {
    out <- out$rhodcca
    class(out) <- "rhoLim"
    return(out)
  }
  class(out) <- c("F2dfaLim", "FdccaLim", "rhoLim")
  out
}


