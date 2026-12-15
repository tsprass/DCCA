#' @title ARFIMA Models: Simulation and Theoretical Properties
#'
#' @name arfima
#' @order 1
#'
#' @description
#' This package provides comprehensive functions for working with ARFIMA
#' (AutoRegressive Fractionally Integrated Moving Average) models, including
#' simulation and computation of theoretical properties.
#'
#' @details
#' The ARFIMA\eqn{(p,d,q)} process is defined by:
#' \deqn{
#'   \phi(L) (1-L)^d X_t = \theta(L) \varepsilon_t, \quad t \in \mathbb{Z},
#' }
#' where \eqn{L} is the backshift operator, \eqn{\phi} and \eqn{\theta} are
#' autoregressive (AR) and moving average (MA) polynomials, \eqn{d} is the
#' fractional differencing parameter and \eqn{\{\varepsilon_t\}_{t\in
#' \mathbb{Z}}} is white noise process with mean zero and variance
#' \eqn{\sigma^2_\varepsilon}.
#'
#' The main functions include:
#' \itemize{
#'   \item [arfima.sim]: Simulate ARFIMA time series
#'   \item [arfima.acf]: Compute theoretical autocovariance/correlation
#'   \item [arfima.ccf]: Compute theoretical cross-covariance/correlation
#'   \item [arfima.expansion]: Compute the coefficients \eqn{\psi_j} for the
#'   infinite series expansion
#'   \item [arfima.Pi]: Compute the \eqn{\Pi(\ell_1, \ell_2)} values.
#' }
#'
#' @section Mathematical Assumptions:
#'
#' For all functions, the following assumptions are made:
#' \enumerate{
#'   \item \eqn{-1 < d < 1/2}.
#'
#'   \item \eqn{(1-z)^{-d}} is defined through its series expansion, that is,
#'     for \eqn{|z| < 1},
#'     \deqn{
#'       (1-z)^{-d} = \displaystyle\sum_{j = 0}^\infty \pi_j z^j, \quad
#'       \pi_0 = 1, \quad
#'       \pi_j = \dfrac{\Gamma(j+d)}{\Gamma(j+1)\Gamma(d)} I(d \neq 0), \ j\geq 1.
#'     }
#'
#'   \item \eqn{\phi(z)} and \eqn{\theta(z)} are polynomials of degree \eqn{p}
#'     and \eqn{q}, respectively, given by
#'     \deqn{
#'       \phi(z) = 1 - \displaystyle I(p > 0)\sum_{j = 1}^{p}\phi_j z^j
#'       \quad \text{and} \quad
#'       \theta(z) = 1 + \displaystyle I(q > 0)\sum_{j = 1}^{q}\theta_j z^j.
#'     }
#'
#'   \item \eqn{\phi(z)} and \eqn{\theta(z)} have no common roots and \eqn{\phi(z)
#'     \neq 0} for all \eqn{z \in \mathbb{C}} with \eqn{|z| \leq 1}.
#'
#'   \item \eqn{\psi(z)} is defined, for \eqn{|z| < 1}, by
#'     \deqn{
#'       \psi(z) = \dfrac{\theta(z)}{\phi(z)}(1-z)^{-d}
#'       = \sum_{j = 0}^\infty \psi_j z^j.
#'     }
#' }
#'
NULL

#' @rdname arfima
#' @order 2
#'
#' @section Transfer Function Coefficients:
#'
#' The coefficients \eqn{\psi_j} of the infinite series expansion are given by
#' \deqn{
#'  \displaystyle\psi(z) = \dfrac{\theta(z)}{\phi(z)}(1-z)^{-d}
#'                       = \sum_{j = 0}^\infty \psi_j z^j.
#' }
#'
#' @param trunc Integer specifying the number of terms to compute. Default is 10000.
#'
#' @return
#' [arfima.expansion] returns a numeric vector of length `trunc + 1` containing
#' coefficients \eqn{\psi_0, \psi_1, \ldots, \psi_{trunc}}.
#'
#' @examples
#' #------------------------------------------------------
#' # Transfer function coefficients
#' #------------------------------------------------------
#' # Compute the first 11 terms of the expansion for ar = 0.5, ma = 0.3
#' arfima.expansion(ar = 0.5, ma = 0.3, trunc = 10)
#'
#' # Compute the first 11 terms of the expansion for ar = 0.5, ma = 0.3
#' arfima.expansion(ar = 0.5, ma = 0.3, d = 0.2, trunc = 10)
#'
#' @export
arfima.expansion <- function(ar = NULL, ma = NULL, d = 0, trunc = 10000) {
  param <- .check.convert.params(ar = ar, ma = ma, d = d)
  if (trunc < 0) .stop.message("trunc must be non-negative")
  .Fortran("coeffspsik",
           trunc = as.integer(trunc), d = param$d, p = param$p,
           ar = param$ar, q = param$q, ma = param$ma,
           psi = numeric(trunc + 1))$psi
}

#' @rdname arfima
#' @order 3
#'
#' @section \eqn{\Pi(\ell_1, \ell_2)} values:
#'
#' The \eqn{\Pi(\ell_1, \ell_2)} values for ARFIMA processes are given by
#' \deqn{
#'  \Pi(\ell_1, \ell_2) = \sum_{j=0}^{\infty} \pi_{j+\ell_1} \pi_{j+\ell_2}
#' }
#' where \eqn{\{\pi_j\}_{j \geq 0}} are the coefficients of the series expansion
#' for the differencing operator \eqn{(1-z)^{-d}}.
#'
#' The values of \eqn{\Pi(\ell_1, \ell_2)} are computed recursively using the
#' relation derived in Lemma 2.1 of Prass and Pumi (2026). The
#' function first reduces the arguments \eqn{(\ell_1, \ell_2)} to the form
#' \eqn{(0, \ell)} or \eqn{(\ell, 0)} and then applies a closed-form expression
#' based on the Gaussian hypergeometric function.
#'
#' @param ell1,ell2 Integers representing \eqn{\ell_1} and \eqn{\ell_2}.
#' @param d1,d2 Numeric memory parameters in \eqn{(-1, 1/2)}. Default 0.
#'
#' @return
#' [arfima.Pi] returns a numeric value corresponding to \eqn{\Pi(\ell_1, \ell_2)}.
#'
#' @examples
#' #-------------------------------------------------
#' # Computing Pi values
#' #-------------------------------------------------
#' # Basic example with verification
#' pi_val <- arfima.Pi(ell1 = 2, ell2 = 3, d1 = 0.2, d2 = 0.3)
#' # Compare with the truncated sum
#' trunc <- 100000
#' pi1 <- arfima.expansion(d = 0.2, trunc = trunc + 2)
#' pi2 <- arfima.expansion(d = 0.3, trunc = trunc + 3)
#' sum_trunc <- sum(pi1[-c(1:2)] * pi2[-c(1:3)])
#' # pi_val should approximate sum_trunc
#' pi_val
#' sum_trunc
#'
#' # Symmetry only when d1 = d2
#' arfima.Pi(ell1 = 2, ell2 = 3, d1 = 0.2, d2 = 0.2) # d1 = d2
#' arfima.Pi(ell1 = 3, ell2 = 2, d1 = 0.2, d2 = 0.2) # d1 = d2 - should be equal
#'
#' # Not symmetric when d1 != d2
#' arfima.Pi(ell1 = 2, ell2 = 3, d1 = 0.2, d2 = 0.3) # d1 != d2
#' arfima.Pi(ell1 = 3, ell2 = 2, d1 = 0.2, d2 = 0.3) # d1 != d2 - likely different
#'
#' # Negative ell values
#' arfima.Pi(ell1 = -5, ell2 = -3, d1 = 0.2, d2 = 0.3)
#' arfima.Pi(ell1 = -2, ell2 = 0, d1 = 0.2, d2 = 0.3)
#' arfima.Pi(ell1 = 0, ell2 = 2, d1 = 0.2, d2 = 0.3)
#'
#' # Equal ell values (different results for different lags)
#' arfima.Pi(ell1 = 0, ell2 = 0, d1 = 0.2, d2 = 0.3)
#' arfima.Pi(ell1 = 1, ell2 = 1, d1 = 0.2, d2 = 0.3)
#' arfima.Pi(ell1 = 2, ell2 = 2, d1 = 0.2, d2 = 0.3)
#'
#' @export
arfima.Pi <- function(ell1, ell2, d1 = 0, d2 = 0) {
  if (any(c(d1, d2) <= -1) || any(c(d1, d2) >= 1/2))
    .stop.message("d1 and d2 must satisfy -1 < d1, d2 < 1/2")

  correction <- 0
  if (ell1 > ell2) {
    l1 <- ell1 - ell2
    l2 <- 0
    if (ell2 > 0) {
      # subtract the sum of
      # pi_{1, t + l1} * pi_{2, t}, 0 <= t <= ell2 - 1
      pik1 <- arfima.expansion(d = d1, trunc = ell1 - 1)
      pik2 <- arfima.expansion(d = d2, trunc = ell2 - 1)
      correction <- sum(pik1[(l1 + 1):ell1] * pik2)
    }
  } else {
    l1 <- 0
    l2 <- ell2 - ell1
    if (ell1 > 0) {
      # subtract the sum of
      # pi_{1, t} * pi_{2, t  + l2}, 0 <= t <= ell1 - 1
      pik1 <- arfima.expansion(d = d1, trunc = ell1 - 1)
      pik2 <- arfima.expansion(d = d2, trunc = ell2 - 1)
      correction <- sum(pik1 * pik2[(l2 + 1):ell2])
    }
  }
  out <- .Fortran("pivalues",
                  d1 = as.double(d1), d2 = as.double(d2),
                  ell1 = as.integer(l1), ell2 = as.integer(l2),
                  Pi = matrix(0.0, nrow = max(l1, l2) + 1, ncol = 2)
  )
  pi_out <- if (l1 > l2) out$Pi[l1 + 1, 1] else out$Pi[l2 + 1, 2]
  return(pi_out - correction)
}

#' @rdname arfima
#' @order 4
#'
#' @section Simulation:
#'
#' The simulation is performed using the truncated MA(\eqn{\infty})
#' representation:
#' \deqn{
#'  X_t = \sum_{k=0}^{\text{trunc}} \psi_k \varepsilon_{t-k}
#' }
#' where \eqn{\psi_k} are the coefficients of the series expansion
#' \deqn{
#'  \psi(z) = \dfrac{\theta(z)}{\phi(z)}(1-z)^{-d} = \sum_{j = 0}^\infty \psi_j z^j.
#'  }
#' If `psi` is provided, it is used directly; otherwise, it is computed from the
#' specified `d`, `ar`, and `ma` parameters.
#'
#' @param n Integer. The length of the time series to be generated.
#'
#' @param d A numeric value corresponding to the long memory parameter. Must be
#'   smaller than 1/2. Default is `d = 0`.
#'
#' @param ar A numeric vector representing the AR coefficient \eqn{\phi_1,
#'   \cdots, \phi_p}. If NULL, \eqn{p} is assumed zero. The roots of the
#'   corresponding polynomial must lie outside the unit circle.
#'
#' @param ma A numeric vector representing the MA coefficient \eqn{\theta_1,
#'   \cdots, \theta_q}. If NULL, then \eqn{q} is assumed zero.
#'
#' @param psi Numeric vector (Optional). The coefficients of the infinite series
#'   expansion \eqn{\psi(z)}. If provided, the parameters `d`, `ar`, `ma` and
#'   `trunc` are ignored and the simulation uses these coefficients directly.
#'   Default is `NULL`.
#'
#' @param trunc Integer. The truncation order for the infinite series expansion.
#'   Determines how many past error terms are considered. If `psi` is provided,
#'   this parameter is set to `length(psi) - 1`. If `d = 0` and `ar = NULL`,
#'   this parameter is set to `length(ma)`. Default is 10000.
#'
#' @param innov Numeric vector. A vector of innovations (white noise). If
#'   provided, must have length equal to `n + trunc + 1`. If `trunc = 0`, only
#'   the first `n` elements of `innov` are used.
#'
#' @return
#' [arfima.sim] returns a numeric vector of length \code{n} containing the
#' simulated time series.
#'
#' @examples
#' #-------------------------------------------------
#' # Simulating ARFIMA processes
#' #-------------------------------------------------
#' trunc <- 10000
#' n <- 1000
#' innov <- rnorm(n + trunc + 1)
#'
#' # Simulate a long memory process (ARFIMA(0, 0.4, 0))
#' x_long <- arfima.sim(n = n, d = 0.4, innov = innov, trunc = trunc)
#' plot.ts(x_long)
#'
#' # Simulate an ARFIMA(1, 0.3, 1) with specific coefficients
#' x_arfima <- arfima.sim(n = n, d = 0.3, ar = 0.5, ma = -0.4,
#'                        innov = innov, trunc = trunc)
#' plot.ts(x_arfima)
#'
#' # Simulate using precomputed psi coefficients
#' psi <- arfima.expansion(ar = 0.5, ma = 0.3, d = 0.2, trunc = 500)
#' innov <- rnorm(1501)
#' x <- arfima.sim(n = 1000, psi = psi, innov = innov)
#' plot.ts(x)
#'
#' @export
arfima.sim <- function(n, d = 0, ar = NULL, ma = NULL, psi = NULL,
                       trunc = 10000, innov) {
  if (n <= 0) .stop.message("Argument 'n' must be a positive integer.")

  if (!is.null(psi)) {
    # If psi is provided, it determines the truncation level.
    trunc <- length(psi) - 1
    return(.Fortran(
      "arfimasimrep",
      n = as.integer(n), x = numeric(n),
      trunc = as.integer(trunc), eps = as.double(innov),
      psi = as.double(psi))$x)
  }

  # If psi is not provided, determine parameters from ar, ma, d.
  param <- .check.convert.params(ar = ar, ma = ma, d = d)

  # For a pure MA(q) process, the expansion is finite.
  if (abs(param$d) < .Machine$double.eps && param$p == 0) trunc <- param$q

  # The simulation requires n + trunc innovations for the burn-in period.
  # The Fortran code expects a vector of this length.
  required_len <- n + trunc
  if (length(innov) < required_len) {
    .stop.message(paste0(
      "Vector 'innov' must have at least ", required_len, " elements."))
  }

  .Fortran("arfimaSim",
           n = as.integer(n), x = numeric(n), d = as.double(d),
           p = param$p, ar = param$ar, q = param$q, ma = param$ma,
           trunc = as.integer(trunc), eps = as.double(innov)
  )$x
}

#' @rdname arfima
#' @order 5
#'
#' @section Theoretical Autocovariance/Autocorrelation:
#'
#' The autocovariance function \eqn{\gamma(h)} is computed as follows
#'
#' * ARMA\eqn{(p,q)}, for \eqn{0 \leq p,q \leq 1}:
#' \deqn{
#'  \gamma(h) =
#'  \begin{cases}
#'   \dfrac{(1 + 2\phi\theta + \theta^2)\sigma2_\varepsilon^2}{1 - \phi^2}, & h = 0\\
#'   & \\
#'   \dfrac{\phi^{|h|-1} (\theta + \phi) (1+\theta\phi)\sigma2_\varepsilon^2}{1 - \phi^2}, & |h| \geq 1,
#'  \end{cases}
#' }
#' with recursion \eqn{\gamma(h+1) = \phi \gamma(h)}, if \eqn{h > 1}.
#'
#' * ARFIMA\eqn{(0,d,q)}:
#' \deqn{
#'   \gamma(h) = \displaystyle\sigma2_\varepsilon^2 \sum_{i=0}^{q} \sum_{j=0}^{q} \theta_i \theta_j\Pi(0, h + i - j).
#' }
#' where
#' \deqn{
#'  \Pi(0,\ell) = \displaystyle\sum_{j = 0}^\infty\pi_{j}\pi_{j+\ell}, \quad
#'  \Pi(0, -\ell) = \Pi(\ell,0), \quad \ell \geq 0.
#' }
#'
#' * The general ARFIMA\eqn{(p,d,q)} implementation uses the general formula:
#'   \deqn{
#'   \gamma(h) = \displaystyle\sigma2_\varepsilon^2\sum_{j=0}^{T-h} \psi_j \psi_{j+h}
#'   }
#'  where \eqn{T} is the truncation parameter.
#'
#' @param lag.max integer; the maximum lag to compute the autocovariance.
#'
#' @param var.innov numeric; innovation variance. Default is `var.innov = 1`.
#'
#' @param trunc integer; truncation parameter for infinite sums. Default is
#'   `trunc = 10000`. Only used if the `ar` is not `NULL`.
#'
#' @param type character; string giving the type of acf to be computed. Allowed
#'   values are `"covariance"` (the default) or `"correlation"`. Will be
#'   partially matched.

#' @return
#' [arfima.acf] returns a numeric vector of length `lag.max + 1` the autocovariance
#' values for \eqn{0 \le h \le } `lag.max + 1`
#'
#' @examples
#' #-------------------------------------------------
#' # Theoretical Autocovariance/Autocorrelation
#' #-------------------------------------------------
#' # ARFIMA(0,d,0) (fractional noise)
#' plot(arfima.acf(lag.max = 10, d = 0.3, var.innov = 1))
#'
#' # ARFIMA(1,d,0)
#' plot(arfima.acf(lag.max = 10, d = 0.2, ar = 0.5, var.innov = 1))
#'
#' # ARFIMA(0,d,1)
#' plot(arfima.acf(lag.max = 10, d = 0.2, ma = 0.3, var.innov = 1))
#'
#' # ARFIMA(1,d,1)
#' plot(arfima.acf(lag.max = 10, d = 0.1, ar = 0.5, ma = 0.3, var.innov = 1))
#'
#' # Theoretical autocorrelation
#' plot(arfima.acf(lag.max = 10, d = 0.3, type = "correlation"))
#'
#' @export
arfima.acf <- function(lag.max = 10, ar = NULL, ma = NULL, d = 0,
                       var.innov = 1, trunc = 10000, type = "covariance") {
  # check and convert parameters
  param <- .check.convert.params(ar = ar, ma = ma, d = d, sigma = var.innov)
  if (trunc < 0) {
    .stop.message("trunc must be non-negative")
  }
  if (!is.null(ar) & trunc < lag.max) {
    .stop.message(
      paste0(
        "when the AR order is positive the ACF is computed\n",
        "using the infinite series expansion.\n",
        "Current truncation point is `trunc = `", trunc, "\n",
        "`lag.max` is currently set to ", lag.max, "\n",
        "Unable to compute the ACF for lags higher than `trunc`\n",
        "Please, increase `trunc`"
      )
    )
  }

  out <- .Fortran(
    "ARFIMAccf", hmax = as.integer(lag.max),
    d1 = param$d, p1 = param$p, ar1 = param$ar, q1 = param$q, ma1 = param$ma,
    d2 = param$d, p2 = param$p, ar2 = param$ar, q2 = param$q, ma2 = param$ma,
    tau12 = param$sigma, trunc = as.integer(trunc), uni = 1L,
    ccf = numeric(2 * lag.max + 1)
  )

  type <- match.arg(type, c("covariance", "correlation"))
  if (type == "correlation") out$ccf <- out$ccf / out$ccf[lag.max + 1]

  structure(
    list(acf = out$ccf[(lag.max + 1):(2 * lag.max + 1)],
         lag = 0:lag.max, type = type),
    class = "arfima.acf"
  )
}

#' @rdname arfima
#' @order 6
#'
#' @section Theoretical Cross-Covariance/Cross-Correlation:
#'
#' The cross-covariance function \eqn{\gamma_{12}(h)} between two ARFIMA
#' processes \eqn{X_{1t}} and \eqn{X_{2t}}, with innovation covariance
#' \eqn{\sigma_{12} = \text{Cov}(\varepsilon_{1t},\varepsilon_{2t})} is
#' computed as follows:
#'
#' * Two ARMA\eqn{(p_k,q_k)} processes with \eqn{0 \leq p_k,q_k \leq 1},
#' for \eqn{k \in \{1,2\}}:
#' \deqn{
#' \gamma_{12}(h) =
#'  \begin{cases}
#'  \sigma_{12} \dfrac{1 + \phi_1\theta_2 + \theta_1\phi_2 + \theta_1\theta_2}{1 - \phi_1\phi_2}, & h = 0,\\
#'  &\\
#'  (\phi_1 \gamma_{12}(0) + \theta_1 \sigma_{12})I(h > 0) +  (\phi_2 \gamma_{12}(0) + \theta_2 \sigma_{12})I(h < 0), & |h| = 1,\\
#'  &\\
#'  (\phi_1 \gamma_{12}(h-1))I(h > 0) + (\phi_2 \gamma_{12}(|h|+1))I(h < 0), & |h| \leq 2.
#'  \end{cases}
#' }
#'
#' * Two ARFIMA\eqn{(0,d_k,q_k)} processes:
#' \deqn{
#' \gamma_{12}(h) = \displaystyle\sigma_{12} \sum_{i=0}^{q_1} \sum_{j=0}^{q_2} \theta_{1i} \theta_{2j}\Pi(d_1,d_2, h + i - j).
#' }
#' where
#' \deqn{
#' \Pi(0,\ell) = \displaystyle\sum_{k = 0}^\infty\pi_{1k}\pi_{2,k+\ell}, \quad \Pi(0, -\ell) = \Pi(\ell,0), \quad j \geq 1.
#' }
#'
#' * The general case:
#' \deqn{
#'   \gamma_{12}(h) = \begin{cases}
#'    \displaystyle\sigma_{12} \sum_{j=0}^{T} \psi_{1j} \psi_{2,j+h}, \quad h \geq 0\\
#'    ~\\
#'    \displaystyle\sigma_{12} \sum_{j=0}^{T} \psi_{1,j+|h|} \psi_{2j}, \quad h < 0.
#'   \end{cases}
#'   }
#'   where \eqn{T} is the truncation parameter.
#'
#' @param lag.max integer; the maximum lag to compute the cross-covariance.
#'   The function returns lags from \eqn{-}lag.max to \eqn{+}lag.max.
#'
#' @param d1,d2 numeric; fractional differencing parameters. Default is `d1 = d2 = 0`.
#'  Must satisfy `-1 < d1, d2 < 1/2`.
#'
#' @param ar1,ar2 numeric vectors; AR coefficients. Default is `ar1 = ar2 = NULL`.
#'
#' @param ma1,ma2 numeric vectors; MA coefficients. Default is `ma1 = ma2 = NULL`.
#'
#' @param var.innov1,var.innov2 numeric; innovation variances. Only required if `type =
#'   cross-correlation`. Default is `var.innov1 = var.innov2 = 1`.
#'
#' @param cov.innov numeric; cross-covariance of innovations between the two processes.
#'   Default is `cov.innov = 0`.
#'
#' @param trunc integer; truncation parameter for infinite sums. Default is
#'   `trunc = 10000`. Only used if AR terms are included.
#'
#' @param type character; string giving the type of function to be computed.
#'   Allowed values are `"cross-covariance"` (the default) or `"cross-correlation"`.
#'   Will be partially matched.
#'
#' @return
#' [arfima.ccf] returns a numeric vector of length `2*lag.max + 1` containing
#'  the cross-covariance values for  `-(lag.max + 1)` \eqn{\le h \le} `lag.max + 1`
#'
#'
#' @examples
#' #-------------------------------------------------
#' # Theoretical Cross-covariance/Cross-correlation
#' #-------------------------------------------------
#' # CCF between two pure FD processes
#' plot(arfima.ccf(lag.max = 10, d1 = 0.3, d2 = 0.2, cov.innov = 0.5))
#'
#' # CCF between an ARFIMA(1,d,0) and an ARFIMA(0,d,1)
#' plot(arfima.ccf(lag.max = 10, d1 = 0.2, ar1 = 0.5,
#'                 d2 = 0.1, ma2 = 0.3, cov.innov = 0.8))
#'
#' # CCF between two independent ARFIMA processes
#' plot(arfima.ccf(lag.max = 10, d1 = 0.3, d2 = 0.4, cov.innov = 0))
#'
#' # CCF with same process on both sides (gives autocovariance)
#' plot(arfima.ccf(lag.max = 10, d1 = 0.3, d2 = 0.3,
#'                 ar1 = 0.5, ar2 = 0.5, cov.innov = 1))
#'
#' # Theoretical cross-correlation
#' plot(arfima.ccf(lag.max = 10, d1 = 0.3, d2 = 0.2, cov.innov = 0.5,
#'                  type = "cross-correlation"))
#' @export
arfima.ccf <- function(lag.max = 10, ar1 = NULL, ma1 = NULL, d1 = 0,
                       ar2 = NULL, ma2 = NULL, d2 = 0,
                       var.innov1 = 1, var.innov2 = 1,
                       cov.innov = 0, trunc = 10000,
                       type = "cross-covariance") {
  # check and convert parameters for Process 1
  param1 <- .check.convert.params(ar = ar1, ma = ma1, d = d1, sigma = cov.innov)

  # check and convert parameters for Process 2
  param2 <- .check.convert.params(ar = ar2, ma = ma2, d = d2)

  if (trunc < 0) {
    .stop.message("trunc must be non-negative")
  }
  if (!is.null(c(ar1, ar2)) & trunc < lag.max) {
    .stop.message(
      paste0(
        "when any AR order is positive, the CCF is computed\n",
        "using the infinte series expansion.\n",
        "Current truncation point is `trunc = `", trunc, "\n",
        "`lag.max` is currently set to ", lag.max, "\n",
        "Unable to compute the CCF for lags higher than `trunc`\n",
        "Please, increase `trunc`"
      )
    )
  }

  # compute the CCF using Fortran routine
  out <- .Fortran(
    "ARFIMAccf",
    hmax = as.integer(lag.max),
    d1 = param1$d, p1 = param1$p, ar1 = param1$ar,
    q1 = param1$q, ma1 = param1$ma,
    d2 = param2$d, p2 = param2$p, ar2 = param2$ar,
    q2 = param2$q, ma2 = param2$ma,
    tau12 = param1$sigma, trunc = as.integer(trunc), uni = 0L,
    ccf = numeric(2 * lag.max + 1)
  )

  type <- match.arg(type, c("cross-covariance", "cross-correlation"))

  # normalize for cross-correlation
  if (type == "cross-correlation") {
    # get variances of each process
    acf1 <- arfima.acf(
      lag.max = 0, ar = ar1, ma = ma1, d = d1,
      var.innov = var.innov1, trunc = trunc, type = "covariance"
    )
    acf2 <- arfima.acf(
      lag.max = 0, ar = ar2, ma = ma2, d = d2,
      var.innov = var.innov2, trunc = trunc, type = "covariance"
    )

    denom <- sqrt(acf1$acf[1] * acf2$acf[1])
    if (denom > 0) {
      out$ccf <- out$ccf / denom
    } else {
      out$ccf <- rep(0, length(out$ccf))
    }
  }

  structure(
    list(ccf = out$ccf, lag = (-lag.max):lag.max, type = type),
    class = "arfima.ccf"
  )
}


#' @title Print Methods for Theoretical ACF and CCF Objects
#'
#' @description
#' Prints a concise summary of an object returned by [arfima.acf] or
#' [arfima.ccf].
#'
#' @details
#' These methods display a brief summary containing the type of function,
#' the maximum lag available, and a reminder that the corresponding plot can
#' be produced using [plot].
#'
#' The underlying autocovariance, autocorrelation, cross-covariance or
#' cross-correlation values are stored in the object and can be accessed
#' directly through its components.
#'
#' @param x An object of class `"arfima.acf"` or `"arfima.ccf"`.
#'
#' @param ... Further arguments passed to or from other methods. Currently
#' ignored.
#'
#' @return
#' Invisibly returns `x`.
#'
#' @examples
#' acf <- arfima.acf(lag.max = 20, d = 0.3)
#' acf
#'
#' ccf <- arfima.ccf(lag.max = 20, d1 = 0.3, d2 = 0.2, cov.innov = 0.5)
#' ccf
#'
#' @name print.arfima
NULL

#' @rdname print.arfima
#' @export
print.arfima.acf <- function(x, ...) {
  cat(
    switch(
      x$type,
      covariance = "Theoretical Autocovariance Function\n\n",
      correlation = "Theoretical Autocorrelation Function\n\n"
    )
  )
  cat("Class:", class(x)[1], "\n")
  cat("Maximum lag:", max(x$lag), "\n")
  cat("Type:", x$type, "\n\n")
  cat("Use plot() for visualization.\n")
  invisible(x)
}

#' @rdname print.arfima
#' @export
print.arfima.ccf <- function(x, ...) {
  cat(
    switch(
      x$type,
      "cross-covariance" =
        "Theoretical Cross-Covariance Function\n\n",
      "cross-correlation" =
        "Theoretical Cross-Correlation Function\n\n"
    )
  )
  cat("Class:", class(x)[1], "\n")
  cat("Maximum lag:", max(abs(x$lag)), "\n")
  cat("Type:", x$type, "\n\n")
  cat("Use plot() for visualization.\n")
  invisible(x)
}

#' @title Plot Methods for Theoretical ACF and CCF Objects
#'
#' @description
#' Produces a plot of an object returned by [arfima.acf] or [arfima.ccf].
#'
#' @details
#' The default plot displays the theoretical covariance or correlation
#' function using vertical line segments. Alternative graphical types
#' accepted by [graphics::plot] may also be used.
#'
#' @param x An object of class `"arfima.acf"` or `"arfima.ccf"`.
#'
#' @param type Character string indicating the type of plot. The default
#' (`"h"`) produces the usual vertical-line plot.
#'
#' @param xlab Label for the x-axis.
#'
#' @param ylab Label for the y-axis.
#'
#' @param main Main title. If omitted, an appropriate title is chosen
#' automatically.
#'
#' @param ylim Numeric vector of length two specifying the limits of the
#' y-axis. If omitted, suitable limits are computed automatically.
#'
#' @param ... Additional graphical arguments passed to [graphics::plot].
#'
#' @return
#' Invisibly returns `x`.
#'
#' @examples
#' acf <- arfima.acf(lag.max = 20, d = 0.3)
#' plot(acf)
#'
#' acf <- arfima.acf(lag.max = 20, d = 0.2, ar = 0.5, type = "correlation")
#' plot(acf)
#'
#' ccf <- arfima.ccf(lag.max = 20, d1 = 0.3, d2 = 0.2, cov.innov = 0.7)
#' plot(ccf)
#'
#' ccf <- arfima.ccf(lag.max = 20, d1 = 0.2, ar1 = 0.5, d2 = 0.1, ma2 = 0.3,
#'                   cov.innov = 0.8, type = "cross-correlation")
#' plot(ccf)
#'
#' @name plot.arfima
NULL

#' @rdname plot.arfima
#' @export
plot.arfima.acf <- function(x, type = "h", xlab = "Lag", ylab = NULL,
                            main = NULL, ylim = NULL, ...) {
  stopifnot(inherits(x, "arfima.acf"))

  if (is.null(ylab)) ylab <- x$type

  if (is.null(main)) {
    main <- switch(
      x$type,
      covariance = "Theoretical Autocovariance Function",
      correlation = "Theoretical Autocorrelation Function"
    )
  }

  if (is.null(ylim)) {
    ylim <- range(x$acf, finite = TRUE)

    if (diff(ylim) == 0) {
      ylim <- ylim + c(-1, 1)
    } else {
      pad <- 0.05 * diff(ylim)
      ylim <- ylim + c(-pad, pad)
    }

    ylim[1] <- min(ylim[1], 0)
    ylim[2] <- max(ylim[2], 0)
  }

  plot(x$lag, x$acf, type = "n", xlab = xlab,
       ylab = ylab, main = main, ylim = ylim, ...)
  abline(h = 0, col = "gray70")

  if (type == "h") {
    segments(x$lag, 0, x$lag, x$acf)
    points(x$lag, x$acf, pch = 19, cex = 0.5)
  } else {
    lines(x$lag, x$acf, type = type)
  }

  invisible(x)
}

#' @rdname plot.arfima
#' @export
plot.arfima.ccf <- function(x, type = "h", xlab = "Lag",
                            ylab = NULL, main = NULL, ylim = NULL, ...) {

  stopifnot(inherits(x, "arfima.ccf"))

  if (is.null(ylab)) ylab <- x$type

  if (is.null(main)) {
    main <- switch(
      x$type,
      "cross-covariance" = "Theoretical Cross-Covariance Function",
      "cross-correlation" = "Theoretical Cross-Correlation Function"
    )
  }

  if (is.null(ylim)) {
    ylim <- range(x$ccf, finite = TRUE)

    if (diff(ylim) == 0) {
      ylim <- ylim + c(-1, 1)
    } else {
      pad <- 0.05 * diff(ylim)
      ylim <- ylim + c(-pad, pad)
    }

    ylim[1] <- min(ylim[1], 0)
    ylim[2] <- max(ylim[2], 0)
  }

  plot(x$lag, x$ccf, type = "n",
       xlab = xlab, ylab = ylab, main = main, ylim = ylim, ... )
  abline(h = 0, col = "gray70")
  abline(v = 0, lty = 2, col = "gray70")

  if (type == "h") {
    segments(x$lag, 0, x$lag, x$ccf)
    points(x$lag, x$ccf, pch = 19, cex = 0.5)
  } else {
    lines(x$lag, x$ccf, type = type)
  }

  invisible(x)
}
