# ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
# Internal.
# Wrapper around the Fortran routine that computes the expected values
# of DFA, DCCA and the corresponding theoretical correlation.
# ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
.ef <- function(m = 3, nu = 0, G1 = NULL, G2 = NULL, G12 = NULL, K = NULL,
                dfa1 = FALSE, dfa2 = FALSE, dcca = FALSE, rho = FALSE) {
  knull <- is.null(K)

  if (rho) {
    dfa1 <- TRUE
    dfa2 <- TRUE
    dcca <- TRUE
  }

  # If K is not provided, validate m and nu
  if (knull) {
    nu <- as.integer(nu)
    m <- .check.convert.m(m = m, nu = nu)
    mmax <- max(m) + 1
    lm <- length(m)
  } else {
    # Validate K (square matrix of specific size)
    K <- .check.convert.matrix(K, square = TRUE, name = "K")
    mmax <- nrow(K)
    m <- mmax - 1L
    lm <- 1L
  }

  # check if matrices are compatible
  if (dfa1 || knull) {
    id <- as.integer(dfa1)
    nullAllowed <- (id == 0)
    G1 <- .check.convert.matrix(
      G = G1, nr = mmax, nc = mmax, name = "G1", id = id, nullAllowed = nullAllowed
    )
  }

  if (dfa2 || knull) {
    id <- as.integer(dfa2)
    nullAllowed <- (id == 0)
    G2 <- .check.convert.matrix(
      G = G2, nr = mmax, nc = mmax, name = "G2", id = id, nullAllowed = nullAllowed
    )
  }

  if (dcca || knull) {
    id <- as.integer(dcca)
    nullAllowed <- (id == 0)
    G12 <- .check.convert.matrix(
      G = G12, nr = mmax, nc = mmax, name = "G12", id = id, nullAllowed = nullAllowed
    )
  }

  # Call the appropriate Fortran subroutine based on whether K is provided
  if (!knull) {
    # Call Fortran subroutine when K is provided
    out <- list(m = m)
    if (dfa1) out$F2dfa1 <- .Fortran("em", m = m, K = K, G = G1$G, E = 0.0)$E
    if (dfa2) out$F2dfa2 <- .Fortran("em", m = m, K = K, G = G2$G, E = 0.0)$E
    if (dcca) out$Fdcca <- .Fortran("em", m = m, K = K, G = G12$G, E = 0.0)$E
    if (rho) out$rhodcca <- out$Fdcca / sqrt(out$F2dfa1 * out$F2dfa2)
    return(out)
  }

  c1 <- as.integer(dfa1)
  c2 <- as.integer(dfa2)
  c12 <- as.integer(dcca)
  nE <- pmax(1, lm * c(c1, c2, c12, c1 * c2 * c12))

  out <- .Fortran(
    "Expectms",
    lm = lm, m = m, nu = nu,
    idE = c(c1, c2, c12),
    nG = c(G1$nrow, G2$nrow, G12$nrow),
    G1 = G1$G, G2 = G2$G, G12 = G12$G,
    nE = as.integer(nE),
    F2dfa1 = numeric(nE[1]),
    F2dfa2 = numeric(nE[2]),
    Fdcca = numeric(nE[3]),
    rhodcca = numeric(nE[4])
  )

  name <- c("F2dfa1", "F2dfa2", "Fdcca", "rhodcca")[c(dfa1, dfa2, dcca, rho)]
  return(out[c("m", name)])
}

#' @title Expected Values of DFA and DCCA Statistics
#'
#' @name expectedDCCA
#' @order 1
#'
#' @description
#' Computes the expected values and autocovariances of the detrended fluctuation
#' analysis (DFA), detrended cross-covariance analysis (DCCA), and the
#' theoretical counterpart of the detrended cross-correlation coefficient from
#' covariance matrices.
#'
#' @details
#' The functions in this family evaluate the theoretical expectations of DFA
#' and DCCA statistics from the covariance structure of the underlying
#' stochastic processes.
#'
#' The expectations are computed exactly from the covariance matrices of the
#' observed processes using analytical expressions implemented in the
#' underlying Fortran routines. When \eqn{\nu = 0} and the supplied covariance
#' matrix is Toeplitz (stationary), expectations use an \eqn{O(m)} closed-form
#' evaluation; otherwise they use an \eqn{O(m^2)} direct trace. Likewise,
#' [F2dfaCov] and [FdccaCov] contract covariances and fourth-order cumulants
#' directly with \eqn{K_{m+1}} without constructing the Kronecker product
#' \eqn{K_{m+1} \otimes K_{m+1}}.
#'
#' ## Available functions
#' \itemize{
#' \item [F2dfaE] - expected value of the detrended variance
#'   \eqn{\mathbb{E}(F^2_{DFA,k}(m))}.
#'
#' \item [FdccaE] - expected value of the detrended cross-covariance
#'   \eqn{\mathbb{E}(F_{DCCA,k_1,k_2}(m))}.
#'
#' \item [rhoE] - theoretical counterpart \eqn{\rho_{\mathcal{E},k_1,k_2}(m)} of
#'   the detrended cross-correlation coefficient. Returns all expected quantities
#'   simultaneously when `only.rho = FALSE` (default).
#'
#' \item [F2dfaCov] - Autocovariance function of the detrended variance
#'
#' \item [FdccaCov] - Autocovariance function of the detrended cross-covariance
#' }
#'
#' ## Change from CRAN 0.1.1
#'
#' [rhoE]'s returned list is now named `m`/`F2dfa1`/`F2dfa2`/`Fdcca`/`rhodcca`
#' (it was `EF2dfa1`/`EF2dfa2`/`EFdcca`/`rhoE`, without `m`, in 0.1.1); code
#' accessing the old names silently gets `NULL` instead of an error. [F2dfaCov] and
#' [FdccaCov] (called `covF2dfa`/`covFdcca` in 0.1.1) no longer set
#' `"m=<m>"`/`"h=<h>"` row/column names on the returned matrix; the window
#' sizes and lags used are now in `attr(x, "m")`/`attr(x, "h")` instead. See
#' `news(package = "DCCA")` for the full list of changes since 0.1.1.
#'
#' ## Mathematical Notation
#'
#' The expected values are given by
#' \deqn{
#' \mathbb{E}(F^2_{DFA,k}(m))
#'   = \dfrac{1}{m}\operatorname{trace}(K_{m+1}\Gamma_k),
#' \quad \text{and} \quad
#' \mathbb{E}(F_{DCCA,k_1,k_2}(m))
#'   = \dfrac{1}{m}\operatorname{trace}(K_{m+1}\Gamma_{k_1,k_2}),
#' }
#' where
#' \itemize{
#' \item \eqn{K_{m+1}=J_{m+1}'Q_{m+1}J_{m+1}};
#'
#' \item \eqn{\Gamma_k=
#'   \operatorname{Cov}(\boldsymbol{X}_{k,m+1},
#'   \boldsymbol{X}_{k,m+1})};
#'
#' \item \eqn{\Gamma_{k_1,k_2}=
#'   \operatorname{Cov}(\boldsymbol{X}_{k_1,m+1},
#'   \boldsymbol{X}_{k_2,m+1})};
#'
#' \item \eqn{J_{m+1}} is an \eqn{m+1} by \eqn{m+1} lower triangular matrix
#' whose non-zero entries are equal to one;
#'
#' \item \eqn{Q_{m+1}=I_{m+1}-P_{m+1}}, where \eqn{I_{m+1}} is the
#' \eqn{m+1} by \eqn{m+1} identity matrix and \eqn{P_{m+1}} is the
#' \eqn{m+1} by \eqn{m+1} projection matrix onto the space generated by
#' polynomials of degree \eqn{\nu+1};
#'
#' \item \eqn{\boldsymbol{X}_{k,m+1}=(X_{k,1},\cdots,X_{k,m+1})'} denotes
#' the random vector corresponding to the first \eqn{m+1} observations of
#' the \eqn{k}-th stationary process.
#' }
#'
#' The theoretical counterpart of the detrended cross-correlation coefficient
#' is given by
#' \deqn{
#' \rho_{\mathcal{E},k_1,k_2}(m)
#' =
#' \displaystyle\frac{\mathbb{E}(F_{DCCA,k_1,k_2}(m))}
#' {\sqrt{\mathbb{E}(F^2_{DFA,k_1}(m))}\sqrt{\mathbb{E}(F^2_{DFA,k_2}(m))}}
#' =
#' \displaystyle\frac{\operatorname{trace}(K_{m+1}\Gamma_{k_1,k_2})}
#' {\sqrt{\operatorname{trace}(K_{m+1}\Gamma_{k_1})}
#'  \sqrt{\operatorname{trace}(K_{m+1}\Gamma_{k_2})}}.
#' }
#' Under mild assumptions (see Theorem 3.2 in Prass and Pumi, 2021), we have
#' \deqn{
#' \rho_{DCCA}(m)  \overset{P}{\longrightarrow} \rho_{\mathcal{E}}(m),
#' \quad \text{as } n \to \infty.}
#'
#' ## Matrix K
#'
#' If the matrix `K` is supplied, it is used directly in the computations.
#' Otherwise, it is constructed internally from `m` and `nu`.
#'
#' ## Computational details
#'
#' All functions are wrappers around the same Fortran routine. Depending on
#' the requested output, only the required expected quantities are computed.
#'
#' Calling [rhoE] is more efficient than calling [F2dfaE] and [FdccaE]
#' separately since all expected quantities are evaluated only once.
#'
#'
#' ## Autocovariance function of the detrended variance
#' Calculates the autocovariance \eqn{\gamma_{\text{\tiny DFA}}(h)} of the
#' detrended variance  \eqn{F^2_{DFA}(m)}.  For all \eqn{0 < m < n}, \eqn{1 \leq
#' i \leq n-m} and \eqn{0 \leq h < n - m}, the autocovariance is calculated as
#' \deqn{
#' \gamma_{\text{\tiny DFA}}(h) =
#' \begin{cases}
#'  \dfrac{1}{m^2}(\text{trace}(K_{m+1}^\otimes\mathcal{K}) +
#'  2\text{trace}(K_{m+1}\Gamma K_{m+1}\Gamma)), & \text{if } h = 0,\\
#'  &\\
#'  \dfrac{1}{m^2}(\text{trace}(K_{m+1}^\otimes(h)\mathcal{K}(h)) +
#'  2\text{trace}(K_{m+1}\Gamma^{0,h}K_{m+1}(h)\Gamma^{h,0})), & \text{if } h > 0,
#'  \end{cases}
#' }
#' where
#' \itemize{
#' \item  \eqn{K_{m+1}^\otimes(h)} is defined by
#' \deqn{K_{m+1}^\otimes(h) = K_{m+1} \otimes K_{m+1}(h),}
#'  with \eqn{K_{m+1} = J_{m+1}'Q_{m+1}J_{m+1},} and
#' \deqn{
#' \begin{aligned}
#' K_{m+1}(h) & = \begin{bmatrix} 0_{h,h} & 0_{h,m+1}\\ 0_{m+1,h} & K_{m+1}\\
#' \end{bmatrix}I(\text{overlap}) +
#' \begin{bmatrix} 0_{(m+1)h,(m+1)h} & 0_{(m+1)h,m+1}\\ 0_{m+1,(m+1)h} & K_{m+1}\\
#' \end{bmatrix}I(\text{no overlap}).
#' \end{aligned}
#' }
#'
#' \item \eqn{\mathcal{K}(h)} is the
#' \eqn{(m+1)(m+1+h)} by \eqn{(m+1)(m+1+h)}
#' block matrix, for which the  \eqn{(r,s)}th element in the \eqn{(p,q)}th block
#' is given by
#' \deqn{
#' (\big(\mathcal{K}(h))^{p,q}\big)_{r,s}  = \text{Cumulant}(X_p,X_r,X_q,X_s),
#' }
#' for \eqn{1\leq p,q \leq m+1}, and \eqn{1\leq r,s\leq m+1+h}.
#'
#' \item \eqn{\Gamma = \text{Cov}(\boldsymbol{X}_{m+1}, \boldsymbol{X}_{m+1})}.
#'
#' \item \eqn{\Gamma^{h_1,h_2}} is defined as
#' \deqn{
#'  \Gamma^{h_1,h_2}  =  \text{Cov}(\boldsymbol{X}_{m+1+h_1}, \boldsymbol{X}_{m+1+h_2}),
#'   \quad h_1 \geq 0, h_2 \geq 0.}
#' }
#'
#' Furthermore,
#' \itemize{
#' \item \eqn{J_{m+1}} is an \eqn{m+1} by \eqn{m+1} lower triangular matrix with all
#' non-zero entries equal to one.
#'
#' \item \eqn{Q_{m+1} = I_{m+1}-P_{m+1}}, where \eqn{P_{m+1}} is the \eqn{m+1} by
#' \eqn{m+1} projection matrix into the subspace generated by degree \eqn{\nu+1}
#' polynomials and \eqn{I_{m+1}} is the \eqn{m+1} by \eqn{m+1} identity matrix.
#'
#' \item \eqn{0_{k,j}} denotes the \eqn{k} by \eqn{j} matrix of zeros.
#'
#' \item \eqn{I(A)} denotes the indicator function of event \eqn{A}.
#'
#' \item \eqn{\boldsymbol{X}_{m+1+h} = (X_{1}, \cdots, X_{m+1+h})'} denotes the random
#' vector corresponding to \eqn{m+1+h} variables in the underlying process,
#' assumed to be strictly stationary.
#' }
#'
#' ## Autocovariance function of the detrended cross-covariance
#' Calculates the autocovariance \eqn{\gamma_{\text{\tiny DCCA}}(h)} of the
#' detrended cross-covariance \eqn{F_{DCCA}(m)}. For all \eqn{0 < m < n}, \eqn{1
#' \leq i \leq n-m} and \eqn{0 \leq h < n - m}, the autocovariance is
#' calculated as
#' \deqn{
#' \gamma_{\text{\tiny DCCA}}(h) =
#' \begin{cases}
#'  \dfrac{1}{m^2}(\text{trace}(K_{m+1}^\otimes\mathcal{K}_{12}) +
#'  \text{trace}(K_{m+1}\Gamma_1 K_{m+1}\Gamma_2)) +
#'  \text{trace}(K_{m+1}\Gamma_{12} K_{m+1}\Gamma_{12})), & \text{if } h = 0,\\
#'  &\\
#'  \dfrac{1}{m^2}(\text{trace}(K_{m+1}^\otimes(h)\mathcal{K}_{12}(h)) +
#'  2\text{trace}(K_{m+1}\Gamma_1^{0,h}K_{m+1}(h)\Gamma_2^{h,0}))+
#'  \text{trace}(K_{m+1}\Gamma_{12}^{0,h} K_{m+1}\Gamma_{12}^{h,0}),  & \text{if } h > 0,
#'  \end{cases}
#' }
#' where
#' \itemize{
#' \item  \eqn{K_{m+1}^\otimes(h)} is defined by
#' \deqn{K_{m+1}^\otimes(h) = K_{m+1} \otimes K_{m+1}(h),}
#'  with \eqn{K_{m+1} = J_{m+1}'Q_{m+1}J_{m+1},} and
#' \deqn{
#' \begin{aligned}
#' K_{m+1}(h) & = \begin{bmatrix} 0_{h,h} & 0_{h,m+1}\\ 0_{m+1,h} & K_{m+1}\\
#' \end{bmatrix}I(\text{overlap}) +
#' \begin{bmatrix} 0_{(m+1)h,(m+1)h} & 0_{(m+1)h,m+1}\\ 0_{m+1,(m+1)h} & K_{m+1}\\
#' \end{bmatrix}I(\text{no overlap}).
#' \end{aligned}
#' }
#'
#' \item \eqn{\mathcal{K}_{12}(h)} is the
#' \eqn{(m+1)(m+1+h)} by \eqn{(m+1)(m+1+h)}
#' block matrix, for which the  \eqn{(r,s)}th element in the \eqn{(p,q)}th block
#' is given by
#' \deqn{
#' (\big(\mathcal{K}_{12}(h))^{p,q}\big)_{r,s}  = \text{Cumulant}(X_{1,p},X_{1,r},X_{2,q},X_{2,s}),
#' }
#' for \eqn{1\leq p,q \leq m+1}, and \eqn{1\leq r,s\leq m+1+h}.
#'
#' \item \eqn{\Gamma_k} is the covariance matrix \eqn{\text{Cov}(\boldsymbol{X}_{k,m+1}, \boldsymbol{X}_{k,m+1})},
#' for \eqn{k \in \{1,2\}}.
#'
#' \item \eqn{\Gamma_{12}^{h_1,h_2}} is the cross-covariance matrix
#' \eqn{
#'  \text{Cov}(\boldsymbol{X}_{1,m+1+h_1}, \boldsymbol{X}_{2,m+1+h_2})}, for \eqn{ h_1 \geq 0, h_2 \geq 0.}
#' }
#'
#' Furthermore,
#' \itemize{
#' \item \eqn{J_{m+1}} is an \eqn{m+1} by \eqn{m+1} lower triangular matrix with all
#' non-zero entries equal to one.
#'
#' \item \eqn{Q_{m+1} = I_{m+1}-P_{m+1}}, where \eqn{P_{m+1}} is the \eqn{m+1} by
#' \eqn{m+1} projection matrix into the subspace generated by degree \eqn{\nu+1}
#' polynomials and \eqn{I_{m+1}} is the \eqn{m+1} by \eqn{m+1} identity matrix.
#'
#' \item \eqn{0_{k,j}} denotes the \eqn{k} by \eqn{j} matrix of zeros.
#'
#' \item \eqn{I(A)} denotes the indicator function of event \eqn{A}.
#'
#' \item \eqn{\boldsymbol{X}_{k,m+1+h} = (X_{k,1}, \cdots, X_{k,m+1+h})'}, for \eqn{k \in \{1,2\}}, denotes the random
#' vector corresponding to \eqn{m+1+h} variables in the underlying process,
#' assumed to be strictly stationary.
#' }
NULL


#' @name expectedDCCA
#' @order 2
#'
#' @return
#' [F2dfaE] returns a vector of size `length(m)` containing the expected values
#' of the detrended variance corresponding to the values of \eqn{m} provided.
#'
#' @examples
#' #----------------------------------------------------
#' # Expected values for DFA
#' #----------------------------------------------------
#' # Example: Basic Usage
#' m <- 3 # Window size
#' K <- Km(m = m, nu = 0) # Calculate the K matrix
#' G <- diag(m + 1) # Identity matrix as the input covariance matrix
#' F2dfaE(G = G, K = K) # Compute the expected value of F2DFA
#' # Equivalent to:
#' F2dfaE(m = 3, nu = 0, G = G)
#'
#' @export
F2dfaE <- function(m = 3, nu = 0, G = NULL, K = NULL) {
  out <- .ef(m = m, nu = nu, G1 = G, K = K, dfa1 = TRUE)$F2dfa1
  class(out) <- "F2dfaE"
  out
}

#' @title Deprecated: use `F2dfaE` instead
#'
#' @description
#' `EF2dfa` has been renamed to [F2dfaE] for consistency with the naming
#' convention adopted throughout the package.
#'
#' @inheritParams expectedDCCA
#'
#' @return
#' See [F2dfaE].
#'
#' @seealso
#' [F2dfaE]
#'
#' @export
EF2dfa <- function(m = 3, nu = 0, G = NULL, K = NULL) {
  .Deprecated("F2dfaE")
  F2dfaE(m = m, nu = nu, G = G, K = K)
}


#' @name expectedDCCA
#' @order 3
#'
#' @param G the (theoretical) cross-covariance matrix for the original bivariate
#' time series. The dimension of \eqn{G} must be `(max(m)+1)` by `(max(m)+1)`.
#'
#' @return
#' [FdccaE] returns a vector of size `length(m)` containing the expected values
#' of the detrended cross-covariance corresponding to the values of \eqn{m}
#' provided.
#'
#' @examples
#' #----------------------------------------------------
#' # Expected values for DCCA
#' #----------------------------------------------------
#' # Define parameters
#' m <- 3
#' K <- Km(m = m, nu = 0) # Create a K matrix using m and nu
#' G <- diag(m + 1) # Create a diagonal matrix of size (m+1)
#'
#' # Call FdccaE with predefined G and K
#' FdccaE(G = G, K = K)
#'
#' # Equivalent call with the same parameters
#' FdccaE(m = 3, nu = 0, G = G)
#'
#' @export
FdccaE <- function(m = 3, nu = 0, G = NULL, K = NULL) {
  out <- .ef(m = m, nu = nu, G12 = G, K = K, dcca = TRUE)$Fdcca
  class(out) <- "FdccaE"
  out
}

#' @title Deprecated: use `FdccaE` instead
#'
#' @description
#' `EFdcca` has been renamed to [FdccaE] for consistency with the naming
#' convention adopted throughout the package.
#'
#' @inheritParams expectedDCCA
#'
#' @return
#' See [FdccaE].
#'
#' @seealso
#' [FdccaE]
#'
#' @export
EFdcca <- function(m = 3, nu = 0, G = NULL, K = NULL) {
  .Deprecated("FdccaE")
  FdccaE(m = m, nu = nu, G = G, K = K)
}

#' @name expectedDCCA
#' @order 4
#'
#' @param K optional: the matrix \eqn{K}  (see \sQuote{Details}). If this matrix
#' is provided and `m` is an integer, then `nu` is ignored.
#'
#' @param only.rho Logical. If `TRUE`, only the theoretical counterpart
#' \eqn{\rho_{\mathcal{E}}(m)} is returned.
#'
#' @return
#' [rhoE] returns either a numeric vector or a list depending on the value of
#' `only.rho`. If `only.rho = TRUE`, it returns a numeric vector of length
#' `length(m)` containing the theoretical counterpart of the detrended
#' cross-correlation coefficient. Otherwise, it returns a list containing:
#' \item{m}{The window sizes.}
#' \item{F2dfa1}{A numeric vector of length `length(m)` containing the
#' expected values of the detrended variances for the first process.}
#' \item{F2dfa2}{A numeric vector of length `length(m)` containing the
#' expected values of the detrended variances for the second process.}
#' \item{Fdcca}{A numeric vector of length `length(m)` containing the
#' expected values of the detrended cross-covariances.}
#' \item{rhodcca}{A numeric vector of length `length(m)` containing the
#' theoretical counterpart (expected value) of the detrended
#' cross-correlation coefficient.}
#'
#' @seealso
#' [Km] which creates the matrix \eqn{K_{m+1}},
#' [Jn] which creates the matrix \eqn{J_{m+1}},
#' [Qm] which creates \eqn{Q_{m+1}},
#' [Pm] which creates \eqn{P_{m+1}}.
#'
#' @examples
#' #----------------------------------------------------
#' # Theoretical counterpart for rhoDFA
#' #----------------------------------------------------
#' # Define parameters
#' m <- 3
#' K <- Km(m = m, nu = 0) # Create the matrix K based on m and nu
#' G1 <- G2 <- diag(m + 1) # Define square matrices G1 and G2 of size (m+1)
#' G12 <- matrix(0, ncol = m + 1, nrow = m + 1) # Define a zero matrix G12 of size (m+1)
#'
#' # Call rhoE with G1, G2, G12, and K
#' rhoE(G1 = G1, G2 = G2, G12 = G12, K = K)
#'
#' # Equivalent call using m and nu
#' rhoE(m = 3, nu = 0, G1 = G1, G2 = G2, G12 = G12)
#'
#' @export
rhoE <- function(m = 3, nu = 0, G1 = NULL, G2 = NULL, G12 = NULL, K = NULL,
                 only.rho = FALSE) {
  out <- .ef(
      m = m, nu = nu, G1 = G1, G2 = G2, G12 = G12, K = K,
      dfa1 = TRUE, dfa2 = TRUE, dcca = TRUE, rho = TRUE
    )
  if (only.rho) {
    out <- out$rhodcca
    class(out) <- "rhoE"
    return(out)
  }
  class(out) <- c("F2dfaE", "FdccaE", "rhoE")
  out

}

# ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
# Internal.
# Wrapper around the Fortran routine that computes the covariance
# matrices of the DFA and DCCA statistics.
# ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
.covms <- function(m = 3, nu = 0, h = 0, overlap = TRUE,
                   G1 = NULL, G2 = NULL, G12 = NULL,
                   Cumulant1 = NULL, Cumulant2 = NULL, Cumulant12 = NULL,
                   id = c(1, 1, 1)) {
  # Validate inputs
  ## Validate nu (polynomial degree) and m (window sizes)
  nu <- as.integer(nu)
  m <- .check.convert.m(m = m, nu = nu)

  ## Validate h (lags)
  h <- as.integer(h)
  if (any(is.na(h))) .stop.message("NA's not allowed for parameter `h`")

  ## Validate overlap (whether windows overlap)
  overlap <- .check.convert.overlap(overlap)

  # Determine dimensions for required matrices
  lm <- length(m)
  lh <- length(h)

  ## Calculate the required number of rows and columns in G1, G2 and G12
  nrowGleft <- as.integer(max(m) + 1)
  ncolGleft <- as.integer((max(m) + 1) * (max(h) + 1) - max(m) * max(h) * overlap)
  nCumulant <- nrowGleft * ncolGleft

  ## Validate input matrices G1, G2, and G12
  ## Ensure matrices have sufficient dimensions
  if (id[3] == 1) id[1:2] <- 1
  G1 <- .check.convert.GandCumulant(
    G = G1, Cumulant = Cumulant1,
    nr = nrowGleft, nc = ncolGleft, nrc = nCumulant,
    name1 = "G1", name2 = "Cumulant1", id = id[1]
  )
  G2 <- .check.convert.GandCumulant(
    G = G2, Cumulant = Cumulant2,
    nr = nrowGleft, nc = ncolGleft, nrc = nCumulant,
    name1 = "G2", name2 = "Cumulant2", id = id[2]
  )
  G12 <- .check.convert.GandCumulant(
    G = G12, Cumulant = Cumulant12,
    nr = ncolGleft, nc = ncolGleft, nrc = nCumulant,
    name1 = "G12", name2 = "Cumulant12", id = id[3]
  )

  nrCov <- pmax(1, lm * id)
  ncCov <- pmax(1, lh * id)

  # Call the Fortran subroutine
  out <- .Fortran(
    "covfms",
    lm = lm, m = m,
    nu = nu, lh = lh, h = as.integer(abs(h)),
    overlap = overlap,
    nrG = c(G1$nrow, G2$nrow, G12$nrow),
    ncG = c(G1$ncol, G2$ncol, G12$ncol),
    G1 = G1$G, G2 = G2$G, G12 = G12$G,
    nC = c(G1$nrc, G2$nrc, G12$nrc),
    idC = c(G1$idc, G2$idc, G12$idc),
    Cumulant1 = G1$Cumulant,
    Cumulant2 = G2$Cumulant,
    Cumulant12 = G12$Cumulant,
    nrCov = as.integer(nrCov),
    ncCov = as.integer(ncCov),
    id = as.integer(id),
    covdfa1 = matrix(0.0, nrow = nrCov[1], ncol = ncCov[1]),
    covdfa2 = matrix(0.0, nrow = nrCov[2], ncol = ncCov[2]),
    covdcca = matrix(0.0, nrow = nrCov[3], ncol = ncCov[3])
  )

  name <- c("covdfa1", "covdfa2", "covdcca")[id > 0]
  out <- out[name]
  out <- lapply(out, function(mat) {
    attr(mat, "m") <- m
    attr(mat, "h") <- h
    mat
  })

  # Return the covariance matrices
  return(out)
}

#' @name expectedDCCA
#' @order 5
#'
#' @param G the (theoretical) autocovariance matrix for the original time series.
#' The dimension of \eqn{G} must be `(max(m)+max(h)+1)` by `(max(m)+max(h)+1)`,
#' if `overlap = TRUE` and `(max(m)+max(h))(max(h)+1)` by `(max(m)+max(h))(max(h)+1)`
#' otherwise.
#'
#' @param Cumulants The matrix containing the joint Cumulants to be used in the
#' calculations (see \sQuote{Details}). The dimension of `Cumulantes` must be
#' `(max(m)+1)*nrow(G)` by `(max(m)+1)*nrow(G)`. If not provided, it is assumed
#' that the Cumulants are all zero.
#'
#' @return
#' [F2dfaCov] returns a matrix with the autocovariance of lag \eqn{h}, for each
#' value of \eqn{m} provided.
#'
#' @examples
#' \dontrun{
#' #----------------------------------------------------
#' # DFA's autocovariance
#' #----------------------------------------------------
#' # Define parameters
#' ms <- seq(3, 100, 1) # Window sizes
#' hs <- seq(0, 50, 1) # lags
#' overlap <- TRUE # Whether overlap is considered
#' nu <- 0 # Polynomial degree
#'
#' # Calculate the maximum size of the covariance matrix
#' m_max <- (max(ms) + 1) * (max(hs) + 1) - max(ms) * max(hs) * as.integer(overlap)
#'
#' # MA(20): parameter vector (ma)
#' ma <- c(c(1, (20:1) / 10), rep(0, m_max - 20))
#'
#' # Initialize covariance matrices
#' Gamma1 <- diag(m_max + 1) # Identity matrix
#' Gamma2 <- matrix(0, ncol = m_max + 1, nrow = m_max + 1) # Zero matrix
#' Gamma12 <- matrix(0, ncol = m_max + 1, nrow = m_max + 1) # Zero matrix
#'
#' # Populate covariance matrices
#' for (t in 1:(m_max + 1)) {
#'   for (h in 0:(m_max + 1 - t)) {
#'     Gamma2[t, t + h] <- sum(ma[1:(length(ma) - h)] * ma[(1 + h):length(ma)])
#'     Gamma2[t + h, t] <- Gamma2[t, t + h] # Symmetry
#'     Gamma12[t, t + h] <- ma[h + 1]
#'   }
#' }
#'
#' # Compute covariance matrices for DFA
#' covdfa1 <- F2dfaCov(
#'   m = ms, nu = nu, h = hs,
#'   overlap = overlap, G = Gamma1, Cumulants = NULL
#' )
#' covdfa2 <- F2dfaCov(
#'   m = ms, nu = nu, h = hs,
#'   overlap = overlap, G = Gamma2, Cumulants = NULL
#' )
#'
#' # Visualization
#' cr <- rainbow(100) # Define a color palette
#' plot(ms, covdfa1[, 1],
#'   type = "l", ylim = c(0, 20),
#'   xlab = "m", ylab = expression(gamma[DFA](h)), col = cr[1]
#' )
#' for (i in 2:ncol(covdfa1)) {
#'   points(ms, covdfa1[, i], col = cr[i])
#' }
#'
#' # 3D Visualization using lattice
#' lattice::wireframe(covdfa1,
#'   drape = TRUE,
#'   col.regions = rev(rainbow(150))[50:150],
#'   zlab = expression(gamma[DFA]), xlab = "m", ylab = "h"
#' )
#' }
#'
#' @export
F2dfaCov <- function(m = 3, nu = 0, h = 0, overlap = TRUE, G = NULL, Cumulants = NULL) {
  .covms(
    m = m, nu = nu, h = h, overlap = overlap, G1 = G, G2 = NULL, G12 = NULL,
    Cumulant1 = Cumulants, Cumulant2 = NULL, Cumulant12 = NULL, id = c(1L, 0, 0)
  )$covdfa1
}

#' @title Deprecated: use `F2dfaCov` instead
#'
#' @description
#' `covF2dfa` has been renamed to [F2dfaCov] for consistency with the
#' naming convention adopted throughout the package.
#'
#' @inheritParams expectedDCCA
#'
#' @return
#' See [F2dfaCov].
#'
#' @seealso
#' [F2dfaCov]
#'
#' @export
covF2dfa <- function(m = 3, nu = 0, h = 0, overlap = TRUE, G = NULL, Cumulants = NULL) {
  .Deprecated("F2dfaCov")
  F2dfaCov(m = m, nu = nu, h = h, overlap = overlap, G = G, Cumulants = Cumulants)
}

#' @name expectedDCCA
#' @order 6
#'
#' @param m an integer or integer valued vector indicating the size (or sizes)
#' of the window for the polynomial fit. `min(m)` must be greater or equal
#' than `nu` or else it will return an error.
#'
#' @param nu a non-negative integer denoting the degree of the polynomial fit.
#'
#' @param overlap logical: if `TRUE` (the default), overlapping boxes are used
#' for calculations. Otherwise, non-overlapping boxes are applied.
#'
#' @param h an integer or integer valued vector indicating the lags for which
#' the autocovariance function is to be calculated.
#'
#' @param G1,G2 the (theoretical) autocovariance matrices for the original time series.
#' The dimensions of `G1` and `G2` must be `(max(m)+max(h)+1)` by `(max(m)+max(h)+1)`,
#' if `overlap = TRUE` and `(max(m)+max(h))(max(h)+1)` by `(max(m)+max(h))(max(h)+1)`
#' otherwise.
#'
#' @param G12 the (theoretical) cross-covariance matrix for the original time series. The
#' dimension of `G12` must be `(max(m)+1)*(max(h)+1) - max(m)*max(h)` by
#' `(max(m)+1)*(max(h)+1) - max(m)*max(h)`, if `overlap = TRUE` and
#' `(max(m)+1)*(max(h)+1)` by `(max(m)+1)*(max(h)+1)`, otherwise
#'
#' @param Cumulants The matrix containing the joint Cumulants to be used in the
#' calculations (see \sQuote{Details}). The dimension of `Cumulantes` must be
#' `(max(m)+1)*nrow(G12)` by `(max(m)+1)*nrow(G12)`. If not provided, it is assumed
#' that the Cumulants are all zero.
#'
#' @return
#' [FdccaCov] returns a matrix with the autocovariance of lag \eqn{h}, for each
#' value of \eqn{m} provided.
#'
#' @examples
#' \dontrun{
#' #----------------------------------------------------
#' # DCCA's autocovariance
#' #----------------------------------------------------
#' # Define the parameters for the example
#' ms <- seq(3, 100, 1) # Window sizes
#' hs <- seq(0, 50, 1) # Lag values
#' overlap <- TRUE # Overlap flag
#' nu <- 0 # Polynomial degree
#'
#' # Calculate the maximum matrix dimensions based on parameters
#' m_max <- (max(ms) + 1) * (max(hs) + 1) - max(ms) * max(hs) * as.integer(overlap)
#'
#' # Define the autocovariance and cross-covariance matrices
#' ma <- c(c(1, (20:1) / 10), rep(0, m_max - 20))
#' Gamma1 <- diag(m_max + 1) # Identity matrix
#' Gamma2 <- matrix(0, ncol = m_max + 1, nrow = m_max + 1)
#' Gamma12 <- matrix(0, ncol = m_max + 1, nrow = m_max + 1)
#'
#' # Populate Gamma2 and Gamma12 matrices
#' for (t in 1:(m_max + 1)) {
#'   for (h in 0:(m_max + 1 - t)) {
#'     Gamma2[t, t + h] <- sum(ma[1:(length(ma) - h)] * ma[(1 + h):length(ma)])
#'     Gamma2[t + h, t] <- Gamma2[t, t + h]
#'     Gamma12[t, t + h] <- ma[h + 1]
#'   }
#' }
#'
#' # Calculate the autocovariance using FdccaCov
#' covdcca <- FdccaCov(
#'   m = ms, nu = 0, h = hs,
#'   G1 = Gamma1, G2 = Gamma2, G12 = Gamma12
#' )
#'
#' # Visualization of the results
#' cr <- rainbow(100) # Color palette for plotting
#' plot(ms, covdcca[, 1],
#'   type = "l", ylim = c(0, max(covdcca)),
#'   xlab = "m", ylab = expression(gamma[DCCA](h)), col = cr[1]
#' )
#' for (i in 2:ncol(covdcca)) {
#'   lines(ms, covdcca[, i], col = cr[i])
#' }
#'
#' # Wireframe plot using lattice for a 3D perspective
#' lattice::wireframe(covdcca,
#'   drape = TRUE,
#'   col.regions = rev(rainbow(150))[50:150],
#'   zlab = expression(gamma[DCCA]), xlab = "m", ylab = "h"
#' )
#' }
#'
#' @export
FdccaCov <- function(m = 3, nu = 0, h = 0, overlap = TRUE,
                     G1 = NULL, G2 = NULL, G12 = NULL, Cumulants = NULL) {
  .covms(
    m = m, nu = nu, h = h, overlap = overlap, G1 = G1, G2 = G2, G12 = G12,
    Cumulant1 = NULL, Cumulant2 = NULL, Cumulant12 = Cumulants, id = c(0, 0, 1)
  )$covdcca
}

#' @title Deprecated: use `FdccaCov` instead
#'
#' @description
#' `covFdcca` has been renamed to [FdccaCov] for consistency with the
#' naming convention adopted throughout the package.
#'
#' @inheritParams expectedDCCA
#'
#' @return
#' See [FdccaCov].
#'
#' @seealso
#' [FdccaCov]
#'
#' @export
covFdcca <- function(m = 3, nu = 0, h = 0, overlap = TRUE,
                     G1 = NULL, G2 = NULL, G12 = NULL, Cumulants = NULL) {
  .Deprecated("FdccaCov")
  FdccaCov(m = m, nu = nu, h = h, overlap = overlap,
           G1 = G1, G2 = G2, G12 = G12, Cumulants = Cumulants)
}
