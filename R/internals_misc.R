# ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
# Internal.
# Prints an error message.
# ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
.stop.message <- function(msg) {
  stop(paste0(
    "\n----------------------------------------------\n",
    msg,
    "\n----------------------------------------------\n"
  ), call. = FALSE)
}

# ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
# Internal.
# Prints a warning message.
# ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
.warning.message <- function(msg) {
  warning(paste0(
    "\n----------------------------------------------\n",
    msg,
    "\n----------------------------------------------\n"
  ), call. = FALSE, immediate. = TRUE)
}

# ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~--
# Internal.
# Calculates the theoretical constant C_nu(d1, d2) relating the intercept of
# the log-log DFA/DCCA regression to the sum of innovation (cross-)covariances.
# ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~--
.Cfunc <- function(x, y, nu = 0L) {
  nu <- as.integer(nu)
  if (length(nu) != 1L || is.na(nu) || nu < 0L) {
    .stop.message("`nu` must be a non-negative integer")
  }
  x <- as.double(x)
  y <- as.double(y)
  n <- max(length(x), length(y))
  if (n == 0L) return(numeric(0L))
  if (length(x) != n) x <- rep_len(x, n)
  if (length(y) != n) y <- rep_len(y, n)
  .Fortran("cfuncnu", nu = nu, n = as.integer(n), d1 = x, d2 = y, out = numeric(n))$out
}

# ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
# Internal.
# Check generic positive integer
# ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
.check.positive <- function(n, name){
  if (!is.numeric(n) || length(n) != 1 ||
      !is.finite(n) || n <= 0 || ceiling(n) != floor(n)) {
    .stop.message(paste0("`",name,"` must be a positive integer"))
  }
  n
}

# ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
# Internal.
# Check generic logical
# ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
.check.logical <- function(x, name){
  if (!is.logical(x) || length(x) != 1) {
    .stop.message(paste0("`",name,"` must be TRUE or FALSE"))
  }
  x
}

# ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
# Internal.
# Validates and converts a numeric matrix to double precision.
# ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
.check.numeric.matrix <- function(x, name) {
  x <- as.matrix(x)

  if (!is.numeric(x)) {
    .stop.message(paste0("`", name, "` must be numeric"))
  }

  if (any(is.na(x))) {
    .stop.message(paste0("`", name, "` contains NA"))
  }

  storage.mode(x) <- "double"
  x
}

# ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
# Internal.
# Validates and converts a matrix input.
# ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
.check.convert.matrix <- function(G, nr = 0, nc = 0, name = NULL,
                                  nullAllowed = FALSE, id = 1, square = FALSE) {
  out <- list()

  # if id = 0 or G is NULL create a dummy matrix (only if NULL is allowed)
  if (id == 0 || is.null(G)) {
    if (!nullAllowed) .stop.message(paste0("`", name, "` is missing"))
    out$G <- matrix(0, ncol = 1, nrow = 1)
    storage.mode(out$G) <- "double"
    out$nrow <- 1L
    out$ncol <- 1L
    return(out)
  }

  # make sure G is a matrix
  out$G <- .check.numeric.matrix(x = G, name = name)

  if (square) {
    nr <- min(dim(out$G))
    return(out$G[1:nr, 1:nr, drop = FALSE])
  }

  # check if the size is compatible
  out$nrow <- min(nrow(out$G), as.integer(nr))
  out$ncol <- min(ncol(out$G), as.integer(nc))
  if (out$nrow < nr) .stop.message(paste0("`", name, "` does not have enough rows"))
  if (out$ncol < nc) .stop.message(paste0("`", name, "` does not have enough columns"))

  # save only the necessary rows and columns
  out$G <- out$G[1:nr, 1:nc, drop = FALSE]
  out
}

# ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
# Internal.
# Validates and converts the covariance matrix and cumulant matrix.
# ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
.check.convert.GandCumulant <- function(G, Cumulant, nr, nc, nrc, name1, name2, id) {
  # NULL is allowed only when id = 0
  out <- .check.convert.matrix(
    G = G, nr = nr, nc = nc,
    name = name1, nullAllowed = (id == 0), id = id
  )

  # if id = 0 or the cumulant is effectively zero, create a dummy variable
  if (id == 0) Cumulant <- NULL
  if (!is.null(Cumulant)) {
    Cumulant <- as.matrix(Cumulant)
    if (sum(abs(Cumulant)) <= .Machine$double.eps * nrow(Cumulant)^2) {
      Cumulant <- NULL
    } else {
      temp <- .check.convert.matrix(
        G = Cumulant, nr = nrc, nc = nrc, name = name2,
        nullAllowed = FALSE, id = 1
      )
      out[c("Cumulant", "nrc")] <- temp[c("G", "nrow")]
      out$idc <- 1L
      return(out)
    }
  }
  # nrc must be zero so Fortran can handle the case properly
  if (is.null(Cumulant)) {
    out$Cumulant <- matrix(0, ncol = 1, nrow = 1)
    storage.mode(out$Cumulant) <- "double"
    out$nrc <- 1L
    out$idc <- 0L
  }
  return(out)
}

# ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
# Internal.
# Validates and converts ARFIMA model parameters.
# ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
.check.convert.params <- function(ar, ma, d = 0, sigma = 1, check.ma.unit = FALSE) {
  # Check and convert AR parameters
  if (!is.null(ar)) {
    p <- length(ar)
    ar_coef <- c(1, -ar)
    r_ar <- polyroot(ar_coef)
    if (any(abs(r_ar) <= 1)) {
      .stop.message("All roots of the AR polynomial must lie outside the unit circle")
    }
  } else {
    p <- 0L
    ar_coef <- 1
    r_ar <- NULL
  }

  # Check and convert MA parameters
  if (is.null(ma)) {
    q <- 0L
    ma_coef <- 1
    r_ma <- NULL
  } else {
    q <- length(ma)
    ma_coef <- c(1, ma)
    r_ma <- polyroot(ma_coef)
    if (check.ma.unit && any(abs(abs(r_ma) - 1) < 1e-10)) {
      .stop.message("All roots of the MA polynomial must lie off the unit circle (|z| != 1)")
    }
  }

  if (!is.numeric(d) || length(d) != 1L || !is.finite(d) || d <= -1 || d >= 0.5) {
    .stop.message("`d` must satisfy -1 < d < 1/2")
  }

  # Warn on common roots (they cancel in theta(z)/phi(z))
  if (!is.null(r_ar) && !is.null(r_ma)) {
    temp <- sapply(r_ar, function(x) any(abs(x - r_ma) < 1e-10))
    if (any(temp)) {
      .warning.message("AR and MA polynomials share common roots; common factors cancel in theta(z)/phi(z)")
    }
  }

  # Return all converted parameters
  return(list(
    p = p,
    q = q,
    ar_coef = as.double(ar_coef),
    ma_coef = as.double(ma_coef),
    d = as.double(d),
    sigma = as.double(sigma)
  ))
}

# ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
# Internal.
# Check and convert the data to make sure it is passed as double
# ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
.check.convert.data <- function(x1 = NULL, x2 = NULL, univariate = TRUE) {
  out <- list()

  name1 <- ifelse(univariate, "x", "x1")

  # Validate 'x1' and 'x2' inputs (time series data)
  n1 <- length(x1)
  if (n1 == 0) {
    .stop.message(paste0("`", name1, "` is missing"))
  } else {
    if (any(is.na(x1))) .stop.message(paste0("`", name1, "` contains NA"))
    if (!all(is.finite(x1))) .stop.message(paste0("`", name1, "` contains non-finite values"))
    # ensure double precision
    out$x1 <- as.double(x1)
    out$n1 <- n1
  }

  if (univariate) {
    out$x2 <- 0.0
    out$n2 <- 1L
    return(out)
  }

  n2 <- length(x2)
  if (n2 == 0) {
    .stop.message(paste0("`x2` is missing"))
  } else {
    if (any(is.na(x2))) .stop.message(paste0("`x2` contains NA"))
    if (!all(is.finite(x2))) .stop.message(paste0("`x2` contains non-finite values"))
    # ensure double precision
    out$x2 <- as.double(x2)
    out$n2 <- n2
  }

  # Handle length mismatch between x1 and x2
  if (n1 != n2) {
    n <- as.integer(min(n1, n2))
    .warning.message(paste0(
      "`x1` and `x2` have different lengths.",
      "\nlength(x1) = ", n1, " and length(x2) = ", n2,
      ". Coercing to sample size ", n
    ))
    out$x1 <- out$x1[1:n]
    out$x2 <- out$x2[1:n]
    out$n1 <- n
    out$n2 <- n
  }

  return(out)
}

# ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
# Internal.
# Check m to make sure it is passed as integer
# ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
.check.convert.m <- function(m, nu = 0, n = NULL) {
  # convert to integer
  m <- as.integer(m)
  if (any(is.na(m))) .stop.message("NA's not allowed for parameter `m`")

  # compare to nu (polynomial degree)
  if (min(m) < nu) .stop.message(paste0("`m` must be greater than or equal to nu = ", nu))

  # compare to the sample size
  if (!is.null(n)) {
    if (max(m) >= n) .stop.message(paste0("`m` must be smaller than n = ", n))
  }

  m
}

# ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
# Internal.
# Check overlap to make sure it is passed as integer
# ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
.check.convert.overlap <- function(overlap) {
  as.integer(.check.logical(overlap, "overlap"))
}

# ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
# Internal.
# Check whether zero is contained in the bootstrap CI.
# ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
.check.zero_in_ci <- function(boot_results, alpha = 0.05,
                              type = c("marginal", "bivariate")) {
  type <- match.arg(type)
  series_names <- attr(boot_results, "series_names")

  # probabilities for CI
  probs <- c(alpha / 2, 1 - alpha / 2)

  # CI for d of each series (columns of the matrix of bootstrap values)
  d_ci <- apply(boot_results$d, 2, quantile, probs = probs, na.rm = TRUE)
  zero_d <- setNames(d_ci[1, ] <= 0 & d_ci[2, ] >= 0, series_names)
  if (type == "marginal") return(zero_d)

  # bivariate bootstrap: also check S12eps
  S12_ci <- quantile(boot_results$S12eps, probs = probs, na.rm = TRUE)
  list(d = zero_d, S12eps = unname(S12_ci[1] <= 0 && S12_ci[2] >= 0))
}

# ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
# Internal.
# Check whether zero is contained in the bootstrap CI of S12eps of each pair
# of an S12_bootstrap object. Returns a logical vector named by pair.
# ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
.check.zero_S12 <- function(boot_pairs, alpha = 0.05) {
  probs <- c(alpha / 2, 1 - alpha / 2)
  pairs <- attr(boot_pairs, "pairs")
  zero <- vapply(pairs, function(p) {
    ci <- quantile(boot_pairs[[p]]$S12eps[, 1], probs = probs, na.rm = TRUE)
    unname(ci[1] <= 0 && ci[2] >= 0)
  }, logical(1))
  setNames(zero, pairs)
}

# ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
# Internal.
# Check whether zero is contained in the bootstrap CI of d (by series) and of
# S12eps (by pair) for the bootstrap of a joint analysis: either a
# dS12_bootstrap (two series) or a joint_bootstrap (more than two series).
# Returns list(d, S12eps) of named logical vectors.
# ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
.check.zero_joint <- function(boot, alpha = 0.05) {
  if (inherits(boot, "dS12_bootstrap")) {
    zero <- .check.zero_in_ci(boot, alpha, type = "bivariate")
    return(list(d = zero$d, S12eps = setNames(zero$S12eps, attr(boot, "pair"))))
  }
  list(
    d = .check.zero_in_ci(boot$marginal, alpha),
    S12eps = .check.zero_S12(boot$pairs, alpha)
  )
}

# ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
# Internal.
# Checks whether the estimated memory parameters are admissible for the
# parametric bootstrap. Series with non-finite estimates or with
# d >= 0.5 are excluded, since the bootstrap procedure assumes a causal
# ARFIMA(0,d,0) process.
# ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
.validate.boot_d <- function(series_names, d, Seps = NULL) {

  invalid <- !is.finite(d) | d <= -0.5 | d >= 0.5
  if (!is.null(Seps)) {
    invalid <- invalid | !is.finite(Seps) | Seps <= 0
  }

  if (any(invalid)) {
    excluded <- series_names[invalid]

    .warning.message(
      paste0(
        "The following series were excluded from the bootstrap because ",
        "their estimated d is outside (-0.5, 0.5) or Seps is not positive: ",
        paste(excluded, collapse = ", ")
      )
    )
  } else {
    excluded <- character(0)
  }

  valid <- series_names[!invalid]

  if (length(valid) == 0L) {
    .stop.message(
      "No series available for bootstrap:\n all estimated d values are invalid."
    )
  }

  list(
    valid = valid,
    excluded = excluded
  )
}

# ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
# Internal.
# Validate bootstrap control parameters.
# ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
.validate.boot_control <- function(user_configs) {
  if (!is.list(user_configs)) {
    .stop.message(paste0(
      "`boot_control` must be a list. ",
      "Consider using `boot.control()` to generate a default configuration."
    ))
  }

  do.call(boot.control, user_configs)
}
