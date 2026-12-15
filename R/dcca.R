#' @title
#' \packageTitle{DCCA}
#'
#' @name dcca-package
#'
#' @aliases DCCA DCCA-Package
#'
#' @description
#' \packageDescription{DCCA}
#'
#' @author
#' \packageAuthor{DCCA}
#'
#' @references
#' Prass, T.S. and Pumi, G. (2021). On the behavior of the DFA and DCCA in
#'  trend-stationary processes. Journal of Multivariate Analysis, vol 182,
#'  pg 104703. \doi{10.1016/j.jmva.2020.104703}
#'
#' Prass, T.S. and Pumi, G. (2026). On the behavior of the DFA and DCCA in
#'  trend-stationary processes. \url{https://arxiv.org/abs/1910.10589}
#'
#' Prass, T.S. and Pumi, G. (2026). DFA and DCCA beyond short memory:
#'  asymptotics and bootstrap inference for bivariate trend-stationary
#'  processes. Forthcoming (arXiv identifier to be added once available);
#'  describes the point estimation, asymptotic results for \eqn{\nu \ge 0}
#'  and \eqn{d_k \in (-1, 1/2)}, and parametric bootstrap procedures implemented
#'  in [estimate], [bootstrap], [update.dcca_estimates_boot] and [dccaLim].
#'
#' @examples
#' \dontrun{
#' # High-level workflow: point estimates, bootstrap inference and the
#' # zero-in-CI restriction (see `estimate`, `bootstrap` and
#' # `update.dcca_estimates_boot` for details)
#' my_data <- matrix(rnorm(1000 * 3), ncol = 3)
#' colnames(my_data) <- c("Series1", "Series2", "Series3")
#'
#' est <- estimate(my_data, type = "joint")
#' print(est)
#'
#' boot <- bootstrap(est, boot_control = boot.control(n_boot = 1000))
#' summary(boot)
#'
#' upd <- update(boot, rerun_boot = TRUE)
#' print(upd)
#' }
#'
#' # Low-level building blocks: the DFA and DCCA fluctuation functions
#' # themselves, with and without overlapping windows
#' set.seed(123)
#' x <- arima.sim(model = list(ar = 0.4), n = 500)
#'
#' F2.dfa.overlap <- F2dfa(x, m = c(3, 10, 50), nu = 0, overlap = TRUE)
#' F2.dfa.no_overlap <- F2dfa(x, m = c(3, 10, 50), nu = 0, overlap = FALSE)
#' F2.dfa.overlap
#' F2.dfa.no_overlap
#'
#' @useDynLib DCCA, .registration=TRUE
#'
#' @keywords package correlation dependence
"_PACKAGE"
