#' Monte Carlo standard errors of decision probabilities
#'
#' The standard error of a probability \eqn{p} estimated from \code{nsim}
#' simulated studies, \eqn{\sqrt{p (1 - p) / nsim}}. The studies of a
#' scenario are independent (the same random numbers are used for all
#' scenarios, so the errors of different scenarios are correlated, but each
#' standard error is that of its scenario).
#'
#' @param p A numeric vector or matrix of probabilities (\code{NA} for
#'   scenarios that are not evaluable).
#' @param nsim Number of simulated studies, or \code{NULL} when the
#'   probabilities are not simulated.
#'
#' @return An object of the same shape as \code{p} with the standard errors,
#'   or \code{NULL} if \code{nsim} is \code{NULL}.
#' @noRd
mc_se <- function(p, nsim) {
  if (is.null(nsim)) {
    return(NULL)
  }
  sqrt(p * (1 - p) / nsim)
}
