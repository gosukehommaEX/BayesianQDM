#' Monte Carlo standard errors of operating characteristics
#'
#' Without a control variate, the binomial standard errors
#' \code{mc_se(probs, nsim)}. With the control variate of two continuous
#' endpoints, the standard errors of the means of the differences between
#' the decisions of the simulated studies and those of the control variate
#' (see \code{cv_differences()}), whose expected values are computed
#' without simulation.
#'
#' @param sample A sample of \code{oc_sample()}.
#' @param gamma_go,gamma_nogo Thresholds.
#' @param rule \code{"joint"}, \code{"and"} or \code{"or"}.
#' @param probs Matrix of the probabilities of the decisions (see
#'   \code{oc_from_sample()}).
#'
#' @return A matrix of the size of \code{probs}, or \code{NULL} when the
#'   operating characteristics are not simulated.
#' @noRd
oc_se <- function(sample, gamma_go, gamma_nogo, rule, probs) {
  if (is.null(sample[["cv"]])) {
    return(mc_se(probs, sample$nsim))
  }
  d <- cv_differences(sample, gamma_go, gamma_nogo, rule)
  se <- matrix(vapply(d, diff_se, numeric(ncol(sample$weights)),
                      w = sample$weights, nsim = sample$nsim), ncol = 4L)
  dimnames(se) <- dimnames(probs)
  se
}
