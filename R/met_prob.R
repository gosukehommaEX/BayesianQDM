#' Probabilities of meeting a criterion in a sample
#'
#' The probability that the Go (or NoGo) criterion is met under each
#' scenario of a sample of \code{oc_sample()} with simulated or enumerated
#' studies, and its Monte Carlo standard error. With the control variate of
#' two continuous endpoints, the probability for the control variate
#' (\code{cv_prob_continuous2()}) plus the mean difference between the
#' criteria of the simulated studies and those of the control variate.
#'
#' @param sample A sample of \code{oc_sample()} with the elements
#'   \code{p_go} and \code{p_nogo}.
#' @param gamma Threshold of the criterion.
#' @param which \code{"go"} or \code{"nogo"}.
#' @param rule \code{"joint"}, \code{"and"} or \code{"or"}.
#'
#' @return A list with elements \code{prob} (one value per scenario) and
#'   \code{se} (the same length, or \code{NULL} when the studies are
#'   enumerated).
#' @noRd
met_prob <- function(sample, gamma, which, rule) {
  p <- if (which == "go") sample$p_go else sample$p_nogo
  ind <- meets_criterion(p, gamma, rule)
  cv <- sample[["cv"]]
  if (is.null(cv)) {
    prob <- outcome_prob(ind, sample)
    return(list(prob = prob, se = mc_se(prob, sample$nsim)))
  }
  p0 <- if (which == "go") cv$p_go else cv$p_nogo
  d <- ind - meets_criterion(p0, gamma, rule)
  col <- if (which == "go") 1L else 2L
  e <- vapply(seq_along(cv$grids), function(j) {
    cv_prob_continuous2(cv, j, gamma, gamma, rule)[1L, col]
  }, numeric(1))
  list(prob = pmin(pmax(e + outcome_prob(d, sample), 0), 1),
       se = diff_se(d, sample$weights, sample$nsim))
}
