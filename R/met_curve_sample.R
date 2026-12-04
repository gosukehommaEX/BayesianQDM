#' Probabilities of meeting a criterion over a grid of thresholds
#'
#' The probabilities that the Go (or NoGo) criterion is met under scenario
#' \code{j} of a sample of \code{oc_sample()}, for each threshold of
#' \code{grid} (see \code{met_curve()}), and their Monte Carlo standard
#' errors. With the control variate of two continuous endpoints, the
#' probabilities for the control variate plus the mean differences between
#' the criteria of the simulated studies and those of the control variate.
#'
#' @param sample A sample of \code{oc_sample()} with the elements
#'   \code{p_go} and \code{p_nogo}.
#' @param j Scenario number.
#' @param grid Thresholds.
#' @param which \code{"go"} or \code{"nogo"}.
#' @param rule \code{"joint"}, \code{"and"} or \code{"or"}.
#'
#' @return A list with elements \code{prob} and \code{se} (one value per
#'   threshold; \code{se} is \code{NULL} when the studies are enumerated).
#' @noRd
met_curve_sample <- function(sample, j, grid, which, rule) {
  p <- sample_column(if (which == "go") sample$p_go else sample$p_nogo, j,
                     sample$per_scenario)
  w <- sample_weights(sample, j)
  cv <- sample[["cv"]]
  if (is.null(cv)) {
    prob <- met_curve(p, w, grid, rule)
    return(list(prob = prob, se = mc_se(prob, sample$nsim)))
  }
  p0 <- sample_column(if (which == "go") cv$p_go else cv$p_nogo, j, TRUE)
  k <- if (rule == "joint") 1L else 2L
  d <- vapply(grid, function(g) {
    meets_criterion(p, rep(g, k), rule) - meets_criterion(p0, rep(g, k), rule)
  }, numeric(sample$nsim))
  d <- matrix(d, ncol = length(grid))
  gm <- matrix(rep(grid, k), ncol = k)
  col <- if (which == "go") 1L else 2L
  e <- cv_prob_continuous2(cv, j, gm, gm, rule)[, col]
  list(prob = pmin(pmax(e + colSums(w * d), 0), 1),
       se = diff_se(d, w, sample$nsim))
}
