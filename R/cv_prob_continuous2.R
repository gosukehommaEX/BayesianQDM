#' Probabilities of the criteria of the control variate
#'
#' Calls \code{cpp_cv_prob_continuous2()} for one scenario: the
#' probabilities that the interpolated probabilities of the grid (see
#' \code{cv_grid_continuous2()}) meet the Go criterion, the NoGo criterion
#' and both, with the thresholds lowered by 1e-10 as in
#' \code{meets_threshold()}.
#'
#' @param cv The element \code{cv} of a sample of
#'   \code{oc_sample_continuous2()}.
#' @param j Scenario number.
#' @param gamma_go,gamma_nogo Thresholds: a vector with one pair per element
#'   (\code{rule = "joint"}) or a matrix with one row per pair and one column
#'   per endpoint (a vector of length 2 for one pair; marginal rules).
#' @param rule \code{"joint"}, \code{"and"} or \code{"or"}.
#'
#' @return A matrix with one row per pair and the columns \code{go},
#'   \code{nogo} and \code{both}.
#' @noRd
cv_prob_continuous2 <- function(cv, j, gamma_go, gamma_nogo, rule) {
  k <- if (rule == "joint") 1L else 2L
  gg <- matrix(as.numeric(gamma_go), ncol = k)
  gn <- matrix(as.numeric(gamma_nogo), ncol = k)
  op <- switch(rule, joint = 0L, and = 1L, or = 2L)
  g <- cv$grids[[j]]
  out <- cpp_cv_prob_continuous2(as.numeric(g$grid), g$nodes, g$zmax,
                                 seq_len(k) - 1L, k + seq_len(k) - 1L, op,
                                 gg - 1e-10, gn - 1e-10)
  colnames(out) <- c("go", "nogo", "both")
  out
}
