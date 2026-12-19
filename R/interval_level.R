#' Levels of the intervals of probability thresholds
#'
#' The inverse of \code{interval_gamma()}.
#'
#' @param gamma Probability thresholds of a criterion.
#' @param interval \code{NULL}, \code{"one-sided"} or \code{"two-sided"}.
#'
#' @return The levels of the intervals: \code{gamma} itself for \code{NULL}
#'   and \code{"one-sided"}, and \eqn{2\gamma - 1} for \code{"two-sided"},
#'   rounded to 12 decimal places so that the level given to
#'   \code{interval_gamma()} is recovered (for example 0.6 from 0.8). A
#'   threshold of at most 0.5 has no two-sided level, and its level is
#'   \code{NA}.
#' @noRd
interval_level <- function(gamma, interval) {
  if (!identical(interval, "two-sided")) {
    return(gamma)
  }
  level <- round(2 * gamma - 1, 12)
  level[level <= 0] <- NA_real_
  level
}
