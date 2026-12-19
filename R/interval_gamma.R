#' Probability thresholds of the levels of intervals
#'
#' @param level Levels of the intervals of a criterion (strictly between 0
#'   and 1).
#' @param interval \code{NULL}, \code{"one-sided"} or \code{"two-sided"}.
#'
#' @return The equivalent probability thresholds: \code{level} itself for
#'   \code{NULL} and \code{"one-sided"}, and \eqn{(1 + L) / 2} for a two-sided
#'   level \eqn{L}, whose equal-tailed interval has the limits of the
#'   one-sided intervals of that level.
#' @noRd
interval_gamma <- function(level, interval) {
  if (identical(interval, "two-sided")) (1 + level) / 2 else level
}
