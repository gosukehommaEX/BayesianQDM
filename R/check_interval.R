#' Check the kind of interval of a decision criterion
#'
#' @param interval \code{NULL}, \code{"one-sided"} or \code{"two-sided"}.
#' @param n_endpoints Number of endpoints (1 or 2).
#' @param rule The rule of the criterion, as returned by
#'   \code{check_rule()} (\code{"joint"} for one endpoint).
#'
#' @return \code{interval}. An error is raised for any other value, and for
#'   two endpoints with the joint rule, whose criteria are based on
#'   probabilities of regions of the plane and have no intervals.
#' @noRd
check_interval <- function(interval, n_endpoints, rule) {
  if (is.null(interval)) {
    return(NULL)
  }
  if (!is.character(interval) || length(interval) != 1L || is.na(interval) ||
      !(interval %in% c("one-sided", "two-sided"))) {
    stop("'interval' must be NULL, \"one-sided\" or \"two-sided\".",
         call. = FALSE)
  }
  if (n_endpoints == 2L && rule == "joint") {
    stop(paste("'interval' cannot be used with rule = \"joint\": the joint",
               "rule is based on probabilities of regions of the two",
               "treatment effects, which have no intervals; use rule =",
               "\"and\" or \"or\"."), call. = FALSE)
  }
  interval
}
