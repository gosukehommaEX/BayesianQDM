#' Event on one endpoint described by a set of regions
#'
#' The posterior regions of two endpoints are numbered as in
#' \code{qdm_regions()}: region \eqn{3 (i - 1) + j} has category \eqn{i} of
#' endpoint 1 and category \eqn{j} of endpoint 2 (1: above the TV, 2:
#' between the MAV and the TV, 3: at most the MAV). A set of regions that is
#' a whole category of one endpoint (\code{1:3}, \code{4:6}, \code{7:9},
#' \code{c(1, 4, 7)}, \code{c(2, 5, 8)}, \code{c(3, 6, 9)}) is an event on
#' that endpoint alone.
#'
#' @param regions Integer vector of region numbers (posterior regions).
#'
#' @return \code{c(endpoint = e, category = i)} if the set is a category of
#'   one endpoint, otherwise \code{NULL}.
#' @noRd
marginal_event <- function(regions) {
  r <- sort(unique(as.integer(regions)))
  for (i in 1:3) {
    if (identical(r, as.integer(3L * (i - 1L) + 1:3))) {
      return(c(endpoint = 1L, category = i))
    }
    if (identical(r, as.integer(i + c(0L, 3L, 6L)))) {
      return(c(endpoint = 2L, category = i))
    }
  }
  NULL
}
