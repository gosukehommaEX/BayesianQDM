#' Whether the criteria of two binary endpoints use Monte Carlo draws
#'
#' Posterior probabilities of sets of regions that are events on one
#' endpoint (all sets of \code{rule = "and"} and \code{rule = "or"}, and
#' sets such as \code{1:3} with \code{rule = "joint"}) are computed exactly
#' from the Beta marginal distributions (see
#' \code{marginal_prob_binary2()}); other unions of regions are estimated
#' from \code{nMC} draws of the Dirichlet posterior distributions.
#' Predictive probabilities are computed exactly.
#'
#' @param criterion An object of class \code{"qdm_criterion"} for two
#'   endpoints.
#'
#' @return \code{TRUE} if a probability of the Go or NoGo criterion is a
#'   Monte Carlo estimate, otherwise \code{FALSE}.
#' @noRd
binary2_uses_mc <- function(criterion) {
  if (!identical(criterion$type, "posterior")) {
    return(FALSE)
  }
  sets <- region_sets(criterion)
  any(vapply(c(sets$go, sets$nogo), function(s) is.null(marginal_event(s)),
             logical(1)))
}
