#' Whether the criteria of two binary endpoints use Monte Carlo draws
#'
#' With \code{method = "raking"}, posterior probabilities of sets of
#' regions that are events on one endpoint (all sets of
#' \code{rule = "and"} and \code{rule = "or"}, and sets such as
#' \code{1:3} with \code{rule = "joint"}) are computed exactly from the
#' Beta marginal distributions (see \code{marginal_prob_binary2()}); other
#' unions of regions, and all sets with \code{method = "MC"} (or
#' \code{NULL}), are estimated from \code{nMC} draws of the Dirichlet
#' posterior distributions. Predictive probabilities are computed exactly.
#'
#' @param criterion An object of class \code{"qdm_criterion"} for two
#'   endpoints.
#' @param method The method of the design: \code{"MC"},
#'   \code{"raking"} or \code{NULL}.
#'
#' @return \code{TRUE} if a probability of the Go or NoGo criterion is a
#'   Monte Carlo estimate, otherwise \code{FALSE}.
#' @noRd
binary2_uses_mc <- function(criterion, method) {
  if (!identical(criterion$type, "posterior")) {
    return(FALSE)
  }
  if (!identical(method, "raking")) {
    return(TRUE)
  }
  sets <- region_sets(criterion)
  any(vapply(c(sets$go, sets$nogo), function(s) is.null(marginal_event(s)),
             logical(1)))
}
