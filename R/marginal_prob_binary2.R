#' Exact posterior probabilities of events on one endpoint of two binary
#' endpoints
#'
#' The probability of an event on one endpoint is the probability of one of
#' the three bands of that endpoint (above the TV, between the MAV and the
#' TV, at most the MAV), computed exactly from the Beta marginal
#' distributions by \code{marginal_bands_binary2()}.
#'
#' @param events List of results of \code{marginal_event()}.
#' @param criterion A posterior criterion for two endpoints with larger
#'   effects favorable (after \code{reflect_criterion()}).
#' @param alpha_t,alpha_c Matrices of Dirichlet parameters (cells 00, 01, 10,
#'   11; \code{alpha_c} is not used with a fixed control).
#' @param pair_t,pair_c Integer vectors of row indices (from 1) of the pairs
#'   (\code{pair_c} is not used with a fixed control).
#' @param fixed Fixed control response rates of the two endpoints, or
#'   \code{NULL}.
#'
#' @return A numeric matrix with one row per pair and one column per event.
#' @noRd
marginal_prob_binary2 <- function(events, criterion, alpha_t, alpha_c,
                                  pair_t, pair_c, fixed = NULL) {
  endpoint <- vapply(events, function(v) v[["endpoint"]], integer(1))
  out <- matrix(0, length(pair_t), length(events))
  for (e in unique(endpoint)) {
    b <- marginal_bands_binary2(e, criterion, alpha_t, alpha_c, pair_t,
                                pair_c, fixed)
    for (k in which(endpoint == e)) {
      out[, k] <- b$prob[b$row, events[[k]][["category"]]]
    }
  }
  out
}
