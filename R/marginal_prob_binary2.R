#' Exact posterior probabilities of events on one endpoint of two binary
#' endpoints
#'
#' The response rate of endpoint 1 is the sum of the probabilities of the
#' cells 10 and 11, and that of endpoint 2 the sum of the cells 01 and 11,
#' so under a Dirichlet distribution with parameters \eqn{\alpha} (cells 00,
#' 01, 10, 11) they have Beta distributions, for example
#' \eqn{\mathrm{Beta}(\alpha_{10} + \alpha_{11}, \alpha_{00} + \alpha_{01})}
#' for endpoint 1. The probabilities that the difference of the treatment
#' and control rates exceeds the TV, lies between the MAV and the TV, or is
#' at most the MAV are computed with \code{pbetadiff()} (with a fixed
#' control, with \code{stats::pbeta()}). The marginal parameters depend on
#' the outcome only through the number of responders on the endpoint, so the
#' distribution functions are computed once for each distinct pair of
#' treatment and control marginal distributions.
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
  # Cells with a response on endpoint 1 and on endpoint 2
  cells <- list(c(3L, 4L), c(2L, 4L))
  margin <- function(alpha, e) {
    a <- rowSums(alpha[, cells[[e]], drop = FALSE])
    cbind(a, rowSums(alpha) - a)
  }
  # Rows of the distinct marginal distributions and the index of each row
  distinct <- function(m) {
    key <- paste(m[, 1L], m[, 2L])
    u <- !duplicated(key)
    list(par = m[u, , drop = FALSE], index = match(key, key[u]))
  }
  tv <- rep_len(as.numeric(criterion$theta_tv), 2L)
  mav <- rep_len(as.numeric(criterion$theta_mav), 2L)
  endpoint <- vapply(events, function(v) v[["endpoint"]], integer(1))
  out <- matrix(0, length(pair_t), length(events))
  for (e in unique(endpoint)) {
    dt <- distinct(margin(alpha_t, e))
    nt <- nrow(dt$par)
    if (is.null(fixed)) {
      dc <- distinct(margin(alpha_c, e))
      nc <- nrow(dc$par)
      g <- expand.grid(i = seq_len(nt), j = seq_len(nc))
      cdf <- function(q, lower) {
        matrix(pbetadiff(q, dt$par[g$i, 1L], dt$par[g$i, 2L],
                         dc$par[g$j, 1L], dc$par[g$j, 2L],
                         lower.tail = lower), nt, nc)
      }
      idx <- cbind(dt$index[pair_t], dc$index[pair_c])
    } else {
      cdf <- function(q, lower) {
        matrix(stats::pbeta(q + fixed[e], dt$par[, 1L], dt$par[, 2L],
                            lower.tail = lower), nt, 1L)
      }
      idx <- cbind(dt$index[pair_t], 1L)
    }
    above_tv <- cdf(tv[e], FALSE)
    below_tv <- cdf(tv[e], TRUE)
    below_mav <- cdf(mav[e], TRUE)
    for (k in which(endpoint == e)) {
      p <- switch(events[[k]][["category"]],
                  above_tv,
                  pmax(below_tv - below_mav, 0),
                  below_mav)
      out[, k] <- p[idx]
    }
  }
  out
}
