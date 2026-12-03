#' Exact probabilities of the bands of one endpoint of two binary endpoints
#'
#' The response rate of endpoint 1 is the sum of the probabilities of the
#' cells 10 and 11, and that of endpoint 2 the sum of the cells 01 and 11,
#' so under a Dirichlet distribution with parameters \eqn{\alpha} (cells 00,
#' 01, 10, 11) they have Beta distributions, for example
#' \eqn{\mathrm{Beta}(\alpha_{10} + \alpha_{11}, \alpha_{00} + \alpha_{01})}
#' for endpoint 1. The probabilities that the difference of the treatment
#' and control rates exceeds the TV, lies between the MAV and the TV, or is
#' at most the MAV (the three bands of the endpoint) are computed with
#' \code{pbetadiff()} (with a fixed control, with \code{stats::pbeta()}).
#' The marginal parameters depend on the outcome only through the number of
#' responders on the endpoint, so the probabilities are computed once for
#' each pair of distinct treatment and control marginal distributions.
#'
#' @param e Endpoint (1 or 2).
#' @param criterion A posterior criterion for two endpoints with larger
#'   effects favorable (after \code{reflect_criterion()}).
#' @param alpha_t,alpha_c Matrices of Dirichlet parameters (cells 00, 01, 10,
#'   11; \code{alpha_c} is not used with a fixed control).
#' @param pair_t,pair_c Integer vectors of row indices (from 1) of the pairs
#'   (\code{pair_c} is not used with a fixed control).
#' @param fixed Fixed control response rates of the two endpoints, or
#'   \code{NULL}.
#'
#' @return A list with elements \code{prob}, a matrix with one row per pair
#'   of distinct treatment and control marginal distributions and the
#'   probabilities of the three bands (above the TV, between the MAV and the
#'   TV, at most the MAV) in its columns, and \code{row}, the row of
#'   \code{prob} of each pair.
#' @noRd
marginal_bands_binary2 <- function(e, criterion, alpha_t, alpha_c, pair_t,
                                   pair_c, fixed = NULL) {
  # Cells with a response on the endpoint
  cells <- list(c(3L, 4L), c(2L, 4L))[[e]]
  margin <- function(alpha) {
    a <- rowSums(alpha[, cells, drop = FALSE])
    cbind(a, rowSums(alpha) - a)
  }
  # Rows of the distinct marginal distributions and the index of each row
  distinct <- function(m) {
    key <- paste(m[, 1L], m[, 2L])
    u <- !duplicated(key)
    list(par = m[u, , drop = FALSE], index = match(key, key[u]))
  }
  tv <- rep_len(as.numeric(criterion$theta_tv), 2L)[e]
  mav <- rep_len(as.numeric(criterion$theta_mav), 2L)[e]
  dt <- distinct(margin(alpha_t))
  nt <- nrow(dt$par)
  if (is.null(fixed)) {
    dc <- distinct(margin(alpha_c))
    g <- expand.grid(i = seq_len(nt), j = seq_len(nrow(dc$par)))
    cdf <- function(q, lower) {
      pbetadiff(q, dt$par[g$i, 1L], dt$par[g$i, 2L], dc$par[g$j, 1L],
                dc$par[g$j, 2L], lower.tail = lower)
    }
    row <- dt$index[pair_t] + nt * (dc$index[pair_c] - 1L)
  } else {
    cdf <- function(q, lower) {
      stats::pbeta(q + fixed[e], dt$par[, 1L], dt$par[, 2L],
                   lower.tail = lower)
    }
    row <- dt$index[pair_t]
  }
  above_tv <- cdf(tv, FALSE)
  below_tv <- cdf(tv, TRUE)
  below_mav <- cdf(mav, TRUE)
  list(prob = cbind(above_tv, pmax(below_tv - below_mav, 0), below_mav,
                    deparse.level = 0),
       row = row)
}
