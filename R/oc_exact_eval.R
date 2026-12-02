#' Probabilities of meeting the criteria without simulation
#'
#' Evaluates the exact operating characteristics prepared by
#' \code{oc_exact_continuous()} for pairs of thresholds.
#'
#' @param exact The element \code{exact} of the list returned by
#'   \code{oc_exact_continuous()}.
#' @param gamma_go,gamma_nogo Numeric vectors of the same length: the pairs
#'   of thresholds of the Go and NoGo criteria.
#'
#' @return A list of three matrices with one row per scenario and one column
#'   per pair of thresholds: \code{go} and \code{nogo}, the probabilities of
#'   meeting the Go and the NoGo criterion, and \code{both}, the probability
#'   of meeting both.
#' @noRd
oc_exact_eval <- function(exact, gamma_go, gamma_nogo) {
  k <- length(gamma_go)
  m <- cpp_oc_exact_continuous(
    exact$arm_t, exact$arm_c, exact$control, exact$method, exact$q_go,
    exact$q_nogo, as.numeric(gamma_go), as.numeric(gamma_nogo), exact$mu_t,
    exact$sd_t, exact$mu_c, exact$sd_c, exact$x_t, exact$w_t, exact$x_c,
    exact$w_c, exact$z_y, exact$w_y
  )
  list(go = m[, seq_len(k), drop = FALSE],
       nogo = m[, k + seq_len(k), drop = FALSE],
       both = m[, 2L * k + seq_len(k), drop = FALSE])
}
