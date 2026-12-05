#' Probabilities of meeting the criteria without simulation
#'
#' Evaluates the exact operating characteristics prepared by
#' \code{oc_exact_continuous()} or \code{oc_exact_tte()} for pairs of
#' thresholds.
#'
#' @param exact The element \code{exact} of the list returned by
#'   \code{oc_exact_continuous()} or \code{oc_exact_tte()}.
#' @param gamma_go,gamma_nogo Numeric vectors of the same length: the pairs
#'   of thresholds of the Go and NoGo criteria.
#' @param need For a time-to-event design, the probabilities needed for each
#'   scenario: an integer per scenario, the sum of 1 (meeting the Go
#'   criterion), 2 (meeting the NoGo criterion) and 4 (meeting both), or
#'   \code{NULL} (the default) for all. With a concurrent control group,
#'   the probabilities that are not needed are not computed and are 0.
#'   Not used for a continuous design. For a predictive criterion of a
#'   time-to-event design, the bounds of the criteria are found for the
#'   thresholds (\code{pred_tte_bounds()}) and their probabilities computed
#'   by \code{cpp_oc_exact_tte_bounds()}.
#'
#' @return A list of three matrices with one row per scenario and one column
#'   per pair of thresholds: \code{go} and \code{nogo}, the probabilities of
#'   meeting the Go and the NoGo criterion, and \code{both}, the probability
#'   of meeting both.
#' @noRd
oc_exact_eval <- function(exact, gamma_go, gamma_nogo, need = NULL) {
  k <- length(gamma_go)
  if (identical(exact$type, "tte")) {
    n_scen <- length(exact$lam_t)
    need <- if (is.null(need)) rep(7L, n_scen) else as.integer(need)
    m <- if (is.null(exact$pred)) {
      cpp_oc_exact_tte(
        exact$n_t, exact$n_c, exact$control, exact$effect, exact$less,
        exact$t0, exact$fixed, exact$a_t0, exact$b_t0, exact$a_c0,
        exact$b_c0, exact$q_go, exact$q_nogo, as.numeric(gamma_go),
        as.numeric(gamma_nogo), exact$lam_t, exact$lam_c, exact$acc_time,
        exact$acc_cum, exact$drop_start, exact$drop_hazard, exact$cut_time,
        exact$cut_events, need, exact$tol_s
      )
    } else {
      b <- pred_tte_bounds(exact, gamma_go, gamma_nogo)
      cpp_oc_exact_tte_bounds(
        exact$n_t, exact$control, exact$b_t0, b$v_go, b$v_nogo, b$upper_go,
        b$upper_nogo, exact$lam_t, exact$acc_time, exact$acc_cum,
        exact$drop_start, exact$drop_hazard, exact$cut_time,
        exact$cut_events, need, exact$tol_s
      )
    }
    return(list(go = m[, seq_len(k), drop = FALSE],
                nogo = m[, k + seq_len(k), drop = FALSE],
                both = m[, 2L * k + seq_len(k), drop = FALSE]))
  }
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
