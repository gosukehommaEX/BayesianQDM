#' Posterior predictive probabilities of a time-to-event design computed by
#' numerical integration
#'
#' Computes \eqn{P(\tilde\theta > \theta_{NULL} \mid D)} without simulation
#' (\code{method = "NI"} of \code{\link{design_tte}}): the probability of
#' the future criterion given the hazards, computed by the engine of the
#' exact operating characteristics, integrated over the posterior
#' distributions of the hazards.
#' \itemize{
#'   \item Without a concurrent control group in the proof-of-concept study,
#'     the probability of the future criterion given the treatment hazard is
#'     tabulated by \code{pred_tte_grid()} and integrated against the
#'     posterior distribution of the log treatment hazard
#'     (\code{cpp_pred_ni_grid()}).
#'   \item With a concurrent control group, the future study (analyzed at a
#'     calendar time) has two groups that are independent given the
#'     hazards, whose hazards are independent a posteriori, so that the log
#'     hazard estimates of the two groups are independent under the
#'     posterior predictive distribution. Their distribution functions are
#'     integrals of the tables of \code{pred_tte_table()} over the posterior
#'     distributions, and the predictive probability is a one-dimensional
#'     Stieltjes integral (\code{cpp_pred_ni_two()}). With the same number
#'     of subjects and the same prior in the two groups, one table serves
#'     both.
#' }
#' The tables cover the posterior distributions of all the elements of
#' \code{post_t} and \code{post_c} at once.
#'
#' @param design An object of class \code{"qdm_design_tte"} with a
#'   predictive criterion.
#' @param post_t List with numeric vectors \code{shape} and \code{rate} of the
#'   posterior distributions of the treatment hazard.
#' @param post_c The same for the control hazard (vectors of the same length
#'   as those of \code{post_t}, or of length 1), or \code{NULL} for a fixed
#'   control.
#'
#' @return A numeric vector of the predictive probabilities
#'   \eqn{P(\tilde\theta > \theta_{NULL} \mid D)}.
#' @noRd
pred_tte_ni <- function(design, post_t, post_c) {
  crit <- design$criterion
  shape_t <- as.numeric(post_t$shape)
  rate_t <- as.numeric(post_t$rate)
  co <- design$conduct_future
  if (design$control != "concurrent") {
    g <- pred_tte_grid(design, pred_tte_range(shape_t, rate_t, crit$m_t, co))
    return(cpp_pred_ni_grid(g$w, g$h, shape_t, rate_t))
  }
  n <- length(shape_t)
  shape_c <- rep_len(as.numeric(post_c$shape), n)
  rate_c <- rep_len(as.numeric(post_c$rate), n)
  hr <- identical(design$effect, "hazard_ratio")
  same <- crit$m_t == crit$m_c &&
    design$prior_t$shape == design$prior_c$shape &&
    design$prior_t$rate == design$prior_c$rate
  if (same) {
    tt <- pred_tte_table(crit$m_t, design$prior_t, co,
                         pred_tte_range(c(shape_t, shape_c),
                                        c(rate_t, rate_c), crit$m_t, co))
    tc <- tt
  } else {
    tt <- pred_tte_table(crit$m_t, design$prior_t, co,
                         pred_tte_range(shape_t, rate_t, crit$m_t, co))
    tc <- pred_tte_table(crit$m_c, design$prior_c, co,
                         pred_tte_range(shape_c, rate_c, crit$m_c, co))
  }
  cpp_pred_ni_two(tt$w, tt$f, tt$u, tt$atom, tc$w, tc$f, tc$u, tc$atom,
                  tt$prior, tc$prior, shape_t, rate_t, shape_c, rate_c,
                  if (hr) 1L else 0L, crit$theta_null,
                  if (hr) 1 else design$milestone)
}
