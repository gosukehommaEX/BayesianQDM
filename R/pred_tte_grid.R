#' Probability of the future criterion of a time-to-event design given the
#' treatment hazard
#'
#' For a design whose proof-of-concept study has no concurrent control
#' group, the predictive probability is the integral over the posterior
#' distribution of the treatment hazard of the probability
#' \eqn{h(\lambda_t)} that the plug-in estimate of the effect in the future
#' study exceeds \eqn{\theta_{NULL}}. This function tabulates \eqn{h} on an
#' adaptive grid of \eqn{w = \log\lambda_t} (\code{pred_tte_refine()}):
#' \itemize{
#'   \item with a fixed control, the future study has no control group, and
#'     \eqn{h} is computed without simulation by \code{cpp_pred_tte_h()}
#'     (tolerance 1e-8 of the interpolation);
#'   \item with an external or hypothetical control, the future study has a
#'     control group analyzed at a calendar time, and \eqn{h} is the
#'     Stieltjes integral of the criterion against the predictive
#'     distribution of the log hazard estimate of the control group (the
#'     control hazard has a fixed posterior distribution), computed from the
#'     tables of the two groups (\code{pred_tte_table()},
#'     \code{cpp_pred_ni_hbar()}) at the points of the grid of the treatment
#'     group.
#' }
#'
#' @param design An object of class \code{"qdm_design_tte"} with a
#'   predictive criterion and a fixed, external or hypothetical control.
#' @param w_range Range of the grid (\code{pred_tte_range()} for the
#'   posterior distributions of the treatment hazard).
#'
#' @return A list with elements \code{w} (the grid) and \code{h}.
#' @noRd
pred_tte_grid <- function(design, w_range) {
  crit <- design$criterion
  hr <- identical(design$effect, "hazard_ratio")
  t0 <- if (hr) 1 else design$milestone
  if (design$control == "fixed") {
    ca <- conduct_args(design$conduct_future)
    # Fixed control: hazard for the hazard ratio, milestone survival
    # probability otherwise
    fixed <- if (hr) log(2) / design$fixed_c else design$fixed_c
    fun <- function(w) {
      cpp_pred_tte_h(crit$m_t, if (hr) 1L else 0L, t0, fixed,
                     design$prior_t$shape, design$prior_t$rate,
                     crit$theta_null, exp(w), ca$acc_time, ca$acc_cum,
                     ca$drop_start, ca$drop_hazard, ca$cut_time,
                     ca$cut_events, 1e-10)
    }
    g <- pred_tte_refine(fun, w_range[1L], w_range[2L], tol = 1e-8,
                         max_change = 0.05)
    return(list(w = g$w, h = g$y[, 1L]))
  }
  post_c <- posterior_tte(design$prior_c, 0, 0, external = design$external_c,
                          hypothetical = design$hypothetical_c)
  tt <- pred_tte_table(crit$m_t, design$prior_t, design$conduct_future,
                       w_range)
  tc <- pred_tte_table(crit$m_c, design$prior_c, design$conduct_future,
                       pred_tte_range(post_c$shape, post_c$rate, crit$m_c,
                                      design$conduct_future))
  h <- cpp_pred_ni_hbar(tt$w, tt$f, tt$u, tt$atom, tc$w, tc$f, tc$u,
                        tc$atom, tt$prior, tc$prior, post_c$shape,
                        post_c$rate, if (hr) 1L else 0L, crit$theta_null, t0)
  list(w = tt$w, h = h)
}
