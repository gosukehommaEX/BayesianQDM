#' Constants for the exact operating characteristics of a time-to-event
#' design
#'
#' Collects the quantities used by \code{cpp_oc_exact_tte()}: the sample
#' sizes, the form of the control group, the effect, the shape and rate that
#' the prior and the external (or hypothetical) data add to the posterior
#' Gamma distributions of the hazards, the thresholds of the criterion, the
#' hazards of the scenarios and the conduct of the study. The probabilities
#' are computed by \code{oc_exact_eval()} for given thresholds
#' \eqn{\gamma}.
#'
#' @param design An object of class \code{"qdm_design_tte"} with a posterior
#'   criterion, except for the milestone survival with a concurrent control
#'   group (an error).
#' @param scenarios Data frame of scenarios (checked).
#' @param tol_s Tolerance of the adaptive quadrature over the calendar time
#'   of the analysis (analysis at an event): the sum of the error estimates
#'   over the subintervals.
#'
#' @return A list with elements \code{exact} (the constants, with
#'   \code{type = "tte"}), \code{per_scenario} (\code{TRUE}) and
#'   \code{method}.
#' @noRd
oc_exact_tte <- function(design, scenarios, tol_s = 1e-10) {
  if (is.null(design$conduct)) {
    stop(paste("The operating characteristics need the conduct of the",
               "study: give 'conduct' in design_tte()."), call. = FALSE)
  }
  crit <- design$criterion
  control <- design$control
  concurrent <- control == "concurrent"
  hr <- identical(design$effect, "hazard_ratio")
  if (concurrent && !hr) {
    stop(paste("The operating characteristics of the milestone survival",
               "with a concurrent control group are computed by",
               "simulation only."), call. = FALSE)
  }
  post_t <- posterior_tte(design$prior_t, 0, 0, external = design$external_t)
  post_c <- switch(
    control,
    concurrent = posterior_tte(design$prior_c, 0, 0,
                               external = design$external_c),
    fixed = list(shape = 0, rate = 0),
    posterior_tte(design$prior_c, 0, 0, external = design$external_c,
                  hypothetical = design$hypothetical_c)
  )
  # Fixed control: hazard (hazard ratio) or milestone survival probability
  fixed <- if (control != "fixed") 0 else if (hr) {
    log(2) / design$fixed_c
  } else {
    design$fixed_c
  }
  n_scen <- nrow(scenarios)
  ca <- conduct_args(design$conduct)
  exact <- list(
    type = "tte", n_t = design$n_t,
    n_c = if (concurrent) design$n_c else 0L,
    control = switch(control, concurrent = 0L, fixed = 2L, 1L),
    effect = if (hr) 1L else 0L, less = crit$direction == "less",
    t0 = if (hr) 1 else design$milestone, fixed = fixed,
    a_t0 = post_t$shape, b_t0 = post_t$rate, a_c0 = post_c$shape,
    b_c0 = post_c$rate, q_go = crit$theta_tv, q_nogo = crit$theta_mav,
    lam_t = log(2) / scenarios$median_t,
    lam_c = if (concurrent) log(2) / scenarios$median_c else rep(1, n_scen),
    acc_time = ca$acc_time, acc_cum = ca$acc_cum,
    drop_start = ca$drop_start, drop_hazard = ca$drop_hazard,
    cut_time = ca$cut_time, cut_events = ca$cut_events,
    tol_s = tol_s
  )
  list(exact = exact, per_scenario = TRUE,
       method = sprintf(paste("numerical integration over the numbers of",
                              "events and the total observed times;",
                              "probabilities by %s"),
                        tte_method_label(design)))
}
