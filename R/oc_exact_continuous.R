#' Exact operating characteristics of a continuous design
#'
#' Prepares the computation of the probabilities of meeting the Go and NoGo
#' criteria of a design with one continuous endpoint under each scenario
#' without simulation (\code{approach = "exact"} of
#' \code{\link{design_continuous}}); the probabilities are computed by
#' \code{oc_exact_eval()} once the thresholds are known, so that
#' \code{qdm_calibrate()} can evaluate many thresholds.
#'
#' The sample mean of a group with \eqn{n} subjects is
#' \eqn{\bar y \sim N(\mu, \sigma^2 / n)} and its sum of squares is
#' \eqn{W = \sigma^2 X} with \eqn{X \sim \chi^2_{n - 1}}, independently. For
#' given values of the other variables, the treatment means that meet each
#' criterion form a set of intervals, whose normal probability is computed in
#' closed form; the other variables are integrated by Gauss-Hermite
#' quadrature (\code{gauss_hermite()}, with \code{chisq_nodes()} for
#' \eqn{X}): over \eqn{X_t} with \code{nodes[1]} nodes without a concurrent
#' control group; over \eqn{X_t} and \eqn{X_c} with \code{nodes[2]} nodes each,
#' the means entering through \eqn{\bar y_t - \bar y_c}, with a concurrent
#' control group when neither group has prior information or external data;
#' and over \eqn{X_t}, \eqn{X_c} and \eqn{\bar y_c} with \code{nodes[3]} nodes
#' each otherwise. See \code{src/oc_exact_continuous.cpp} for the criteria.
#' An endpoint on which smaller effects are favorable is reflected (all
#' means and thresholds change sign).
#'
#' @param design An object of class \code{"qdm_design_continuous"}.
#' @param scenarios Data frame of scenarios (checked).
#' @param nodes Numbers of quadrature nodes per dimension for the three
#'   cases above.
#'
#' @return A list with elements \code{exact} (the arguments of
#'   \code{cpp_oc_exact_continuous()} except the thresholds),
#'   \code{per_scenario} (\code{TRUE}) and \code{method}.
#' @noRd
oc_exact_continuous <- function(design, scenarios,
                                nodes = c(64L, 48L, 32L)) {
  r <- reflect_criterion(design$criterion)
  crit <- r$criterion
  flip <- r$flip
  sgn <- ifelse(flip, -1, 1)
  posterior <- crit$type == "posterior"
  q_go <- if (posterior) crit$theta_tv else crit$theta_null
  q_nogo <- if (posterior) crit$theta_mav else crit$theta_null
  arm_t <- exact_group_continuous(design$prior_t, design$n_t,
                                  design$external_t, posterior, crit$m_t,
                                  flip)
  control <- design$control
  if (control == "concurrent") {
    arm_c <- exact_group_continuous(design$prior_c, design$n_c,
                                    design$external_c, posterior, crit$m_c,
                                    flip)
  } else if (control == "external") {
    post_c <- posterior_continuous(design$prior_c, 0L,
                                   external = design$external_c)
    scale_c <- if (posterior) {
      sqrt(post_c$sigma2 / post_c$kappa)
    } else {
      sqrt(post_c$sigma2 * (1 / post_c$kappa + 1 / crit$m_c))
    }
    arm_c <- c(sgn * post_c$mu, scale_c, post_c$nu)
  } else if (control == "hypothetical") {
    # The squared scale of the control mean is r times that of the
    # treatment mean (with m_c future subjects for the predictive criterion)
    kappa_t <- design$n_t / arm_t[["b"]]
    nu_t <- arm_t[["nu"]]
    g <- if (posterior) {
      design$hypothetical_c$r / (nu_t * kappa_t)
    } else {
      design$hypothetical_c$r * (1 / kappa_t + 1 / crit$m_c) / nu_t
    }
    arm_c <- c(sgn * design$hypothetical_c$mean, g, nu_t)
  } else {
    arm_c <- sgn * design$fixed_c
  }
  code <- match(control, c("concurrent", "external", "hypothetical",
                           "fixed")) - 1L
  concurrent <- control == "concurrent"
  case <- if (!concurrent) {
    1L
  } else if (arm_t[["c"]] == 0 && arm_c[["c"]] == 0) {
    2L
  } else {
    3L
  }
  gh <- gauss_hermite(nodes[case])
  none <- numeric(0)
  exact <- list(
    arm_t = unname(arm_t), arm_c = unname(arm_c), control = code,
    method = if (identical(design$method, "MM")) 1L else 0L,
    q_go = q_go, q_nogo = q_nogo,
    mu_t = sgn * scenarios$mu_t, sd_t = scenarios$sd_t,
    mu_c = if (concurrent) sgn * scenarios$mu_c else rep(0, nrow(scenarios)),
    sd_c = if (concurrent) scenarios$sd_c else rep(1, nrow(scenarios)),
    x_t = chisq_nodes(gh$z, design$n_t - 1), w_t = gh$w,
    x_c = if (case >= 2L) chisq_nodes(gh$z, design$n_c - 1) else none,
    w_c = if (case >= 2L) gh$w else none,
    z_y = if (case == 3L) gh$z else none,
    w_y = if (case == 3L) gh$w else none
  )
  list(exact = exact, per_scenario = TRUE,
       method = sprintf(paste("numerical integration over the sample means",
                              "and standard deviations; probabilities by",
                              "%s"),
                        method_label(design$method, design$nMC,
                                     control == "fixed")))
}
