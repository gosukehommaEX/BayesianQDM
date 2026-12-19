#' Limits of the intervals of a decision
#'
#' For a criterion stated by intervals (argument \code{interval} of
#' \code{\link{criterion_posterior}} and \code{\link{criterion_predictive}}),
#' the limit of each interval that is compared with a threshold: for the Go
#' criterion, the lower limit of the one-sided interval of level
#' \eqn{\gamma_{go}} (the upper limit for \code{direction = "less"}), and for
#' the NoGo criterion, the upper limit of the one-sided interval of level
#' \eqn{\gamma_{nogo}} (the lower limit for \code{direction = "less"}). A
#' two-sided interval has the same limits, as its level is stored as the
#' equivalent threshold. The limit of the Go criterion is the value \eqn{q}
#' at which the probability of the Go event, with the threshold of the
#' criterion replaced by \eqn{q}, equals \eqn{\gamma_{go}}; it is found by
#' root finding (\code{effect_quantile()}) on the probabilities computed in
#' the same way as for the decision, with the same random numbers when they
#' are Monte Carlo estimates, so that the criterion is met if and only if
#' the limit is beyond the threshold. Likewise for the NoGo criterion.
#' Hazard ratios are searched on the log scale. The probabilities are
#' compared with the thresholds lowered by 1e-10, as in
#' \code{meets_threshold()}, so that when the probability is a step
#' function of \eqn{q} (a discrete future effect of a binary endpoint, or
#' Monte Carlo estimates) and equals a threshold on a whole step, the limit
#' is the end of the values of \eqn{q} at which the criterion is met.
#'
#' @param design A design (as checked by \code{check_design()}).
#' @param data_t,data_c Observed data, as in \code{\link{qdm_decide}}.
#' @param decide The function that computes the probabilities of the
#'   endpoint of the design, such as \code{decide_binary()}.
#' @param seed Random seed for each evaluation of the probabilities (see
#'   \code{with_seed()}).
#'
#' @return A list with numeric vectors \code{go} and \code{nogo}: one limit,
#'   or one limit per endpoint for two endpoints with a marginal rule.
#' @noRd
decision_limits <- function(design, data_t, data_c, decide, seed) {
  crit <- design$criterion
  pred <- crit$type == "predictive"
  k <- length(crit$gamma_go)
  less <- rep_len(crit$direction == "less", k)
  hr <- identical(design$effect, "hazard_ratio")
  tol <- 1e-10
  to_effect <- if (hr) exp else identity
  # Probabilities of the Go and NoGo events of endpoint j when both of its
  # thresholds are q
  probs <- function(q, j) {
    d <- design
    if (pred) {
      d$criterion$theta_null[j] <- q
    } else {
      d$criterion$theta_tv[j] <- q
      d$criterion$theta_mav[j] <- q
    }
    res <- with_seed(seed, decide(d, data_t, data_c))
    c(go = unname(res$prob_go[j]), nogo = unname(res$prob_nogo[j]))
  }
  support <- function(j) {
    if (design$endpoint == "continuous2" || hr) {
      return(c(-Inf, Inf))
    }
    if (design$endpoint == "binary2") {
      fixed <- design$fixed_c
      return(if (is.null(fixed)) c(-1, 1) else c(-fixed[j], 1 - fixed[j]))
    }
    effect_support(design)
  }
  # The point at which the distribution function cdf reaches p, also when
  # the distribution has an atom at an end of its range
  limit <- function(cdf, p, range) {
    if (is.finite(range[1L]) && cdf(range[1L]) >= p) {
      return(range[1L])
    }
    if (is.finite(range[2L]) && cdf(range[2L]) < p) {
      return(range[2L])
    }
    effect_quantile(cdf, p, range)
  }
  go <- nogo <- numeric(k)
  for (j in seq_len(k)) {
    range <- support(j)
    # Distribution function of the effect from the probabilities of the Go
    # event (P(theta > q), or P(theta < q) for direction = "less") and of
    # the NoGo event (P(theta <= q), or P(theta >= q))
    cdf_go <- function(u) {
      p <- probs(to_effect(u), j)[["go"]]
      if (less[j]) p else 1 - p
    }
    cdf_nogo <- function(u) {
      p <- probs(to_effect(u), j)[["nogo"]]
      if (less[j]) 1 - p else p
    }
    # Thresholds lowered by tol, as in meets_threshold()
    g <- crit$gamma_go[j] - tol
    h <- crit$gamma_nogo[j] - tol
    go[j] <- to_effect(limit(cdf_go, if (less[j]) g else 1 - g, range))
    nogo[j] <- to_effect(limit(cdf_nogo, if (less[j]) 1 - h else h, range))
  }
  list(go = go, nogo = nogo)
}
