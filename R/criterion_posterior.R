#' Decision criterion based on posterior probability
#'
#' Specifies a Go/NoGo decision criterion based on the posterior probability
#' of the treatment effect \eqn{\theta} (the difference between the treatment
#' and control groups, or their hazard ratio for a time-to-event endpoint)
#' given the proof-of-concept data \eqn{D}.
#'
#' For one endpoint, the Go region is \eqn{\theta > \theta_{TV}} and the NoGo
#' region is \eqn{\theta \le \theta_{MAV}}. The Go criterion is
#' \eqn{\Pr(\theta > \theta_{TV} \mid D) \ge \gamma_{go}} and the NoGo
#' criterion is \eqn{\Pr(\theta \le \theta_{MAV} \mid D) \ge \gamma_{nogo}}.
#' In the notation of Kang et al. (2026), where the NoGo criterion is
#' \eqn{\Pr(\theta > \theta_{MAV} \mid D) \le \gamma_2}, this corresponds to
#' \eqn{\gamma_{nogo} = 1 - \gamma_2}.
#'
#' By default, larger effects are favorable (\code{direction = "greater"},
#' with \eqn{\theta_{TV} > \theta_{MAV}}), as for most efficacy endpoints.
#' For an endpoint on which smaller effects are favorable, such as the rate
#' of an adverse event or a hazard ratio, \code{direction = "less"} reverses
#' the inequalities (with \eqn{\theta_{TV} < \theta_{MAV}}): the Go region
#' is \eqn{\theta < \theta_{TV}}, the NoGo region is
#' \eqn{\theta \ge \theta_{MAV}}, and the criteria are
#' \eqn{\Pr(\theta < \theta_{TV} \mid D) \ge \gamma_{go}} and
#' \eqn{\Pr(\theta \ge \theta_{MAV} \mid D) \ge \gamma_{nogo}}.
#'
#' For two endpoints, the target values and minimum acceptable values divide
#' the plane of \eqn{(\theta_1, \theta_2)} into nine regions (see
#' \code{\link{qdm_regions}}). The Go criterion is that the posterior
#' probability of the union of \code{go_regions} is at least
#' \eqn{\gamma_{go}}, and the NoGo criterion is that the posterior probability
#' of the union of \code{nogo_regions} is at least \eqn{\gamma_{nogo}}
#' (Yamaguchi et al., submitted, equations 2 and 3). With \code{rule = "and"}
#' or \code{"or"}, the criteria are instead based on the marginal posterior
#' probabilities of each endpoint (equations 4 and 5): the Go criterion is
#' \eqn{\Pr(\theta_1 > \theta_{TV1} \mid D) \ge \gamma_{go1}} and (or)
#' \eqn{\Pr(\theta_2 > \theta_{TV2} \mid D) \ge \gamma_{go2}}, and the NoGo
#' criterion is \eqn{\Pr(\theta_1 \le \theta_{MAV1} \mid D) \ge
#' \gamma_{nogo1}} and (or)
#' \eqn{\Pr(\theta_2 \le \theta_{MAV2} \mid D) \ge \gamma_{nogo2}}.
#'
#' With two endpoints, \code{direction} can differ between the endpoints,
#' for example an efficacy endpoint (\code{"greater"}) and a safety endpoint
#' (\code{"less"}). The regions are then defined on the favorable side of
#' each endpoint: region 1 has both effects beyond their target values in
#' the favorable direction (see \code{\link{qdm_regions}}).
#'
#' The decision is Go if only the Go criterion is met, NoGo if only the NoGo
#' criterion is met, Gray if neither is met, and Miss if both are met. For one
#' endpoint, Miss can occur only when \eqn{\gamma_{go} + \gamma_{nogo} \le 1}.
#'
#' With \code{interval = "one-sided"} or \code{"two-sided"}, the same
#' criteria are stated by credible intervals of the treatment effect, and
#' \code{gamma_go} and \code{gamma_nogo} are the levels of the intervals. The
#' Go criterion is that the lower limit of the one-sided credible interval of
#' level \eqn{\gamma_{go}} (the \eqn{1 - \gamma_{go}} quantile of the
#' posterior distribution of \eqn{\theta}) is at least \eqn{\theta_{TV}},
#' which holds if and only if
#' \eqn{\Pr(\theta > \theta_{TV} \mid D) \ge \gamma_{go}}. The NoGo
#' criterion is that the upper limit of the one-sided credible interval of
#' level \eqn{\gamma_{nogo}} (the \eqn{\gamma_{nogo}} quantile) is at most
#' \eqn{\theta_{MAV}}, which holds if and only if
#' \eqn{\Pr(\theta \le \theta_{MAV} \mid D) \ge \gamma_{nogo}}. For
#' \code{direction = "less"}, the upper limit is compared with
#' \eqn{\theta_{TV}} and the lower limit with \eqn{\theta_{MAV}}. The
#' equal-tailed two-sided interval of level \eqn{L} has the limits of the
#' one-sided intervals of level \eqn{(1 + L) / 2}, so a two-sided level
#' \eqn{L} is the probability threshold \eqn{(1 + L) / 2}. The criteria are
#' evaluated through these probabilities, so the decisions and the operating
#' characteristics are those of the equivalent probability thresholds;
#' \code{\link{qdm_decide}} also gives the limits of the intervals. For two
#' endpoints, the intervals are those of the marginal posterior distributions,
#' so \code{interval} needs \code{rule = "and"} or \code{"or"}: the joint
#' rule is based on probabilities of regions of the plane, which have no
#' intervals. Highest posterior density intervals are not equivalent to
#' probability thresholds and are not available.
#'
#' @param theta_tv Target value (TV) of the treatment effect: a number for one
#'   endpoint or a numeric vector of length 2 for two endpoints.
#' @param theta_mav Minimum acceptable value (MAV) of the treatment effect, of
#'   the same length as \code{theta_tv}. Each element must be smaller than the
#'   corresponding element of \code{theta_tv} (larger for
#'   \code{direction = "less"}).
#' @param gamma_go Probability threshold for the Go criterion, strictly
#'   between 0 and 1. With \code{rule = "and"} or \code{"or"}, one threshold
#'   per endpoint (a single number is used for both). With \code{interval},
#'   the level of the credible interval of the Go criterion.
#' @param gamma_nogo Probability threshold for the NoGo criterion, strictly
#'   between 0 and 1, given in the same way as \code{gamma_go}. With
#'   \code{interval}, the level of the credible interval of the NoGo
#'   criterion.
#' @param go_regions Region numbers (from 1 to 9) forming the Go region for two
#'   endpoints with \code{rule = "joint"}. Ignored for one endpoint. The
#'   default, region 1, requires both effects to be beyond their target
#'   values in the favorable direction.
#' @param nogo_regions Region numbers (from 1 to 9) forming the NoGo region for
#'   two endpoints with \code{rule = "joint"}. Ignored for one endpoint. The
#'   default, region 9, requires both effects to be at most their minimum
#'   acceptable values (at least, for \code{direction = "less"}).
#' @param rule For two endpoints, \code{"joint"} (the default; probabilities
#'   of unions of regions), \code{"and"} or \code{"or"} (marginal
#'   probabilities of each endpoint, combined with AND or OR). Ignored for one
#'   endpoint.
#' @param direction \code{"greater"} (the default) if larger treatment effects
#'   are favorable, or \code{"less"} if smaller effects are favorable. For
#'   two endpoints, a single value for both or one value per endpoint.
#' @param interval \code{NULL} (the default) to state the criteria by
#'   posterior probabilities, or \code{"one-sided"} or \code{"two-sided"} to
#'   state them by credible intervals of the treatment effect (see Details):
#'   \code{gamma_go} and \code{gamma_nogo} are then the levels of the
#'   intervals. Not available for two endpoints with \code{rule = "joint"}.
#'
#' @return An object of class
#'   \code{c("qdm_criterion_posterior", "qdm_criterion")}. With
#'   \code{interval}, its elements \code{gamma_go} and \code{gamma_nogo} are
#'   the equivalent probability thresholds, and the element \code{interval}
#'   is the kind of interval.
#'
#' @references
#' Kang, R., Yamaguchi, Y. and Han, C. (2026). Bayesian quantitative
#' decision-making framework in cell and gene therapy development for rare
#' diseases. \emph{Journal of Biopharmaceutical Statistics}.
#' \doi{10.1080/10543406.2026.2655410}
#'
#' Yamaguchi, Y., Hu, H., Huang, Y., Han, C., Homma, G. and Wang, A.
#' (submitted). Bivariate Bayesian quantitative decision-making for two
#' endpoints in rare disease drug development.
#'
#' @family criteria
#' @examples
#' # One endpoint
#' criterion_posterior(theta_tv = 0.2, theta_mav = 0.1,
#'                     gamma_go = 0.5, gamma_nogo = 0.8)
#'
#' # Two endpoints
#' criterion_posterior(theta_tv = c(0.2, 0.15), theta_mav = c(0.1, 0.05),
#'                     gamma_go = 0.3, gamma_nogo = 0.4)
#'
#' # Two endpoints, marginal criteria combined with AND
#' criterion_posterior(theta_tv = c(0.2, 0.15), theta_mav = c(0.1, 0.05),
#'                     gamma_go = c(0.6, 0.5), gamma_nogo = 0.7, rule = "and")
#'
#' # Rate of an adverse event: Go if it is likely to be reduced by more than
#' # 0.1, NoGo if it is likely not to be reduced
#' criterion_posterior(theta_tv = -0.1, theta_mav = 0, gamma_go = 0.6,
#'                     gamma_nogo = 0.7, direction = "less")
#'
#' # Efficacy (larger is better) and safety (smaller is better) endpoints
#' criterion_posterior(theta_tv = c(0.2, -0.1), theta_mav = c(0.1, 0),
#'                     gamma_go = 0.5, gamma_nogo = 0.5,
#'                     direction = c("greater", "less"))
#'
#' # The same criterion as the first, stated by one-sided credible intervals:
#' # Go if the lower limit of the one-sided interval of level 0.5 is at least
#' # 0.2, NoGo if the upper limit of the one-sided interval of level 0.8 is at
#' # most 0.1
#' criterion_posterior(theta_tv = 0.2, theta_mav = 0.1,
#'                     gamma_go = 0.5, gamma_nogo = 0.8,
#'                     interval = "one-sided")
#'
#' # Two-sided intervals of level 0.6 (probability thresholds 0.8)
#' criterion_posterior(theta_tv = 0.2, theta_mav = 0.1,
#'                     gamma_go = 0.6, gamma_nogo = 0.6,
#'                     interval = "two-sided")
#' @export
criterion_posterior <- function(theta_tv, theta_mav, gamma_go, gamma_nogo,
                                go_regions = 1L, nogo_regions = 9L,
                                rule = c("joint", "and", "or"),
                                direction = "greater", interval = NULL) {
  check_numeric(theta_tv, "theta_tv", len = NULL)
  n_endpoints <- length(theta_tv)
  if (!(n_endpoints %in% c(1L, 2L))) {
    stop("'theta_tv' must have length 1 (one endpoint) or 2 (two endpoints).",
         call. = FALSE)
  }
  check_numeric(theta_mav, "theta_mav", len = n_endpoints)
  direction <- check_direction(direction, n_endpoints)
  greater <- direction == "greater"
  if (any(greater & theta_tv <= theta_mav)) {
    stop(paste("Each element of 'theta_tv' must be greater than that of",
               "'theta_mav' for direction = \"greater\"; use direction =",
               "\"less\" if smaller effects are favorable."), call. = FALSE)
  }
  if (any(!greater & theta_tv >= theta_mav)) {
    stop(paste("Each element of 'theta_tv' must be smaller than that of",
               "'theta_mav' for direction = \"less\"."), call. = FALSE)
  }
  rule <- match.arg(rule)
  given <- !missing(go_regions) || !missing(nogo_regions)
  r <- check_rule(rule, n_endpoints, gamma_go, gamma_nogo, go_regions,
                  nogo_regions, regions_given = given, n_regions = 9L)
  interval <- check_interval(interval, n_endpoints, r$rule)
  out <- structure(list(type = "posterior", n_endpoints = n_endpoints,
                        theta_tv = theta_tv, theta_mav = theta_mav,
                        gamma_go = interval_gamma(r$gamma_go, interval),
                        gamma_nogo = interval_gamma(r$gamma_nogo, interval),
                        go_regions = r$go, nogo_regions = r$nogo,
                        rule = r$rule, direction = direction),
                   class = c("qdm_criterion_posterior", "qdm_criterion"))
  if (!is.null(interval)) {
    out$interval <- interval
  }
  out
}
