#' Calibration of the decision thresholds
#'
#' Chooses the thresholds \eqn{\gamma_{go}} and \eqn{\gamma_{nogo}} of the
#' criterion of a design so that the probabilities of a false Go decision and
#' a false NoGo decision are controlled.
#'
#' The threshold \eqn{\gamma_{go}} is the smallest value in \code{grid} for
#' which the probability that the Go criterion is met under
#' \code{scenario_go}, a scenario under which a Go decision would be wrong
#' (typically with no or a small treatment effect), is at most
#' \code{target_go}. The threshold \eqn{\gamma_{nogo}} is the smallest value
#' in \code{grid} for which the probability that the NoGo criterion is met
#' under \code{scenario_nogo}, a scenario under which a NoGo decision would
#' be wrong (typically with the expected treatment effect), is at most
#' \code{target_nogo}. Both
#' probabilities decrease as the threshold increases, so the chosen thresholds
#' are the least strict ones that meet the targets (the estimates with the
#' control variate of two continuous endpoints, see
#' \code{\link{design_continuous2}}, can increase slightly with the
#' threshold).
#'
#' With \code{refine = TRUE}, each threshold is then refined between the
#' chosen value and the candidate before it (0 for the first) by bisection
#' to within 1e-8: the result is the smallest threshold (up to 1e-8) whose
#' probability is at most the target. This needs probabilities that change
#' continuously with the threshold, computed without simulation: one
#' continuous endpoint or a time-to-event endpoint with
#' \code{approach = "exact"}. Enumerated outcomes give probabilities that
#' change in steps, and simulated ones depend on the random numbers.
#'
#' The decision probabilities of the design with the chosen thresholds are
#' computed under both scenarios. If \eqn{\gamma_{go} + \gamma_{nogo} \le 1}
#' (and, for two endpoints with the marginal rule \code{"or"}, for any
#' thresholds), Miss decisions (both criteria met) can occur, and a warning is
#' given when they have positive probability.
#'
#' For a criterion stated by intervals (argument \code{interval} of
#' \code{\link{criterion_posterior}} and \code{\link{criterion_predictive}}),
#' the thresholds are the equivalent probability thresholds, which are also
#' the levels of one-sided intervals. A two-sided interval of level
#' \eqn{L} has the threshold \eqn{(1 + L) / 2}, so a chosen threshold of at
#' most 0.5 has no two-sided interval: the criterion of the returned design
#' is then stated by one-sided intervals, with a warning.
#'
#' @param design A design created by \code{\link{design_binary}},
#'   \code{\link{design_continuous}}, \code{\link{design_binary2}},
#'   \code{\link{design_continuous2}} or \code{\link{design_tte}}, or a design
#'   specification started by \code{\link{qdm_endpoint}}, which is built by
#'   \code{\link{qdm_build}}. Its
#'   thresholds are replaced by the calibrated ones. For two endpoints with a
#'   marginal rule (\code{rule = "and"} or \code{"or"}), the same threshold is
#'   used for both endpoints.
#' @param scenario_go,scenario_nogo Data frames with one row each, giving the
#'   scenarios used to calibrate \eqn{\gamma_{go}} and \eqn{\gamma_{nogo}}
#'   (see \code{\link{qdm_oc}} for the columns). For two binary endpoints, the
#'   correlations must be feasible.
#' @param target_go,target_nogo Upper bounds for the probabilities that the
#'   Go criterion is met under \code{scenario_go} and that the NoGo criterion
#'   is met under \code{scenario_nogo}, strictly between 0 and 1.
#' @param grid Candidate thresholds, strictly between 0 and 1. The default
#'   gives 0.01, 0.02, ..., 0.99 as the numbers written with two decimals
#'   (\code{seq(0.01, 0.99, by = 0.01)} gives numbers such as
#'   0.7000000000000001 instead of 0.7).
#' @param nsim,seed As in \code{\link{qdm_oc}}. The probabilities for all
#'   values of \code{grid} are computed from the same outcomes (simulated
#'   studies or enumerated outcomes) and the same Monte Carlo draws, or
#'   without simulation for a continuous or time-to-event design with
#'   \code{approach = "exact"} (see \code{\link{design_continuous}} and
#'   \code{\link{design_tte}}).
#' @param refine Whether to refine the thresholds by bisection (see
#'   Details); \code{FALSE} (the default) keeps the values of \code{grid}.
#'
#' @return An object of class \code{"qdm_calibration"}: a list with elements
#'   \describe{
#'     \item{gamma_go, gamma_nogo}{The chosen thresholds (\code{NA} if no
#'       value in \code{grid} meets the target), refined with
#'       \code{refine = TRUE}.}
#'     \item{prob_go, prob_nogo}{The probabilities that the Go criterion is
#'       met under \code{scenario_go} and that the NoGo criterion is met under
#'       \code{scenario_nogo}, at the chosen thresholds.}
#'     \item{target_go, target_nogo}{The targets.}
#'     \item{curve}{A data frame with the columns \code{gamma} (the grid),
#'       \code{prob_go} and \code{prob_nogo} (the two probabilities at each
#'       threshold); not refined.}
#'     \item{oc}{A data frame of the decision probabilities with the chosen
#'       thresholds under the two scenarios (\code{NULL} if a threshold was
#'       not found).}
#'     \item{design}{The design with the chosen thresholds (\code{NULL} if a
#'       threshold was not found).}
#'     \item{scenario_go, scenario_nogo, method}{The scenarios and the method
#'       of computation.}
#'     \item{refine}{The argument \code{refine}.}
#'   }
#'   When the studies are simulated, the attribute \code{se} is a matrix of
#'   the Monte Carlo standard errors of \code{prob_go} and \code{prob_nogo}
#'   of \code{curve} (see \code{\link{qdm_oc}}) and the attribute
#'   \code{nsim} the number of simulated studies; the element \code{oc} has
#'   the same attributes as the result of \code{qdm_oc()}.
#'
#' @family operations
#' @examples
#' des <- design_binary(
#'   n_t = 12, n_c = 12,
#'   prior_t = prior_beta(0.5, 0.5), prior_c = prior_beta(0.5, 0.5),
#'   criterion = criterion_posterior(theta_tv = 0.2, theta_mav = 0.1,
#'                                   gamma_go = 0.5, gamma_nogo = 0.8)
#' )
#' cal <- qdm_calibrate(des,
#'                      scenario_go = data.frame(pi_t = 0.4, pi_c = 0.4),
#'                      scenario_nogo = data.frame(pi_t = 0.7, pi_c = 0.4),
#'                      target_go = 0.05, target_nogo = 0.2)
#' cal
#' plot(cal)
#' cal$design
#'
#' # Thresholds refined by bisection (continuous endpoint, computed without
#' # simulation)
#' des2 <- design_continuous(
#'   n_t = 12, n_c = 12,
#'   prior_t = prior_vague(), prior_c = prior_vague(),
#'   criterion = criterion_posterior(theta_tv = 30, theta_mav = 15,
#'                                   gamma_go = 0.6, gamma_nogo = 0.7),
#'   method = "MM", approach = "exact"
#' )
#' qdm_calibrate(des2,
#'               scenario_go = data.frame(mu_t = 15, sd_t = 25, mu_c = 0,
#'                                        sd_c = 25),
#'               scenario_nogo = data.frame(mu_t = 40, sd_t = 25, mu_c = 0,
#'                                          sd_c = 25),
#'               target_go = 0.1, target_nogo = 0.1, refine = TRUE)
#' @export
qdm_calibrate <- function(design, scenario_go, scenario_nogo, target_go,
                          target_nogo, grid = (1:99) / 100,
                          nsim = 10000L, seed = NULL, refine = FALSE) {
  design <- check_design(design)
  scenario_go <- check_scenarios(design, scenario_go, "scenario_go",
                                 one_row = TRUE, feasible = TRUE)
  scenario_nogo <- check_scenarios(design, scenario_nogo, "scenario_nogo",
                                   one_row = TRUE, feasible = TRUE)
  check_numeric(target_go, "target_go", lower = 0, upper = 1,
                lower_open = TRUE, upper_open = TRUE)
  check_numeric(target_nogo, "target_nogo", lower = 0, upper = 1,
                lower_open = TRUE, upper_open = TRUE)
  check_numeric(grid, "grid", len = NULL, lower = 0, upper = 1,
                lower_open = TRUE, upper_open = TRUE)
  grid <- sort(unique(grid))
  check_numeric(nsim, "nsim", lower = 1, upper = .Machine$integer.max,
                integer = TRUE)
  if (!is.null(seed)) {
    check_numeric(seed, "seed", lower = -.Machine$integer.max,
                  upper = .Machine$integer.max, integer = TRUE)
  }
  check_flag(refine, "refine")
  if (refine && !(design$endpoint %in% c("continuous", "tte") &&
                  design_approach(design) == "exact")) {
    stop(paste("refine = TRUE needs probabilities computed without",
               "simulation for one continuous endpoint or a time-to-event",
               "endpoint (approach = \"exact\"); the probabilities of",
               "other designs change in steps with the thresholds or",
               "depend on random numbers."), call. = FALSE)
  }
  cols <- scenario_columns(design)$names
  scenarios <- rbind(scenario_go[, cols, drop = FALSE],
                     scenario_nogo[, cols, drop = FALSE])
  sample <- with_seed(seed, oc_sample(design, scenarios, nsim))
  rule <- design$criterion$rule
  se_curve <- NULL
  if (!is.null(sample[["exact"]])) {
    # Only P(Go criterion met) under scenario_go and P(NoGo criterion
    # met) under scenario_nogo are needed
    met <- oc_exact_eval(sample$exact, grid, grid, need = c(1L, 2L))
    curve <- data.frame(gamma = grid, prob_go = met$go[1L, ],
                        prob_nogo = met$nogo[2L, ])
  } else {
    c_go <- met_curve_sample(sample, 1L, grid, "go", rule)
    c_nogo <- met_curve_sample(sample, 2L, grid, "nogo", rule)
    curve <- data.frame(gamma = grid, prob_go = c_go$prob,
                        prob_nogo = c_nogo$prob)
    if (!is.null(sample$nsim)) {
      se_curve <- cbind(prob_go = c_go$se, prob_nogo = c_nogo$se)
    }
  }
  gamma_go <- select_gamma(grid, curve$prob_go, target_go)
  gamma_nogo <- select_gamma(grid, curve$prob_nogo, target_nogo)
  prob_go <- curve$prob_go[match(gamma_go, grid)]
  prob_nogo <- curve$prob_nogo[match(gamma_nogo, grid)]
  if (refine) {
    r_go <- refine_gamma(sample$exact, grid, gamma_go, target_go, 1L)
    r_nogo <- refine_gamma(sample$exact, grid, gamma_nogo, target_nogo, 2L)
    gamma_go <- r_go$gamma
    prob_go <- r_go$prob
    gamma_nogo <- r_nogo$gamma
    prob_nogo <- r_nogo$prob
  }
  if (is.na(gamma_go)) {
    warning(sprintf(paste("No value in 'grid' gives a probability of meeting",
                          "the Go criterion of at most %s under",
                          "'scenario_go'."), format(target_go)),
            call. = FALSE)
  }
  if (is.na(gamma_nogo)) {
    warning(sprintf(paste("No value in 'grid' gives a probability of meeting",
                          "the NoGo criterion of at most %s under",
                          "'scenario_nogo'."), format(target_nogo)),
            call. = FALSE)
  }
  oc <- NULL
  new_design <- NULL
  if (!is.na(gamma_go) && !is.na(gamma_nogo)) {
    new_design <- design
    k <- length(design$criterion$gamma_go)
    new_design$criterion$gamma_go <- rep(gamma_go, k)
    new_design$criterion$gamma_nogo <- rep(gamma_nogo, k)
    if (identical(design$criterion$interval, "two-sided") &&
        min(gamma_go, gamma_nogo) <= 0.5) {
      new_design$criterion$interval <- "one-sided"
      warning(paste("A chosen threshold is at most 0.5, which is not the",
                    "threshold of a two-sided interval (level (1 + L) / 2);",
                    "the criterion of the calibrated design is stated by",
                    "one-sided intervals."), call. = FALSE)
    }
    probs <- oc_from_sample(sample, new_design$criterion$gamma_go,
                            new_design$criterion$gamma_nogo, rule)
    oc <- cbind(data.frame(scenario = c("scenario_go", "scenario_nogo")),
                scenarios, as.data.frame(probs))
    rownames(oc) <- NULL
    attr(oc, "se") <- oc_se(sample, new_design$criterion$gamma_go,
                            new_design$criterion$gamma_nogo, rule, probs)
    attr(oc, "nsim") <- sample$nsim
    warn_miss(oc$Miss, rule)
  }
  structure(list(gamma_go = gamma_go, gamma_nogo = gamma_nogo,
                 prob_go = prob_go, prob_nogo = prob_nogo,
                 target_go = target_go, target_nogo = target_nogo,
                 curve = curve, oc = oc, design = new_design,
                 scenario_go = scenario_go, scenario_nogo = scenario_nogo,
                 method = sample$method, refine = refine),
            class = "qdm_calibration", se = se_curve, nsim = sample$nsim)
}
