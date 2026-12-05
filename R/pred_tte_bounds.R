#' Bounds of the predictive criteria of a time-to-event design
#'
#' For the exact operating characteristics of a predictive criterion
#' without a concurrent control group (\code{oc_exact_tte()}), finds for
#' each number of events \eqn{d_t} of the treatment group and each
#' threshold the bound of the posterior rate \eqn{\beta_t = b_{t0} + E_t}
#' at which the predictive probability
#' \eqn{g = P(\tilde\theta > \theta_{NULL} \mid D)} crosses the threshold
#' (\code{cpp_pred_ni_bounds()}, root finding with the predictive
#' probability computed by \code{cpp_pred_ni_grid()}). The Go criterion is
#' \eqn{g \ge \gamma_{go}} (\eqn{1 - g \ge \gamma_{go}} with
#' \code{direction = "less"}) and the NoGo criterion
#' \eqn{1 - g \ge \gamma_{nogo}} (\eqn{g \ge \gamma_{nogo}}), with the
#' thresholds lowered by 1e-10 as in \code{meets_threshold()}. The set
#' \eqn{\{g \ge c\}} is the half-line \eqn{\{\beta_t \ge v\}} when \eqn{g}
#' increases with \eqn{\beta_t} and \eqn{\{\beta_t \le v\}} otherwise, and
#' \eqn{\{g \le c\}} is the other side of the same bound.
#'
#' @param exact The element \code{exact} of \code{oc_exact_tte()} for a
#'   predictive criterion (with the element \code{pred}).
#' @param gamma_go,gamma_nogo Numeric vectors of the thresholds.
#'
#' @return A list with matrices \code{v_go} and \code{v_nogo} (one row per
#'   number of events from 0 to \code{n_t}, one column per threshold) and
#'   the logical values \code{upper_go} and \code{upper_nogo} (half-lines
#'   \eqn{\{\beta_t \ge v\}} if \code{TRUE}).
#' @noRd
pred_tte_bounds <- function(exact, gamma_go, gamma_nogo) {
  p <- exact$pred
  if (exact$less) {
    # Go: g <= 1 - gamma_go; NoGo: g >= gamma_nogo
    target_go <- 1 - gamma_go + 1e-10
    target_nogo <- gamma_nogo - 1e-10
  } else {
    # Go: g >= gamma_go; NoGo: g <= 1 - gamma_nogo
    target_go <- gamma_go - 1e-10
    target_nogo <- 1 - gamma_nogo + 1e-10
  }
  bounds <- function(target) {
    cpp_pred_ni_bounds(p$w, p$h, exact$a_t0, exact$b_t0, exact$n_t,
                       as.numeric(target), p$increasing)
  }
  list(v_go = bounds(target_go), v_nogo = bounds(target_nogo),
       upper_go = if (exact$less) !p$increasing else p$increasing,
       upper_nogo = if (exact$less) p$increasing else !p$increasing)
}
