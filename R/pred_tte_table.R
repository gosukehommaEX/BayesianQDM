#' Table of the distribution of the log plug-in hazard estimate of a group
#' of a future study
#'
#' For a group of \code{m} subjects of a future study analyzed at a calendar
#' time, tabulates the distribution function of
#' \eqn{U = \log\{(a + d) / (b + E)\}}, the log of the estimate of its hazard
#' with the prior \eqn{(a, b)} of the group, on a grid of \eqn{u} with steps
#' of 0.02, for the hazards of an adaptive grid of \eqn{w = \log\lambda}
#' (\code{cpp_pred_tte_table()}, \code{pred_tte_refine()} with tolerance
#' 1e-5). \eqn{U} increases stochastically with the hazard (more events and
#' shorter observed times), so the grid of \eqn{u} is cut where the
#' distribution function is at most 1e-9 at the smallest hazard of the range
#' and at least its largest value minus 1e-9 at the largest hazard: beyond
#' these points, it is within 1e-9 of the end values for all hazards of the
#' range (the values of the table are accurate to about 1e-10). The point
#' mass of
#' \eqn{U = \log(a / b)} of a group with no subject enrolled at the
#' analysis, \eqn{\{1 - F_A(\tau)\}^m} for the distribution function
#' \eqn{F_A} of the enrollment time, the same for all hazards, is not in the
#' table.
#'
#' @param m Number of subjects of the group.
#' @param prior Gamma prior distribution of the hazard of the group
#'   (\code{"qdm_prior_gamma"}), used by the estimate.
#' @param conduct Conduct of the future study, with an analysis at a
#'   calendar time.
#' @param w_range Range of the grid of \eqn{w} (\code{pred_tte_range()}).
#'
#' @return A list with elements \code{w} (grid of the log hazard), \code{f}
#'   (matrix with one row per element of \code{w} and one column per element
#'   of \code{u}), \code{u}, \code{atom} (the point mass) and \code{prior}
#'   (shape and rate).
#' @noRd
pred_tte_table <- function(m, prior, conduct, w_range) {
  du <- 0.02
  ca <- conduct_args(conduct)
  a <- prior$shape
  b <- prior$rate
  # The estimate lies between a / (b + m tau) and (a + m) / b
  lo <- log(a / (b + m * ca$cut_time)) - du
  hi <- log((a + m) / b) + du
  u <- lo + du * (seq_len(as.integer(ceiling((hi - lo) / du)) + 1L) - 1L)
  fun <- function(w, u) {
    cpp_pred_tte_table(m, a, b, exp(w), u, ca$acc_time, ca$acc_cum,
                       ca$drop_start, ca$drop_hazard, ca$cut_time)
  }
  f_a <- stats::approx(ca$acc_time, c(0, ca$acc_cum), xout = ca$cut_time,
                       rule = 2)$y
  atom <- (1 - f_a)^m
  # The part of the grid of u where the distribution function changes for
  # some hazard of the range
  ends <- fun(w_range, u)
  low <- which(ends[1L, ] <= 1e-9)
  high <- which(ends[2L, ] >= 1 - atom - 1e-9)
  first <- if (length(low) > 0L) max(low) else 1L
  last <- if (length(high) > 0L) min(high) else length(u)
  if (last > first) {
    u <- u[first:last]
  }
  g <- pred_tte_refine(function(w) fun(w, u), w_range[1L], w_range[2L],
                       tol = 1e-5)
  list(w = g$w, f = g$y, u = u, atom = atom, prior = c(a, b))
}
