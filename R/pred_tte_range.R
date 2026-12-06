#' Range of the grid of the log hazard for predictive probabilities computed
#' by numerical integration
#'
#' The range of \eqn{w = \log\lambda} beyond which all the Gamma
#' distributions of the hazard have tail probabilities below 1e-14, raised to
#' the floor below which the probabilities of the future study no longer
#' change (by more than about 1e-10): with an analysis at a calendar time
#' \eqn{\tau}, the probability that one of the \code{m} subjects has an event
#' is at most \eqn{m \lambda \tau}, and with dropout and an analysis at an
#' event it is at most \eqn{m \lambda / h} for the dropout hazard \eqn{h} of
#' the last piece (taken from its start); with an analysis at an event and
#' no dropout, all the subjects have events, and the criterion is decided
#' (the estimates are near 0) for hazards below 1e-6 divided by the end of
#' the enrollment.
#'
#' @param shape,rate Numeric vectors of the shapes and rates of the Gamma
#'   distributions.
#' @param m Number of subjects of the group in the future study.
#' @param conduct Conduct of the future study (\code{\link{conduct_tte}}).
#' @param to_floor Whether the range starts at the floor (for posterior
#'   distributions with all total observed times, as in the exact operating
#'   characteristics).
#'
#' @return A numeric vector with the lower and upper ends of the range.
#' @noRd
pred_tte_range <- function(shape, rate, m, conduct, to_floor = FALSE) {
  eps <- 1e-14
  # The quantiles of Gamma(shape, rate) are those of Gamma(shape, 1) divided
  # by the rate: qgamma(), which is slow at such small probabilities, is
  # computed once per distinct shape (the shapes of the posterior
  # distributions of simulated studies take few values)
  n <- max(length(shape), length(rate))
  shape <- rep_len(shape, n)
  rate <- rep_len(rate, n)
  us <- unique(shape)
  k <- match(shape, us)
  lo <- min(stats::qgamma(eps, us)[k] / rate)
  hi <- max(stats::qgamma(eps, us, lower.tail = FALSE)[k] / rate)
  ca <- conduct_args(conduct)
  n_drop <- length(ca$drop_hazard)
  floor <- if (ca$cut_events <= 0L) {
    1e-10 / (m * ca$cut_time)
  } else if (ca$drop_hazard[n_drop] > 0) {
    1e-10 / (m * (ca$drop_start[n_drop] + 1 / ca$drop_hazard[n_drop]))
  } else {
    1e-6 / ca$acc_time[length(ca$acc_time)]
  }
  w_lo <- if (to_floor) log(floor) else max(log(lo), log(floor))
  c(w_lo, max(log(hi), w_lo + 1))
}
