#' Threshold refined by bisection
#'
#' Refines a threshold chosen from a grid by \code{qdm_calibrate()}: the
#' probability that the criterion is met does not increase with the
#' threshold and, when computed without simulation for one continuous
#' endpoint or a time-to-event endpoint, changes continuously. Between the
#' chosen value (probability at most the target) and the candidate before
#' it (0 for the first candidate), the interval is halved until it is at
#' most 1e-8 long, keeping the upper end at a probability at most the
#' target.
#'
#' @param exact The element \code{exact} of the list returned by
#'   \code{oc_sample()} for the two scenarios (\code{scenario_go},
#'   \code{scenario_nogo}).
#' @param grid The sorted candidate thresholds.
#' @param gamma The value chosen from \code{grid}, or \code{NA}.
#' @param target The target.
#' @param which 1 for the Go criterion under the first scenario, 2 for the
#'   NoGo criterion under the second.
#'
#' @return A list with elements \code{gamma} (the refined threshold, or
#'   \code{NA}) and \code{prob} (its probability).
#' @noRd
refine_gamma <- function(exact, grid, gamma, target, which) {
  if (is.na(gamma)) {
    return(list(gamma = NA_real_, prob = NA_real_))
  }
  prob_at <- function(g) {
    if (which == 1L) {
      oc_exact_eval(exact, g, 0.5, need = c(1L, 0L))$go[1L, 1L]
    } else {
      oc_exact_eval(exact, 0.5, g, need = c(0L, 2L))$nogo[2L, 1L]
    }
  }
  i <- match(gamma, grid)
  lo <- if (i > 1L) grid[i - 1L] else 0
  hi <- gamma
  p_hi <- prob_at(hi)
  while (hi - lo > 1e-8) {
    mid <- (lo + hi) / 2
    p <- prob_at(mid)
    if (p <= target + 1e-12) {
      hi <- mid
      p_hi <- p
    } else {
      lo <- mid
    }
  }
  list(gamma = hi, prob = p_hi)
}
