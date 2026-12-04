#' Decision probabilities from outcomes and their probabilities
#'
#' @param sample A list returned by \code{oc_sample()}. If it has an element
#'   \code{exact} (\code{oc_exact_continuous()}), the probabilities are
#'   computed without simulation by \code{oc_exact_eval()}. If it has an
#'   element \code{cv} (control variate of two continuous endpoints; see
#'   \code{cv_sample_continuous2()}), the probabilities of the decisions
#'   of the control variate (\code{cv_prob_continuous2()}) plus the mean
#'   differences between the decisions of the simulated studies and those
#'   of the control variate (\code{cv_differences()}), clipped to
#'   \code{[0, 1]} and divided by their sum.
#' @param gamma_go,gamma_nogo Thresholds of the Go and NoGo criteria.
#' @param rule One of \code{"joint"}, \code{"and"} or \code{"or"}.
#'
#' @return A matrix with one row per scenario and columns \code{Go},
#'   \code{NoGo}, \code{Gray} and \code{Miss} (\code{NA} for scenarios that
#'   are not evaluable).
#' @noRd
oc_from_sample <- function(sample, gamma_go, gamma_nogo, rule = "joint") {
  if (!is.null(sample[["exact"]])) {
    met <- oc_exact_eval(sample$exact, gamma_go, gamma_nogo)
    return(outcomes_from_met(met$go[, 1L], met$nogo[, 1L], met$both[, 1L]))
  }
  if (!is.null(sample[["cv"]])) {
    met <- do.call(rbind, lapply(seq_along(sample$cv$grids), function(j) {
      cv_prob_continuous2(sample$cv, j, gamma_go, gamma_nogo, rule)
    }))
    d <- cv_differences(sample, gamma_go, gamma_nogo, rule)
    out <- outcomes_from_met(met[, "go"], met[, "nogo"], met[, "both"]) +
      matrix(vapply(d, function(x) colSums(sample$weights * x),
                    numeric(nrow(met))), ncol = 4L)
    out <- pmin(pmax(out, 0), 1)
    return(out / rowSums(out))
  }
  go <- meets_criterion(sample$p_go, gamma_go, rule)
  nogo <- meets_criterion(sample$p_nogo, gamma_nogo, rule)
  out <- cbind(Go = outcome_prob(go & !nogo, sample),
               NoGo = outcome_prob(!go & nogo, sample),
               Gray = outcome_prob(!go & !nogo, sample),
               Miss = outcome_prob(go & nogo, sample))
  pmin(pmax(out, 0), 1)
}
