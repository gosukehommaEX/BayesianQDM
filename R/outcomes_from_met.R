#' Decision probabilities from the probabilities of meeting the criteria
#'
#' The decision is Go if only the Go criterion is met, NoGo if only the NoGo
#' criterion is met, Gray if neither is met and Miss if both are met. A
#' probability of meeting both criteria below 1e-10, within the numerical
#' error of the integration, is set to 0: with
#' \code{gamma_go + gamma_nogo < 1}, both criteria can be met, but sometimes
#' only for extreme data (for example, sample standard deviations several
#' times the true one), with probabilities such as 1e-17.
#'
#' @param go,nogo,both Numeric vectors (one element per scenario): the
#'   probabilities of meeting the Go criterion, the NoGo criterion and both.
#'
#' @return A matrix with one row per scenario and columns \code{Go},
#'   \code{NoGo}, \code{Gray} and \code{Miss}, each between 0 and 1.
#' @noRd
outcomes_from_met <- function(go, nogo, both) {
  both[both < 1e-10] <- 0
  out <- cbind(Go = go - both, NoGo = nogo - both,
               Gray = 1 - go - nogo + both, Miss = both)
  pmin(pmax(out, 0), 1)
}
