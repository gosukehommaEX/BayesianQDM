#' Differences between the decisions and those of the control variate
#'
#' For a sample with a control variate (element \code{cv} of
#' \code{oc_sample_continuous2()}), the indicators of the four decisions of
#' each simulated study minus those of the control variate, for one pair of
#' thresholds.
#'
#' @param sample A sample with the element \code{cv}.
#' @param gamma_go,gamma_nogo Thresholds of the design.
#' @param rule \code{"joint"}, \code{"and"} or \code{"or"}.
#'
#' @return A list of four integer matrices (one row per simulated study and
#'   one column per scenario) named \code{Go}, \code{NoGo}, \code{Gray} and
#'   \code{Miss}, with values -1, 0 and 1.
#' @noRd
cv_differences <- function(sample, gamma_go, gamma_nogo, rule) {
  go <- meets_criterion(sample$p_go, gamma_go, rule)
  nogo <- meets_criterion(sample$p_nogo, gamma_nogo, rule)
  go0 <- meets_criterion(sample$cv$p_go, gamma_go, rule)
  nogo0 <- meets_criterion(sample$cv$p_nogo, gamma_nogo, rule)
  list(Go = (go & !nogo) - (go0 & !nogo0),
       NoGo = (!go & nogo) - (!go0 & nogo0),
       Gray = (!go & !nogo) - (!go0 & !nogo0),
       Miss = (go & nogo) - (go0 & nogo0))
}
