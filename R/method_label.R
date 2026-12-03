#' Description of the method used to compute probabilities
#'
#' @param method One of \code{"NI"}, \code{"MM"}, \code{"MC"} or
#'   \code{"raking"} (Monte Carlo estimates of two binary endpoints raked to
#'   the exact marginal probabilities).
#' @param nMC Number of Monte Carlo draws.
#' @param fixed Logical; if \code{TRUE} (fixed control), the probabilities
#'   are computed exactly whatever the method.
#'
#' @return A character string.
#' @noRd
method_label <- function(method, nMC, fixed = FALSE) {
  if (fixed) {
    return("exact computation (fixed control)")
  }
  switch(method,
         NI = "numerical integration",
         MM = "moment-matching approximation",
         MC = sprintf("Monte Carlo simulation (nMC = %d)", nMC),
         raking = sprintf(paste("Monte Carlo simulation (nMC = %d) raked to",
                                "the exact marginal probabilities"), nMC))
}
