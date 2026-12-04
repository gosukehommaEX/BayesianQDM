#' Computation of the operating characteristics of a design
#'
#' The approach of a design with one continuous endpoint or a time-to-event
#' endpoint: the value of \code{approach} given to
#' \code{\link{design_continuous}} or \code{\link{design_tte}}
#' (\code{"simulation"} by default), or \code{"simulation"} for a design
#' without the element \code{approach} (created by version 1.1.0 or
#' earlier), whose operating characteristics were simulated.
#'
#' @param design A design with one continuous endpoint or a time-to-event
#'   endpoint.
#'
#' @return \code{"exact"} or \code{"simulation"}.
#' @noRd
design_approach <- function(design) {
  if (is.null(design$approach)) "simulation" else design$approach
}
