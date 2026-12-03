#' Computation of the operating characteristics of a design
#'
#' The approach of a design with one continuous endpoint or a time-to-event
#' endpoint: the value of \code{approach} given to
#' \code{\link{design_continuous}} or \code{\link{design_tte}}, or, when it
#' is \code{NULL} (the default, and for designs created before version
#' 1.1.0.9000), \code{"exact"} except with \code{method = "MC"} for one
#' continuous endpoint, and, for a time-to-event endpoint, except with a
#' predictive criterion and for the milestone survival with a concurrent
#' control group (where \code{"exact"} is slow and must be requested); the
#' operating characteristics of these are simulated.
#'
#' @param design A design with one continuous endpoint or a time-to-event
#'   endpoint.
#'
#' @return \code{"exact"} or \code{"simulation"}.
#' @noRd
design_approach <- function(design) {
  if (!is.null(design$approach)) {
    return(design$approach)
  }
  if (identical(design$endpoint, "tte")) {
    exact <- design$criterion$type == "posterior" &&
      !(design$control == "concurrent" &&
          identical(design$effect, "milestone"))
    return(if (exact) "exact" else "simulation")
  }
  if (identical(design$method, "MC")) "simulation" else "exact"
}
