#' Computation of the operating characteristics of a design
#'
#' The approach of a design with one continuous endpoint: the value of
#' \code{approach} given to \code{\link{design_continuous}}, or, when it is
#' \code{NULL} (the default, and for designs created before version
#' 1.1.0.9000), \code{"exact"} except with \code{method = "MC"}, for which the
#' operating characteristics are simulated.
#'
#' @param design A design with one continuous endpoint.
#'
#' @return \code{"exact"} or \code{"simulation"}.
#' @noRd
design_approach <- function(design) {
  if (!is.null(design$approach)) {
    return(design$approach)
  }
  if (identical(design$method, "MC")) "simulation" else "exact"
}
