#' Set the computation of the probabilities of a design specification
#'
#' Sets the arguments of the \code{design_*()} function that choose how the
#' probabilities of the regions are computed. Each endpoint has only some of
#' them: \code{method} for one or two continuous endpoints, two binary
#' endpoints and a time-to-event endpoint, \code{nMC} for
#' one continuous endpoint, two binary endpoints, two continuous endpoints and
#' a time-to-event endpoint, \code{enumerate} for two binary endpoints, and
#' \code{approach} for one continuous endpoint, two continuous endpoints and
#' a time-to-event endpoint.
#' An argument that the \code{design_*()} function of the endpoint does not
#' have is an error. The values are checked when the design is built, by the
#' \code{design_*()} function. All the arguments of the step are set together:
#' an argument that is not given returns to the default, so
#' \code{qdm_computation(x, nMC = 5000)} also returns \code{method} to its
#' default.
#'
#' @param x A design specification started by \code{\link{qdm_endpoint}},
#'   or a design, which is converted to the specification that builds it.
#' @param method Method of computation of the probabilities:
#'   \code{"NI"}, \code{"MM"} or \code{"MC"} for one continuous endpoint
#'   (see \code{\link{design_continuous}}), \code{"MM"} or \code{"MC"} for
#'   two continuous endpoints (see \code{\link{design_continuous2}}),
#'   \code{"MC"} or \code{"raking"} for two binary endpoints (see
#'   \code{\link{design_binary2}}), \code{"MC"} or \code{"NI"} for the
#'   predictive probabilities of a time-to-event endpoint (see
#'   \code{\link{design_tte}}), or \code{NULL} for the default.
#' @param nMC Number of Monte Carlo draws or simulated future studies, or
#'   \code{NULL} for the default.
#' @param enumerate For two binary endpoints, whether the operating
#'   characteristics enumerate all outcomes (see
#'   \code{\link{design_binary2}}), or \code{NULL} for the default.
#' @param approach For one continuous endpoint and a time-to-event
#'   endpoint, \code{"simulation"} to simulate the operating
#'   characteristics or \code{"exact"} to compute them without simulation
#'   (see \code{\link{design_continuous}} and \code{\link{design_tte}});
#'   for two continuous endpoints, \code{"simulation"} or
#'   \code{"control_variate"} to simulate them with a control variate
#'   (see \code{\link{design_continuous2}}); or \code{NULL} for the
#'   default (\code{"simulation"}).
#'
#' @return A design specification: \code{x}, or the specification of the
#'   design \code{x}, with the arguments set.
#'
#' @family design steps
#' @examples
#' qdm_endpoint("continuous") |>
#'   qdm_computation(method = "MM")
#'
#' # Operating characteristics computed without simulation
#' qdm_endpoint("continuous") |>
#'   qdm_computation(approach = "exact")
#' @export
qdm_computation <- function(x, method = NULL, nMC = NULL, enumerate = NULL,
                            approach = NULL) {
  spec_set(x, list(method = method, nMC = nMC, enumerate = enumerate,
                   approach = approach),
           "qdm_computation")
}
