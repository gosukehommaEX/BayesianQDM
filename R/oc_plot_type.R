#' Type of a plot of operating characteristics
#'
#' Resolves the arguments \code{type} and \code{overlay} of
#' \code{plot.qdm_oc()}. \code{type = NULL} gives the curves for one
#' endpoint and the heat maps per decision for two endpoints;
#' \code{overlay = TRUE} (the argument of version 1.0.0) is the same as
#' \code{type = "overlay"}.
#'
#' @param type \code{NULL} or one of \code{"curves"}, \code{"heatmap"},
#'   \code{"overlay"} and \code{"bars"}.
#' @param overlay \code{TRUE} or \code{FALSE} (already checked).
#' @param n_endpoints Number of endpoints of the design, 1 or 2.
#'
#' @return The type of the plot: \code{"curves"}, \code{"heatmap"},
#'   \code{"overlay"} or \code{"bars"}.
#' @noRd
oc_plot_type <- function(type, overlay, n_endpoints) {
  types <- c("curves", "heatmap", "overlay", "bars")
  if (!is.null(type) &&
      (!is.character(type) || length(type) != 1L || is.na(type) ||
       !(type %in% types))) {
    stop(paste0("'type' must be NULL or one of \"curves\", \"heatmap\", ",
                "\"overlay\" and \"bars\"."), call. = FALSE)
  }
  if (overlay) {
    if (!is.null(type) && type != "overlay") {
      stop(sprintf(paste0("'overlay = TRUE' is the same as ",
                          "'type = \"overlay\"' and cannot be combined ",
                          "with 'type = \"%s\"'."), type), call. = FALSE)
    }
    type <- "overlay"
  }
  if (is.null(type)) {
    return(if (n_endpoints == 2L) "heatmap" else "curves")
  }
  if (n_endpoints == 2L && type == "curves") {
    stop(paste0("'type = \"curves\"' is available only for one endpoint; ",
                "use \"heatmap\", \"overlay\" or \"bars\" for two ",
                "endpoints."), call. = FALSE)
  }
  if (n_endpoints == 1L && type %in% c("heatmap", "overlay")) {
    what <- if (type == "overlay") {
      "'type = \"overlay\"' and 'overlay = TRUE' are"
    } else {
      "'type = \"heatmap\"' is"
    }
    stop(paste(what, "available only for two endpoints; use \"curves\" or",
               "\"bars\" for one endpoint."), call. = FALSE)
  }
  type
}
