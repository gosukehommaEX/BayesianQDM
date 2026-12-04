#' Format a design
#'
#' @param x An object of class \code{"qdm_design"}.
#' @param digits Number of significant digits for numeric values.
#' @param ... Not used.
#'
#' @return A character vector with one element per line of the description.
#'
#' @examples
#' des <- design_binary(
#'   n_t = 12, n_c = 12,
#'   prior_t = prior_beta(0.5, 0.5), prior_c = prior_beta(0.5, 0.5),
#'   criterion = criterion_posterior(theta_tv = 0.2, theta_mav = 0.1,
#'                                   gamma_go = 0.5, gamma_nogo = 0.8)
#' )
#' format(des)
#' @export
format.qdm_design <- function(x, digits = 4L, ...) {
  endpoint <- switch(x$endpoint,
                     binary = "one binary endpoint",
                     continuous = "one continuous endpoint",
                     binary2 = "two binary endpoints",
                     continuous2 = "two continuous endpoints",
                     tte = if (identical(x$effect, "hazard_ratio")) {
                       "one time-to-event endpoint (hazard ratio)"
                     } else {
                       sprintf(paste("one time-to-event endpoint",
                                     "(milestone survival at t = %s)"),
                               format_num(x$milestone, digits))
                     },
                     stop("Unknown design.", call. = FALSE))
  fixed_value <- if (length(x$fixed_c) == 1L) {
    format_num(x$fixed_c, digits)
  } else {
    sprintf("(%s)", format_num(x$fixed_c, digits))
  }
  fixed_label <- if (identical(x$effect, "hazard_ratio")) {
    "fixed median survival time"
  } else {
    "fixed value"
  }
  control <- switch(x$control,
                    concurrent = sprintf("concurrent, n = %d", x$n_c),
                    external = "external data only",
                    hypothetical = "hypothetical",
                    fixed = paste(fixed_label, fixed_value))
  out <- c(sprintf("Design: %s", endpoint),
           sprintf("  Treatment: n = %d, prior %s", x$n_t,
                   format(x$prior_t, digits = digits)))
  if (!is.null(x$external_t)) {
    out <- c(out, sprintf("    External data: %s",
                          format(x$external_t, digits = digits)))
  }
  out <- c(out, if (is.null(x$prior_c)) {
    sprintf("  Control: %s", control)
  } else {
    sprintf("  Control: %s, prior %s", control,
            format(x$prior_c, digits = digits))
  })
  if (!is.null(x$external_c)) {
    out <- c(out, sprintf("    External data: %s",
                          format(x$external_c, digits = digits)))
  }
  if (!is.null(x$hypothetical_c)) {
    out <- c(out, sprintf("    Hypothetical control: %s",
                          format(x$hypothetical_c, digits = digits)))
  }
  out <- c(out, format(x$criterion, digits = digits))
  fixed <- x$control == "fixed"
  if (x$endpoint %in% c("continuous", "continuous2")) {
    out <- c(out, sprintf("Probabilities: %s",
                          method_label(x$method, x$nMC, fixed)))
  }
  if (x$endpoint == "continuous2" &&
      design_approach(x) == "control_variate") {
    out <- c(out, paste("Operating characteristics: simulation with a",
                        "control variate"))
  }
  if (x$endpoint == "continuous") {
    out <- c(out, sprintf("Operating characteristics: %s",
                          if (design_approach(x) == "exact") {
                            paste("numerical integration over the sample",
                                  "means and standard deviations")
                          } else {
                            "simulation"
                          }))
  }
  if (x$endpoint == "binary2") {
    mc <- if (identical(x$method, "raking")) "raking" else "MC"
    out <- c(out,
             sprintf("Probabilities: %s",
                     if (binary2_uses_mc(x$criterion, x$method)) {
                       method_label(mc, x$nMC)
                     } else if (x$criterion$type == "posterior") {
                       "numerical integration, one endpoint at a time"
                     } else {
                       "exact computation"
                     }),
             sprintf("Operating characteristics: %s",
                     if (x$enumerate) "enumeration of all outcomes" else
                       "simulation"))
  }
  if (x$endpoint == "tte") {
    out <- c(out, sprintf("Probabilities: %s", tte_method_label(x)))
    if (!is.null(x$conduct)) {
      out <- c(out, sprintf("Operating characteristics: %s",
                            if (design_approach(x) == "exact") {
                              paste("numerical integration over the numbers",
                                    "of events and the total observed",
                                    "times")
                            } else {
                              "simulation"
                            }),
               "Conduct of the study (operating characteristics):",
               paste0("  ", format(x$conduct, digits = digits)))
    }
    if (x$criterion$type == "predictive") {
      out <- c(out, "Conduct of the future study:",
               paste0("  ", format(x$conduct_future, digits = digits)))
    }
  }
  out
}
