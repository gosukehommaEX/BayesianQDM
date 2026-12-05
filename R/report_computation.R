#' Computation section of a report
#'
#' @param design A design.
#'
#' @return A list of blocks: the method of computation of the probabilities;
#'   for one continuous endpoint, and for two continuous endpoints with the
#'   control variate, the computation of the operating characteristics;
#'   and, for a time-to-event endpoint, the computation of
#'   the operating characteristics, the conduct of the study and of the
#'   future study.
#' @noRd
report_computation <- function(design) {
  crit <- design$criterion
  fixed <- design$control == "fixed"
  posterior <- crit$type == "posterior"
  mc <- if (identical(design$method, "raking")) "raking" else "MC"
  how <- switch(
    design$endpoint,
    binary = if (fixed) {
      "exact computation (fixed control)"
    } else if (posterior) {
      "numerical integration"
    } else {
      "exact summation"
    },
    continuous = method_label(design$method, design$nMC, fixed),
    continuous2 = method_label(design$method, design$nMC, fixed),
    binary2 = if (binary2_uses_mc(crit, design$method)) {
      method_label(mc, design$nMC)
    } else if (posterior) {
      "numerical integration, one endpoint at a time"
    } else {
      "exact computation"
    },
    tte = tte_method_label(design)
  )
  out <- list(report_block("heading",
                           text = "Computation of the probabilities"),
              report_block("par", text = sprintf(
                "The probabilities of the decision criteria are computed by %s.",
                how
              )))
  if (design$endpoint == "continuous") {
    oc_text <- if (design_approach(design) == "exact") {
      paste("The operating characteristics are computed without",
            "simulation, by numerical integration over the distributions",
            "of the sample means and standard deviations.")
    } else {
      paste("The operating characteristics are computed by simulating",
            "the sample means and standard deviations of the studies.")
    }
    out <- c(out, list(report_block("par", text = oc_text)))
  }
  if (design$endpoint == "continuous2" &&
      design_approach(design) == "control_variate") {
    out <- c(out, list(report_block("par", text = paste(
      "The operating characteristics are computed by simulating the",
      "sample means and the sums of squares and cross-products of the",
      "studies, with a control variate: the decisions made with the",
      "posterior scale matrices fixed at their expected values, whose",
      "probabilities are computed without simulation."
    ))))
  }
  if (design$endpoint == "tte" && !is.null(design$conduct)) {
    oc_text <- if (design_approach(design) == "exact") {
      paste("The operating characteristics are computed without",
            "simulation, by numerical integration over the distributions",
            "of the numbers of events and the total observed times, for",
            "the conduct of the study:")
    } else {
      paste("The operating characteristics are computed by simulating the",
            "conduct of the study:")
    }
    out <- c(out, list(
      report_block("par", text = oc_text),
      report_block("list", items = report_conduct(design$conduct))
    ))
  }
  if (design$endpoint == "tte" && !posterior) {
    future <- if (identical(design$method, "NI")) {
      paste("The outcomes of the future studies are integrated over without",
            "simulation, for future studies conducted with:")
    } else {
      "The future studies are simulated with:"
    }
    out <- c(out, list(
      report_block("par", text = future),
      report_block("list", items = report_conduct(design$conduct_future))
    ))
  }
  out
}
