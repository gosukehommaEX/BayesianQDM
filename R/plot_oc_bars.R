#' Bar charts of operating characteristics
#'
#' Draws one panel per scenario with a bar for the probability of each
#' decision: Go, Gray and NoGo, and Miss after them if it has positive
#' probability, from the top for horizontal bars and from the left for
#' vertical bars. For two endpoints, the panels are placed on the grid of
#' \code{oc_two_grid()}, with endpoint 1 in the columns and endpoint 2 in
#' the rows (the largest value at the top, as on the vertical axis of the
#' heat maps). For one endpoint, the panels are placed in increasing order
#' of the value on the horizontal axis of the curves (\code{oc_axis()}) and
#' labeled by that value. The probabilities are written at the ends of the
#' bars if \code{cell_values} is \code{TRUE}, with two decimals, or as
#' percentages with one decimal if \code{percent} is \code{TRUE}; scenarios
#' that are not evaluable have no bars and are marked "NE".
#'
#' @param x An object of class \code{"qdm_oc"}.
#' @param design The design of \code{x}.
#' @param cols Colors of the decisions, named by decision.
#' @param style Result of \code{plot_style()}.
#' @param cell_values Logical; write the probabilities at the ends of the
#'   bars.
#' @param percent Logical; draw the probabilities as percentages (from 0 to
#'   100).
#' @param horizontal Logical; horizontal bars (\code{TRUE}) or vertical bars
#'   (\code{FALSE}).
#'
#' @return A \code{ggplot} object.
#' @noRd
plot_oc_bars <- function(x, design, cols, style, cell_values = TRUE,
                         percent = FALSE, horizontal = TRUE) {
  # Labels of the panels, with more digits if 7 significant digits do not
  # distinguish the values (equal labels would merge the panels)
  value_labels <- function(lev) {
    lab <- format(lev, trim = TRUE)
    if (anyDuplicated(lab) > 0L) {
      lab <- format(lev, trim = TRUE, digits = 15L)
    }
    lab
  }
  if (design$criterion$n_endpoints == 2L) {
    grid <- oc_two_grid(x, design)
    decisions <- intersect(c("Go", "Gray", "NoGo", "Miss"), grid$decisions)
    lab1 <- paste("Endpoint 1:", levels(grid$x))
    lab2 <- paste("Endpoint 2:", levels(grid$y))
    panels <- data.frame(
      endpoint1 = factor(lab1[as.integer(grid$x)], levels = lab1),
      endpoint2 = factor(lab2[as.integer(grid$y)], levels = rev(lab2))
    )
    facet <- ggplot2::facet_grid(rows = ggplot2::vars(.data$endpoint2),
                                 cols = ggplot2::vars(.data$endpoint1))
    caption <- sprintf("Columns: %s; rows: %s", tolower(grid$labs[1L]),
                       tolower(grid$labs[2L]))
  } else {
    axis <- oc_axis(design, x)
    value <- round(axis$x, 10)
    if (anyDuplicated(value) > 0L) {
      stop(paste("The scenarios must have distinct values on the horizontal",
                 "axis; plot scenarios with the same value separately."),
           call. = FALSE)
    }
    decisions <- c("Go", "Gray", "NoGo", "Miss")
    if (all(x$Miss <= 0, na.rm = TRUE)) {
      decisions <- decisions[1:3]
    }
    # The panels are labeled by the symbol of the horizontal axis of the
    # curves (the left side of its definition, if any) and the value
    symbol <- axis$xlab[[1L]]
    if (is.call(symbol) && identical(symbol[[1L]], as.name("=="))) {
      symbol <- symbol[[2L]]
    }
    lev <- sort(unique(value))
    lab <- sprintf("%s == \"%s\"", paste(deparse(symbol), collapse = ""),
                   value_labels(lev))
    panels <- data.frame(panel = factor(lab[match(value, lev)], levels = lab))
    facet <- ggplot2::facet_wrap(ggplot2::vars(.data$panel),
                                 labeller = ggplot2::label_parsed)
    # The axis of the hazard ratio without a concurrent control group is
    # relative to the control hazard stated in the caption
    caption <- if (identical(design$effect, "hazard_ratio")) {
      axis$caption
    } else {
      NULL
    }
  }
  n <- nrow(x)
  k <- if (percent) 100 else 1
  long <- cbind(
    panels[rep(seq_len(n), length(decisions)), , drop = FALSE],
    data.frame(
      decision = factor(rep(decisions, each = n), levels = decisions),
      value = k * unlist(lapply(decisions, function(d) x[[d]]),
                         use.names = FALSE)
    )
  )
  bars <- long[!is.na(long$value), , drop = FALSE]
  bars$label <- if (cell_values) {
    sprintf(if (percent) "%.1f" else "%.2f", bars$value)
  } else {
    rep("", nrow(bars))
  }
  # One "NE" per scenario that is not evaluable, in the middle of the panel
  ne <- long[is.na(long$value) & long$decision == "Gray", , drop = FALSE]
  ne$value <- rep(0.5 * k, nrow(ne))
  # Room for the probabilities written at the ends of the bars
  room <- if (!cell_values) 1 else if (horizontal) 1.35 else 1.15
  value_scale <- list(limits = c(0, room * k), breaks = k * c(0, 0.5, 1),
                      labels = if (percent) {
                        c("0", "50", "100")
                      } else {
                        c("0", "0.5", "1")
                      })
  value_title <- if (percent) "Probability (%)" else "Probability"
  if (horizontal) {
    p <- ggplot2::ggplot(bars, ggplot2::aes(x = .data$value,
                                            y = .data$decision)) +
      ggplot2::geom_col(ggplot2::aes(fill = .data$decision), width = 0.7) +
      ggplot2::geom_text(ggplot2::aes(label = .data$label), hjust = -0.15,
                         size = style$label_size) +
      ggplot2::scale_y_discrete(limits = rev(decisions)) +
      do.call(ggplot2::scale_x_continuous, value_scale) +
      ggplot2::labs(x = value_title, y = "Decision", caption = caption)
    no_grid <- ggplot2::theme(
      panel.grid.major.y = ggplot2::element_blank()
    )
  } else {
    p <- ggplot2::ggplot(bars, ggplot2::aes(x = .data$decision,
                                            y = .data$value)) +
      ggplot2::geom_col(ggplot2::aes(fill = .data$decision), width = 0.7) +
      ggplot2::geom_text(ggplot2::aes(label = .data$label), vjust = -0.4,
                         size = style$label_size) +
      ggplot2::scale_x_discrete(limits = decisions) +
      do.call(ggplot2::scale_y_continuous, value_scale) +
      ggplot2::labs(x = "Decision", y = value_title, caption = caption)
    no_grid <- ggplot2::theme(
      panel.grid.major.x = ggplot2::element_blank()
    )
  }
  if (nrow(ne) > 0L) {
    p <- p + ggplot2::geom_text(data = ne, label = "NE",
                                size = style$label_size)
  }
  p +
    facet +
    ggplot2::scale_fill_manual(values = cols[decisions], guide = "none") +
    style$theme +
    ggplot2::theme(panel.grid.minor = ggplot2::element_blank()) +
    no_grid
}
