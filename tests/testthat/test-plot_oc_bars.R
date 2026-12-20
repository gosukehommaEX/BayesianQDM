# Scenarios on a grid of 2 x 3 effects (endpoint 1 varies fastest); the
# fourth (0.2, 0.2) is not evaluable
bars_x <- function(miss = 0) {
  eff <- expand.grid(th1 = c(0, 0.2), th2 = c(0, 0.2, 0.4))
  data.frame(pi_t1 = 0.3 + eff$th1, pi_t2 = 0.3 + eff$th2, pi_c1 = 0.3,
             pi_c2 = 0.3,
             Go = c(0.62, 0.10, 0.05, NA, 0.72, 0.2),
             Gray = c(0.30, 0.45, 0.15, NA, 0.2, 0.3),
             NoGo = c(0.08, 0.45, 0.80, NA, 0.08, 0.499),
             Miss = miss)
}
bars_cols <- decision_colors(col_go = "#658D1B", col_nogo = "#D91E49",
                             col_gray = "#939597", col_miss = "#E69F00")
# Row and column of the panel of each row of a built layer
bars_panel <- function(b, d) {
  layout <- b$layout$layout
  layout[match(d$PANEL, layout$PANEL), c("ROW", "COL")]
}

test_that("plot_oc_bars() draws one panel per scenario of two endpoints", {
  p <- plot_oc_bars(bars_x(), ref_design_bin2("B2"), bars_cols,
                    plot_style())
  expect_s3_class(p, "ggplot")
  b <- ggplot2::ggplot_build(p)
  layout <- b$layout$layout
  expect_identical(nrow(layout), 6L)
  # Endpoint 1 in the columns, endpoint 2 in the rows with the largest
  # effect at the top
  expect_identical(as.character(layout$endpoint1[layout$COL == 1L][1L]),
                   "Endpoint 1: 0.0")
  expect_identical(as.character(layout$endpoint2[layout$ROW == 1L][1L]),
                   "Endpoint 2: 0.4")
  expect_identical(as.character(layout$endpoint2[layout$ROW == 3L][1L]),
                   "Endpoint 2: 0.0")
  # Bars: Go at the top (y = 3), Gray, NoGo; none for the scenario that is
  # not evaluable
  bars <- b$data[[1]]
  expect_identical(nrow(bars), 15L)
  pos <- bars_panel(b, bars)
  # First scenario (0, 0): bottom row, first column
  first <- bars[pos$ROW == 3L & pos$COL == 1L, ]
  expect_equal(first$xmax[order(-first$y)], c(0.62, 0.30, 0.08))
  expect_identical(first$fill[order(-first$y)],
                   c("#658D1B", "#939597", "#D91E49"))
  # Last scenario (0.2, 0.4): top row, second column
  last <- bars[pos$ROW == 1L & pos$COL == 2L, ]
  expect_equal(last$xmax[order(-last$y)], c(0.2, 0.3, 0.499))
  expect_false(any(pos$ROW == 2L & pos$COL == 2L))
  # Probabilities at the ends of the bars, rounded to two decimals
  labels <- b$data[[2]]
  expect_identical(sort(labels$label),
                   sort(sprintf("%.2f", c(0.62, 0.10, 0.05, 0.72, 0.2,
                                          0.30, 0.45, 0.15, 0.2, 0.3,
                                          0.08, 0.45, 0.80, 0.08, 0.499))))
  expect_equal(sort(labels$x), sort(bars$xmax))
  # "NE" in the middle row of the panel of the fourth scenario
  ne <- b$data[[3]]
  expect_identical(ne$label, "NE")
  expect_identical(nrow(ne), 1L)
  expect_identical(unname(unlist(bars_panel(b, ne))), c(2L, 2L))
  expect_equal(as.numeric(ne$y), 2)
  expect_equal(ne$x, 0.5)
  labs <- plot_labels(p)
  expect_identical(labs$caption,
                   paste("Columns: treatment effect on endpoint 1; rows:",
                         "treatment effect on endpoint 2"))
  expect_identical(labs$x, "Probability")
  expect_identical(labs$y, "Decision")
  expect_identical(plot_scales(p)$get_scales("x")$limits, c(0, 1.35))
  expect_identical(plot_scales(p)$get_scales("fill")$guide, "none")
})

test_that("plot_oc_bars() leaves out the probabilities and adds Miss", {
  p <- plot_oc_bars(bars_x(), ref_design_bin2("B2"), bars_cols,
                    plot_style(), cell_values = FALSE)
  b <- ggplot2::ggplot_build(p)
  expect_identical(unique(b$data[[2]]$label), "")
  expect_identical(b$data[[3]]$label, "NE")
  expect_identical(plot_scales(p)$get_scales("x")$limits, c(0, 1))
  # Miss with probability 0.55 in the second scenario: a fourth bar at the
  # bottom of every panel
  p2 <- plot_oc_bars(bars_x(c(0, 0.55, 0, NA, 0, 0)),
                     ref_design_bin2("B2"), bars_cols, plot_style())
  b2 <- ggplot2::ggplot_build(p2)
  bars <- b2$data[[1]]
  expect_identical(nrow(bars), 20L)
  pos <- bars_panel(b2, bars)
  second <- bars[pos$ROW == 3L & pos$COL == 2L, ]
  expect_equal(second$xmax[order(-second$y)], c(0.10, 0.45, 0.45, 0.55))
  expect_identical(second$fill[order(-second$y)],
                   c("#658D1B", "#939597", "#D91E49", "#E69F00"))
  # Other colors and text size
  p3 <- plot_oc_bars(bars_x(), ref_design_bin2("B2"),
                     decision_colors(col_go = "black",
                                     col_nogo = "darkgreen",
                                     col_gray = "gray", col_miss = "red"),
                     plot_style(label_size = 4))
  b3 <- ggplot2::ggplot_build(p3)
  expect_identical(sort(unique(b3$data[[1]]$fill)),
                   c("black", "darkgreen", "gray"))
  expect_identical(unique(b3$data[[2]]$size), 4)
})

test_that("plot_oc_bars() uses the treatment group without a control", {
  x <- bars_x()[, c("pi_t1", "pi_t2", "Go", "Gray", "NoGo", "Miss")]
  p <- plot_oc_bars(x, ref_design_bin2("B7"), bars_cols, plot_style())
  layout <- ggplot2::ggplot_build(p)$layout$layout
  expect_identical(levels(layout$endpoint1),
                   c("Endpoint 1: 0.3", "Endpoint 1: 0.5"))
  expect_identical(levels(layout$endpoint2),
                   c("Endpoint 2: 0.7", "Endpoint 2: 0.5",
                     "Endpoint 2: 0.3"))
  expect_identical(plot_labels(p)$caption,
                   paste("Columns: treatment group, endpoint 1; rows:",
                         "treatment group, endpoint 2"))
  # The scenarios must have distinct values on the axes
  expect_error(plot_oc_bars(x[c(1, 1), ], ref_design_bin2("B7"), bars_cols,
                            plot_style()),
               "with different correlations or control")
})

test_that("plot_oc_bars() draws one panel per scenario of one endpoint", {
  x <- data.frame(pi_t = c(0.6, 0.2, 0.4), pi_c = 0.4,
                  Go = c(0.7, 0.1, 0.3), NoGo = c(0.1, 0.6, 0.3),
                  Gray = c(0.2, 0.3, 0.4), Miss = 0)
  p <- plot_oc_bars(x, ref_design("D1"), bars_cols, plot_style())
  b <- ggplot2::ggplot_build(p)
  layout <- b$layout$layout
  # Panels in increasing order of the effect, labeled by theta and the
  # effect
  expect_identical(as.character(layout$panel[order(layout$PANEL)]),
                   c("theta == \"-0.2\"", "theta == \"0.0\"",
                     "theta == \"0.2\""))
  bars <- b$data[[1]]
  expect_identical(nrow(bars), 9L)
  # The first panel is the second scenario (effect -0.2)
  first <- bars[bars$PANEL == 1L, ]
  expect_equal(first$xmax[order(-first$y)], c(0.1, 0.3, 0.6))
  expect_null(plot_labels(p)$caption)
  # Miss decisions
  x$Miss <- c(0, 0.2, 0)
  b2 <- ggplot2::ggplot_build(plot_oc_bars(x, ref_design("D1"), bars_cols,
                                           plot_style()))
  expect_identical(nrow(b2$data[[1]]), 12L)
  # Distinct values on the horizontal axis
  x2 <- data.frame(pi_t = c(0.5, 0.6), pi_c = c(0.3, 0.4), Go = 0.5,
                   NoGo = 0.2, Gray = 0.3, Miss = 0)
  expect_error(plot_oc_bars(x2, ref_design("D1"), bars_cols, plot_style()),
               "distinct values on the horizontal axis")
})

test_that("plot_oc_bars() states the control hazard of the hazard ratio", {
  des <- ref_design_hr("H2")
  x <- data.frame(median_t = c(6, 9, 12), Go = c(0.2, 0.5, 0.8),
                  NoGo = c(0.5, 0.2, 0.1), Gray = c(0.3, 0.3, 0.1),
                  Miss = 0)
  p <- plot_oc_bars(x, des, bars_cols, plot_style())
  layout <- ggplot2::ggplot_build(p)$layout$layout
  axis <- oc_axis(des, x)
  expect_identical(plot_labels(p)$caption, axis$caption)
  lev <- levels(layout$panel)
  expect_true(all(startsWith(lev, "lambda[t]/lambda[c] == ")))
  expect_identical(lev, sprintf("lambda[t]/lambda[c] == \"%s\"",
                                format(sort(axis$x), trim = TRUE)))
})

test_that("plot_oc_bars() draws percentages and vertical bars", {
  p <- plot_oc_bars(bars_x(), ref_design_bin2("B2"), bars_cols,
                    plot_style(), percent = TRUE)
  b <- ggplot2::ggplot_build(p)
  pos <- bars_panel(b, b$data[[1]])
  first <- b$data[[1]][pos$ROW == 3L & pos$COL == 1L, ]
  expect_equal(first$xmax[order(-first$y)], c(62, 30, 8))
  expect_identical(sort(b$data[[2]]$label),
                   sort(sprintf("%.1f", 100 * c(0.62, 0.10, 0.05, 0.72,
                                                0.2, 0.30, 0.45, 0.15, 0.2,
                                                0.3, 0.08, 0.45, 0.80, 0.08,
                                                0.499))))
  expect_equal(b$data[[3]]$x, 50)
  expect_identical(plot_scales(p)$get_scales("x")$limits, c(0, 135))
  expect_identical(plot_labels(p)$x, "Probability (%)")
  # Vertical bars: Go, Gray and NoGo from the left
  p2 <- plot_oc_bars(bars_x(), ref_design_bin2("B2"), bars_cols,
                     plot_style(), horizontal = FALSE)
  b2 <- ggplot2::ggplot_build(p2)
  bars <- b2$data[[1]]
  pos <- bars_panel(b2, bars)
  first <- bars[pos$ROW == 3L & pos$COL == 1L, ]
  expect_equal(first$ymax[order(first$x)], c(0.62, 0.30, 0.08))
  expect_identical(first$fill[order(first$x)],
                   c("#658D1B", "#939597", "#D91E49"))
  expect_equal(sort(b2$data[[2]]$y), sort(bars$ymax))
  ne <- b2$data[[3]]
  expect_equal(c(as.numeric(ne$x), ne$y), c(2, 0.5))
  expect_identical(plot_scales(p2)$get_scales("y")$limits, c(0, 1.15))
  labs <- plot_labels(p2)
  expect_identical(c(labs$x, labs$y), c("Decision", "Probability"))
  # Without the probabilities, the axis ends at 1 (100 for percentages)
  p3 <- plot_oc_bars(bars_x(), ref_design_bin2("B2"), bars_cols,
                     plot_style(), cell_values = FALSE, percent = TRUE,
                     horizontal = FALSE)
  expect_identical(plot_scales(p3)$get_scales("y")$limits, c(0, 100))
  # No scenario is evaluable
  x <- bars_x()
  x[, c("Go", "Gray", "NoGo", "Miss")] <- NA
  b4 <- ggplot2::ggplot_build(plot_oc_bars(x, ref_design_bin2("B2"),
                                           bars_cols, plot_style()))
  expect_identical(nrow(b4$data[[1]]), 0L)
  expect_identical(b4$data[[3]]$label, rep("NE", 6L))
})
