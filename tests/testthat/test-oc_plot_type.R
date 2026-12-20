test_that("oc_plot_type() gives the default plots", {
  expect_identical(oc_plot_type(NULL, FALSE, 1L), "curves")
  expect_identical(oc_plot_type(NULL, FALSE, 2L), "heatmap")
  # overlay = TRUE is type = "overlay"
  expect_identical(oc_plot_type(NULL, TRUE, 2L), "overlay")
  expect_identical(oc_plot_type("overlay", TRUE, 2L), "overlay")
})

test_that("oc_plot_type() takes the types available for the endpoints", {
  for (type in c("heatmap", "overlay", "bars")) {
    expect_identical(oc_plot_type(type, FALSE, 2L), type)
  }
  for (type in c("curves", "bars")) {
    expect_identical(oc_plot_type(type, FALSE, 1L), type)
  }
})

test_that("oc_plot_type() rejects other types", {
  msg <- "'type' must be NULL or one of"
  expect_error(oc_plot_type("bar", FALSE, 2L), msg, fixed = TRUE)
  expect_error(oc_plot_type(c("bars", "heatmap"), FALSE, 2L), msg,
               fixed = TRUE)
  expect_error(oc_plot_type(NA_character_, FALSE, 2L), msg, fixed = TRUE)
  expect_error(oc_plot_type(2, FALSE, 2L), msg, fixed = TRUE)
  expect_error(oc_plot_type("bars", TRUE, 2L),
               paste("'overlay = TRUE' is the same as 'type = \"overlay\"'",
                     "and cannot be combined with 'type = \"bars\"'."),
               fixed = TRUE)
  expect_error(oc_plot_type("curves", FALSE, 2L),
               "'type = \"curves\"' is available only for one endpoint",
               fixed = TRUE)
  expect_error(oc_plot_type("heatmap", FALSE, 1L),
               "'type = \"heatmap\"' is available only for two endpoints",
               fixed = TRUE)
  expect_error(oc_plot_type(NULL, TRUE, 1L),
               paste("'type = \"overlay\"' and 'overlay = TRUE' are",
                     "available only for two endpoints"), fixed = TRUE)
})
