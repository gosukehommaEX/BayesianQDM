test_that("qdm_computation() sets the computation of the probabilities", {
  spec <- qdm_endpoint("continuous") |>
    qdm_computation(method = "MC", nMC = 500L)
  expect_identical(spec$args[["method"]], "MC")
  expect_identical(spec$args[["nMC"]], 500L)
  spec2 <- qdm_endpoint("binary2") |>
    qdm_computation(nMC = 1000L, enumerate = FALSE)
  expect_identical(spec2$args[["nMC"]], 1000L)
  expect_identical(spec2$args[["enumerate"]], FALSE)
  # The predictive probabilities of a time-to-event endpoint
  des <- design_spec(ref_design_tte("T3")) |>
    qdm_computation(method = "NI") |>
    qdm_build()
  expect_identical(des, ref_design_tte("T3", method = "NI"))
})

test_that("qdm_computation() replaces the arguments that it set before", {
  spec <- qdm_endpoint("continuous") |>
    qdm_computation(method = "MC", nMC = 500L) |>
    qdm_computation(method = "MM")
  expect_identical(names(spec$args), "method")
  expect_identical(spec$args[["method"]], "MM")
})

test_that("qdm_computation() rejects arguments that the endpoint does not use", {
  expect_error(qdm_endpoint("binary") |> qdm_computation(method = "MC"),
               paste("qdm_computation() cannot set 'method', which",
                     "design_binary() does not have."),
               fixed = TRUE)
  expect_error(qdm_endpoint("tte") |>
                 qdm_computation(method = "MC", enumerate = TRUE),
               paste("qdm_computation() cannot set 'enumerate', which",
                     "design_tte() does not have."),
               fixed = TRUE)
  expect_error(qdm_endpoint("continuous2") |>
                 qdm_computation(enumerate = TRUE),
               "which design_continuous2() does not have.", fixed = TRUE)
})

test_that("qdm_computation() sets the approach of a time-to-event design", {
  des <- ref_design_tte("T1", approach = "simulation") |>
    qdm_computation(approach = "exact") |>
    qdm_build()
  expect_identical(des, ref_design_tte("T1", approach = "exact"))
  expect_identical(design_approach(des), "exact")
  for (style in c("pipe", "design")) {
    code <- show_code(des, style = style, name = NULL)
    expect_match(paste(code, collapse = "\n"), "approach = \"exact\"",
                 fixed = TRUE)
    expect_identical(eval(parse(text = code)), des)
  }
})

test_that("qdm_computation() changes the computation of a design", {
  # The approach returns to its default with the other arguments
  expect_identical(
    ref_design_cont("C1") |> qdm_computation(method = "MM") |> qdm_build(),
    ref_design_cont("C1", method = "MM", approach = "simulation")
  )
})

test_that("qdm_computation() sets the approach of a continuous design", {
  spec <- qdm_endpoint("continuous") |>
    qdm_computation(approach = "exact")
  expect_identical(spec$args[["approach"]], "exact")
  des <- ref_design_cont("C1", approach = "simulation") |>
    qdm_computation(approach = "exact") |>
    qdm_build()
  expect_identical(des, ref_design_cont("C1", approach = "exact"))
  # Setting the method alone returns the approach to the default
  des2 <- des |> qdm_computation(method = "MM") |> qdm_build()
  expect_identical(des2$approach, "simulation")
  expect_identical(design_approach(des2), "simulation")
  expect_error(qdm_endpoint("binary2") |>
                 qdm_computation(approach = "exact"),
               paste("qdm_computation() cannot set 'approach', which",
                     "design_binary2() does not have."),
               fixed = TRUE)
})

test_that("qdm_computation() sets the method of two binary endpoints", {
  des <- ref_design_bin2("B5", method = "MC") |>
    qdm_computation(method = "raking", nMC = 20000L) |>
    qdm_build()
  expect_identical(des, ref_design_bin2("B5", method = "raking"))
  for (style in c("pipe", "design")) {
    code <- show_code(des, style = style, name = NULL)
    expect_match(paste(code, collapse = "\n"), "method = \"raking\"",
                 fixed = TRUE)
    expect_identical(eval(parse(text = code)), des)
  }
  # The default method ("MC") is not written
  expect_false(grepl("method", paste(show_code(ref_design_bin2("B5",
                                                             method = "MC"),
                                               name = NULL),
                                     collapse = "\n")))
})

test_that("qdm_computation() sets the approach of two continuous endpoints", {
  des <- ref_design_cont2("K2") |>
    qdm_computation(approach = "control_variate") |>
    qdm_build()
  expect_identical(design_approach(des), "control_variate")
  for (style in c("pipe", "design")) {
    code <- show_code(des, style = style, name = NULL)
    expect_match(paste(code, collapse = "\n"),
                 "approach = \"control_variate\"", fixed = TRUE)
    expect_identical(eval(parse(text = code)), des)
  }
  # The default approach is not written
  expect_false(grepl("approach", paste(show_code(ref_design_cont2("K2"),
                                                 name = NULL),
                                       collapse = "\n")))
})
