test_that("design_approach() gives the approach of a continuous design", {
  expect_identical(design_approach(ref_design_cont("C1")), "exact")
  expect_identical(design_approach(ref_design_cont("C1", "MM")), "exact")
  expect_identical(design_approach(ref_design_cont("C1", "MC", 500L)),
                   "simulation")
  expect_identical(
    design_approach(ref_design_cont("C1", approach = "simulation")),
    "simulation"
  )
  expect_identical(
    design_approach(ref_design_cont("C7", "MC", 500L, approach = "exact")),
    "exact"
  )
  # A design without the element approach (created by an earlier version)
  old <- ref_design_cont("C1")
  old$approach <- NULL
  expect_false("approach" %in% names(old))
  expect_identical(design_approach(old), "exact")
})
