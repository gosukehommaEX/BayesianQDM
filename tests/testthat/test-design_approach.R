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

test_that("design_approach() gives the approach of a time-to-event design", {
  expect_identical(design_approach(ref_design_tte("T1")), "exact")
  expect_identical(design_approach(ref_design_tte("T5")), "exact")
  expect_identical(design_approach(ref_design_hr("H1")), "exact")
  expect_identical(design_approach(ref_design_hr("H1",
                                                 approach = "simulation")),
                   "simulation")
  # Milestone survival with a concurrent control group
  expect_identical(design_approach(ref_design_tte("T2")), "simulation")
  expect_identical(design_approach(ref_design_tte("T2", approach = "exact")),
                   "exact")
  # Predictive criterion
  expect_identical(design_approach(ref_design_tte("T3", nMC = 50L)),
                   "simulation")
  expect_identical(design_approach(ref_design_hr("P2", nMC = 50L)),
                   "simulation")
  # A design without the element approach (created by an earlier version)
  old <- ref_design_hr("H1")
  old$approach <- NULL
  expect_false("approach" %in% names(old))
  expect_identical(design_approach(old), "exact")
})
