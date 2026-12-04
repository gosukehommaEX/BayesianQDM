test_that("design_approach() gives the approach of a continuous design", {
  vague <- prior_vague()
  # The default is the simulation of version 1.1.0
  expect_identical(
    design_approach(design_continuous(12, 12, vague, vague, crit_cont())),
    "simulation"
  )
  expect_identical(
    design_approach(ref_design_cont("C1", approach = "simulation")),
    "simulation"
  )
  expect_identical(
    design_approach(ref_design_cont("C1", "MM", approach = "exact")),
    "exact"
  )
  expect_identical(
    design_approach(ref_design_cont("C7", "MC", 500L, approach = "exact")),
    "exact"
  )
  # A design without the element approach (created by version 1.1.0)
  old <- ref_design_cont("C1", approach = "exact")
  old$approach <- NULL
  expect_false("approach" %in% names(old))
  expect_identical(design_approach(old), "simulation")
})

test_that("design_approach() gives the approach of a time-to-event design", {
  # The default is the simulation of version 1.1.0
  expect_identical(
    design_approach(design_tte(30, 0, prior_gamma(0.1, 1),
                               criterion = crit_tte(), milestone = 3,
                               conduct = conduct_complete, fixed_c = 0.72)),
    "simulation"
  )
  expect_identical(design_approach(ref_design_hr("H1", approach = "exact")),
                   "exact")
  expect_identical(design_approach(ref_design_hr("H1",
                                                 approach = "simulation")),
                   "simulation")
  expect_identical(design_approach(ref_design_tte("T2", approach = "exact")),
                   "exact")
  expect_identical(design_approach(ref_design_tte("T3", nMC = 50L)),
                   "simulation")
  # A design without the element approach (created by version 1.1.0)
  old <- ref_design_hr("H1", approach = "exact")
  old$approach <- NULL
  expect_false("approach" %in% names(old))
  expect_identical(design_approach(old), "simulation")
})

test_that("the reference designs keep the approach of the tests", {
  # Without 'approach', the helpers compute without simulation wherever
  # the computation exists (see helper-designs-continuous.R and
  # helper-designs-tte.R)
  expect_identical(design_approach(ref_design_cont("C1")), "exact")
  expect_identical(design_approach(ref_design_cont("C1", "MC", 500L)),
                   "simulation")
  expect_identical(design_approach(ref_design_tte("T1")), "exact")
  expect_identical(design_approach(ref_design_hr("H1")), "exact")
  expect_identical(design_approach(ref_design_tte("T2")), "simulation")
  expect_identical(design_approach(ref_design_hr("P2", nMC = 50L)),
                   "simulation")
  expect_identical(design_approach(ref_design_exact_tte("R1")), "exact")
  expect_identical(design_approach(ref_design_exact_tte("R7")), "simulation")
})

test_that("design_approach() gives the approach of two continuous endpoints", {
  expect_identical(design_approach(ref_design_cont2("K1")), "simulation")
  expect_identical(design_approach(cv_design_cont2("K1")), "control_variate")
  old <- ref_design_cont2("K1")
  old$approach <- NULL
  expect_identical(design_approach(old), "simulation")
})
