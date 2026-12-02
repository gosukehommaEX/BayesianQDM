test_that("oc_exact_eval() gives the probabilities for pairs of thresholds", {
  x <- oc_exact_continuous(ref_design_cont("C3", "MM"),
                           data.frame(mu_t = c(10, 20), sd_t = 20))$exact
  m <- oc_exact_eval(x, c(0.3, 0.6), c(0.3, 0.6))
  expect_identical(names(m), c("go", "nogo", "both"))
  expect_identical(dim(m$go), c(2L, 2L))
  # References: Python_reference/ref_continuous_qdm.py, section 4 (design C3
  # with method "MM"; Go criterion under mu_t = 10, NoGo criterion under
  # mu_t = 20)
  expect_abs_close(m$go[1, ], c(0.195251555187, 0.0162867375315), 1e-8)
  expect_abs_close(m$nogo[2, ], c(0.0436537914186, 0.00134979585112), 1e-8)
  # Larger thresholds are harder to meet
  expect_true(all(m$go[, 2] < m$go[, 1]))
  expect_true(all(m$nogo[, 2] < m$nogo[, 1]))
  # gamma_go + gamma_nogo = 0.6 <= 1: both criteria can be met
  expect_true(all(m$both[, 1] > 0))
  expect_true(all(m$both[, 2] == 0))
  # Each pair is computed on its own
  m1 <- oc_exact_eval(x, 0.6, 0.6)
  expect_abs_close(m1$go[, 1], m$go[, 2], 1e-14)
  expect_abs_close(m1$nogo[, 1], m$nogo[, 2], 1e-14)
})

test_that("oc_exact_eval() computes time-to-event designs", {
  sc <- data.frame(median_t = c(6, 10), median_c = 6)
  x <- oc_exact_tte(ref_design_hr("H1"), sc)$exact
  m <- oc_exact_eval(x, c(0.6, 0.5), c(0.7, 0.5))
  expect_identical(names(m), c("go", "nogo", "both"))
  expect_identical(dim(m$go), c(2L, 2L))
  # References: Python_reference/ref_hazard_ratio.py, design H1
  expect_abs_close(m$go[, 1], c(0.0516426965407, 0.631775996499), 1e-8)
  expect_abs_close(m$nogo[, 1], c(0.299591297106, 0.00667284840507), 1e-8)
  # Only the needed probabilities: the Go criterion under the first
  # scenario and the NoGo criterion under the second; the others are 0
  m2 <- oc_exact_eval(x, c(0.6, 0.5), c(0.7, 0.5), need = c(1L, 2L))
  expect_equal(m2$go[1, ], m$go[1, ], tolerance = 1e-14)
  expect_equal(m2$nogo[2, ], m$nogo[2, ], tolerance = 1e-14)
  expect_identical(m2$go[2, ], c(0, 0))
  expect_identical(m2$nogo[1, ], c(0, 0))
})

test_that("oc_exact_eval() does not depend on the random number stream", {
  x <- oc_exact_continuous(ref_design_cont("C1", "MM"), scen_cont_c)$exact
  set.seed(1)
  before <- .Random.seed
  a <- oc_exact_eval(x, 0.6, 0.7)
  expect_identical(.Random.seed, before)
  set.seed(2)
  expect_identical(oc_exact_eval(x, 0.6, 0.7), a)
})
