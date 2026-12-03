test_that("decide_binary2() returns the region probabilities and posteriors", {
  # Python_reference/ref_binary2_qdm.py, case A1
  des <- ref_design_bin2("B1")
  res <- decide_binary2(des, data_binary2(c(2, 1, 3, 4)),
                        data_binary2(c(4, 2, 3, 1)))
  ref <- c(0.421763759173932, 0.221546787701068, 0.225275968676342,
           0.131413484448658)
  expect_equal(res$prob_regions, c(R1 = ref[1], R2 = ref[2], R3 = ref[3],
                                   R4 = ref[4]), tolerance = 1e-12)
  expect_equal(res$prob_go, ref[1], tolerance = 1e-12)
  expect_equal(res$prob_nogo, ref[4], tolerance = 1e-12)
  expect_equal(res$posterior_t,
               c("00" = 2.25, "01" = 1.25, "10" = 3.25, "11" = 4.25))
  # Marginal rule: one probability per endpoint
  res2 <- decide_binary2(ref_design_bin2("B2"), data_binary2(c(2, 1, 3, 4)),
                         data_binary2(c(4, 2, 3, 1)))
  expect_equal(res2$prob_go, c(ref[1] + ref[2], ref[1] + ref[3]),
               tolerance = 1e-12)
  expect_equal(res2$prob_nogo, c(ref[3] + ref[4], ref[2] + ref[4]),
               tolerance = 1e-12)
})

test_that("decide_binary2() uses the fixed control distribution", {
  res <- decide_binary2(ref_design_bin2("B7"), data_binary2(c(1, 0, 1, 1)),
                        NULL)
  expect_equal(res$posterior_c,
               c("00" = 2.25, "01" = 1.25, "10" = 1.25, "11" = 0.25))
  res8 <- decide_binary2(ref_design_bin2("B8"), data_binary2(c(1, 0, 1, 1)),
                         NULL)
  expect_equal(res8$posterior_c,
               c("00" = 7.25, "01" = 1.25, "10" = 1.75, "11" = 0.75))
})

test_that("decide_binary2() validates the data", {
  des <- ref_design_bin2("B1")
  expect_error(decide_binary2(des, data_binary(3, 1), NULL),
               "'data_t' must be created by data_binary2\\(\\).")
  expect_error(decide_binary2(des, data_binary2(c(1, 1, 1, 0)), NULL),
               "'data_c' must be created by data_binary2\\(\\) for a")
  expect_error(decide_binary2(ref_design_bin2("B7"),
                              data_binary2(c(1, 1, 1, 0)),
                              data_binary2(c(1, 1, 1, 0))),
               "'data_c' must be NULL for a design without a concurrent")
})

test_that("decide_binary2() handles a fixed control", {
  # Python_reference/ref_fixed_tte_qdm.py: exact predictive probabilities
  # (BF1) and 2e7 Dirichlet draws (BF2)
  res <- decide_binary2(ref_design_bin2("BF1"), data_binary2(c(1, 0, 1, 1)),
                        NULL)
  ref <- c(0.204310825893, 0.569126674107, 0.0222516741071, 0.204310825893)
  expect_equal(unname(res$prob_regions), ref, tolerance = 1e-10)
  expect_identical(res$posterior_c, c(value1 = 0.25, value2 = 0.5))
  set.seed(1)
  res2 <- decide_binary2(ref_design_bin2("BF2", nMC = 200000L),
                         data_binary2(c(2, 1, 3, 4)), NULL)
  ref2 <- c(0.396356, 0.285621, 0.052806, 0.094900, 0.114267, 0.028623,
            0.008864, 0.012153, 0.006411)
  se <- sqrt(ref2 * (1 - ref2) / 200000)
  expect_true(all(abs(res2$prob_regions - ref2) <= 4.5 * se + 2e-4))
  expect_equal(res2$prob_go, res2$prob_regions[[1]])
  expect_equal(res2$prob_nogo, res2$prob_regions[[9]])
})

test_that("decide_binary2() rakes the probabilities of the nine regions", {
  d_t <- data_binary2(c(2, 1, 3, 4))
  d_c <- data_binary2(c(4, 2, 3, 1))
  set.seed(2)
  res <- decide_binary2(ref_design_bin2("B5", nMC = 1000L), d_t, d_c)
  tab <- matrix(res$prob_regions, 3L, byrow = TRUE)
  # Endpoint 1: Beta(7.5, 3.5) - Beta(4.5, 6.5); endpoint 2: Beta(5.5, 5.5)
  # - Beta(3.5, 7.5); TV 0.15 and MAV 0.1 on both
  lo1 <- function(q) pbetadiff(q, 7.5, 3.5, 4.5, 6.5)
  lo2 <- function(q) pbetadiff(q, 5.5, 5.5, 3.5, 7.5)
  expect_equal(rowSums(tab), c(1 - lo1(0.15), lo1(0.15) - lo1(0.1), lo1(0.1)),
               tolerance = 1e-9)
  expect_equal(colSums(tab), c(1 - lo2(0.15), lo2(0.15) - lo2(0.1), lo2(0.1)),
               tolerance = 1e-9)
  expect_identical(res$prob_go, res$prob_regions[["R1"]])
  expect_identical(res$prob_nogo, res$prob_regions[["R9"]])
  # method = "MC": proportions of the draws
  set.seed(2)
  res_mc <- decide_binary2(ref_design_bin2("B5", nMC = 1000L, method = "MC"),
                           d_t, d_c)
  expect_equal(res_mc$prob_regions * 1000, round(res_mc$prob_regions * 1000),
               tolerance = 1e-12)
})
