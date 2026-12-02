test_that("gauss_hermite() integrates polynomials against the normal density", {
  gh <- gauss_hermite(10L)
  expect_length(gh$z, 10L)
  expect_true(all(diff(gh$z) > 0))
  expect_equal(sum(gh$w), 1)
  expect_equal(gh$z, -rev(gh$z), tolerance = 1e-12)
  expect_lt(abs(sum(gh$w * gh$z)), 1e-12)
  # Moments of N(0, 1): E[Z^(2j)] = (2j - 1)!!, exact up to degree 2k - 1
  expect_equal(sum(gh$w * gh$z ^ 2), 1)
  expect_equal(sum(gh$w * gh$z ^ 4), 3)
  expect_equal(sum(gh$w * gh$z ^ 18), prod(seq(1, 17, by = 2)))
  # Degree 2k: the rule misses E[Z^(2k)] by k! (the squared norm of the
  # probabilists' Hermite polynomial of degree k), here 10!
  expect_equal(sum(gh$w * gh$z ^ 20),
               prod(seq(1, 19, by = 2)) - factorial(10))
  expect_identical(gauss_hermite(1L), list(z = 0, w = 1))
})
