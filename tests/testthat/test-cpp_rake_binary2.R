# References: Python_reference/ref_binary2_joint.py, part A. The raked tables
# are found there by Newton's method on the equations of the margins, not by
# iterative proportional fitting; the counts plus 0.5 r_i c_j are divided by
# (n + 0.5) before the fit, as in src/regions_binary2_post.cpp.
rake_cases <- list(
  # general table
  K1 = list(counts = c(50, 20, 5, 10, 30, 10, 5, 10, 60),
            r = c(0.3, 0.3, 0.4),
            c = c(0.35, 0.25, 0.4),
            raked = c(0.227789832357499, 0.0969395435473304, 0.0252706240951705,
                      0.0473900313769086, 0.150643052250339, 0.0519669163727524,
                      0.0248201362655923, 0.0524174042023306,
                      0.322762459532077)),
  # row without draws
  K2 = list(counts = c(0, 10, 5, 0, 20, 5, 0, 5, 55),
            r = c(0.01, 0.39, 0.6),
            c = c(0.2, 0.3, 0.5),
            raked = c(0.00261309340725291, 0.124500656982779,
                      0.0728862496099683, 0.00360705841105317,
                      0.228921521437578, 0.0674714201513693,
                      0.00377984818169392, 0.0365778215796436,
                      0.459642330238662)),
  # zero cells that the margins cannot fit without the added counts
  K3 = list(counts = c(3, 0, 0, 1, 0, 1, 2, 5, 9988),
            r = c(0.0002, 0.0003, 0.9995),
            c = c(0.0002, 0.0003, 0.9995),
            raked = c(0.000198184766254901, 3.26722259701352e-10,
                      1.81490702285169e-06, 1.08731821633789e-06,
                      8.0663604164012e-12, 0.000298912673717302,
                      7.27915528761545e-07, 0.00029999966521138,
                      0.99919927241926)),
  # one draw
  K4 = list(counts = c(0, 0, 0, 0, 1, 0, 0, 0, 0),
            r = c(0.2, 0.5, 0.3),
            c = c(0.1, 0.6, 0.3),
            raked = c(0.0311399906367062, 0.0221500234082346,
                      0.0467099859550593, 0.0754400374531753, 0.411399906367062,
                      0.113160056179763, 0.0934199719101185, 0.0664500702247037,
                      0.140129957865178)),
  # band with probability 0
  K5 = list(counts = c(0, 3, 2, 0, 4, 2, 0, 1, 8),
            r = c(0, 0.4, 0.6),
            c = c(0.25, 0.25, 0.5),
            raked = c(0, 0.15803442524555, 0.0919655747544503, 0,
                      0.173822782910522, 0.0761772170894782, 0,
                      0.0681427918439285, 0.431857208156071)),
  # probabilities that do not add up to 1
  K6 = list(counts = c(7, 3, 1, 2, 5, 2, 1, 2, 7),
            r = c(0.3000000003, 0.3, 0.4),
            c = c(0.2, 0.3, 0.4999999995),
            raked = c(0.141448772461416, 0.0442537874546094, 0.0142974401839746,
                      0.0862316521140658, 0.154418213742424, 0.0593501342935098,
                      0.0723195756345183, 0.101327998712966, 0.326352425402516))
)

test_that("cpp_rake_binary2() fits the table to the margins", {
  for (nm in names(rake_cases)) {
    cs <- rake_cases[[nm]]
    p <- cpp_rake_binary2(matrix(cs$counts, 3L), cs$r, cs$c)
    expect_equal(as.vector(p), cs$raked, tolerance = 1e-10, info = nm)
    expect_equal(rowSums(p), cs$r / sum(cs$r), tolerance = 1e-11, info = nm)
    expect_equal(colSums(p), cs$c / sum(cs$c), tolerance = 1e-11, info = nm)
  }
})

test_that("cpp_rake_binary2() handles bands without draws or probability", {
  rake <- function(cs) cpp_rake_binary2(matrix(cs$counts, 3L), cs$r, cs$c)
  # No draws in band 1 of endpoint 1: the added counts give it probability
  p2 <- rake(rake_cases$K2)
  expect_true(all(p2[1L, ] > 0))
  expect_equal(sum(p2[1L, ]), 0.01, tolerance = 1e-10)
  # Zero cells that the margins cannot fit without the added counts
  p3 <- rake(rake_cases$K3)
  expect_lt(max(abs(rowSums(p3) - rake_cases$K3$r)), 1e-12)
  expect_lt(max(abs(colSums(p3) - rake_cases$K3$c)), 1e-12)
  # A band with probability 0 gets no probability, even with draws in it
  cs <- rake_cases$K5
  cs$counts[1L] <- 2
  p5 <- rake(cs)
  expect_identical(p5[1L, ], c(0, 0, 0))
  expect_equal(colSums(p5), cs$c, tolerance = 1e-11)
})
