test_that("cv_differences() subtracts the decisions of the control variate", {
  # Two studies (rows) and two scenarios (columns); thresholds 0.5 and 0.3
  s <- list(p_go = matrix(c(0.7, 0.2, 0.6, 0.1), 2L),
            p_nogo = matrix(c(0.1, 0.5, 0.4, 0.2), 2L),
            cv = list(p_go = matrix(c(0.65, 0.3, 0.4, 0.55), 2L),
                      p_nogo = matrix(c(0.2, 0.45, 0.35, 0.1), 2L)))
  # Studies: Go, NoGo, Miss, Gray; control variate: Go, NoGo, NoGo, Go
  d <- cv_differences(s, 0.5, 0.3, "joint")
  expect_identical(names(d), c("Go", "NoGo", "Gray", "Miss"))
  expect_equal(d$Go, matrix(c(0, 0, 0, -1), 2L))
  expect_equal(d$NoGo, matrix(c(0, 0, -1, 0), 2L))
  expect_equal(d$Gray, matrix(c(0, 0, 0, 1), 2L))
  expect_equal(d$Miss, matrix(c(0, 0, 1, 0), 2L))
  expect_equal(d$Go + d$NoGo + d$Gray + d$Miss, matrix(0, 2L, 2L))
})

test_that("cv_differences() handles marginal rules", {
  m <- function(x) matrix(x, 1L)
  s <- list(p_go = list(m(0.7), m(0.4)), p_nogo = list(m(0.1), m(0.2)),
            cv = list(p_go = list(m(0.7), m(0.6)),
                      p_nogo = list(m(0.1), m(0.2))))
  # "and": the study is Gray and the control variate Go
  d <- cv_differences(s, c(0.5, 0.5), c(0.5, 0.5), "and")
  expect_equal(c(d$Go, d$NoGo, d$Gray, d$Miss), c(-1, 0, 1, 0))
  # "or": both are Go
  d <- cv_differences(s, c(0.5, 0.5), c(0.5, 0.5), "or")
  expect_equal(c(d$Go, d$NoGo, d$Gray, d$Miss), c(0, 0, 0, 0))
})
