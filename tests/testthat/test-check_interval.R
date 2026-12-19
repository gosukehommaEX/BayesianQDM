test_that("check_interval() accepts the kinds of intervals", {
  expect_null(check_interval(NULL, 1L, "joint"))
  expect_identical(check_interval("one-sided", 1L, "joint"), "one-sided")
  expect_identical(check_interval("two-sided", 2L, "and"), "two-sided")
  expect_identical(check_interval("one-sided", 2L, "or"), "one-sided")
})

test_that("check_interval() rejects other values and the joint rule", {
  msg <- "'interval' must be NULL, \"one-sided\" or \"two-sided\"."
  expect_error(check_interval("both", 1L, "joint"), msg, fixed = TRUE)
  expect_error(check_interval(1, 1L, "joint"), msg, fixed = TRUE)
  expect_error(check_interval(NA_character_, 1L, "joint"), msg, fixed = TRUE)
  expect_error(check_interval(character(0), 1L, "joint"), msg, fixed = TRUE)
  expect_error(check_interval("two-sided", 2L, "joint"),
               "use rule = \"and\" or \"or\".", fixed = TRUE)
})
