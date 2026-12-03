test_that("marginal_event() recognizes the events on one endpoint", {
  expect_identical(marginal_event(1:3), c(endpoint = 1L, category = 1L))
  expect_identical(marginal_event(c(9L, 7L, 8L)),
                   c(endpoint = 1L, category = 3L))
  expect_identical(marginal_event(c(2, 5, 8)),
                   c(endpoint = 2L, category = 2L))
  expect_identical(marginal_event(c(3L, 6L, 9L, 9L)),
                   c(endpoint = 2L, category = 3L))
  expect_null(marginal_event(1:2))
  expect_null(marginal_event(1L))
  expect_null(marginal_event(c(1L, 5L, 9L)))
  expect_null(marginal_event(1:9))
})
