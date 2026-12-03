test_that("binary2_uses_mc() tells which criteria need Monte Carlo draws", {
  # rule = "and": events on one endpoint
  expect_false(binary2_uses_mc(ref_design_bin2("B4")$criterion))
  # Joint rule with the Go region 1 and the NoGo region 9
  expect_true(binary2_uses_mc(ref_design_bin2("B5")$criterion))
  # Joint rule with the regions 1:3 and 7:9 (events on endpoint 1)
  expect_false(binary2_uses_mc(ref_design_bin2("B3")$criterion))
  # Predictive criterion
  expect_false(binary2_uses_mc(ref_design_bin2("B1")$criterion))
})
