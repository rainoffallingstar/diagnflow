test_that("use_binning() has the expected output", {
  ff <- system.file("extdata", "0877408774.B08", package = "flowCore") %>%
    read.FCS()
  expect_error(use_binning("Unvalid Argument", dims = 1))
  expect_snapshot(use_binning(ff, dims = 1))
  expect_snapshot(use_binning(ff, dims = 2))
})
