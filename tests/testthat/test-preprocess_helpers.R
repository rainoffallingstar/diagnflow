test_that("use_binning(dims = 1) has the expected output", {
  ff <- (system.file("extdata", "0877408774.B08", package = "flowCore") %>%
           read.FCS())[1:100,]
  exprs(ff) <- matrix(rep(1:100,8), ncol = 8,
                      dimnames = list(NULL, colnames(ff)))
  expect_error(use_binning("Unvalid Argument", dims = 1))
  expect_equal(use_binning(ff, dims = 1, bins = 10) %>%
                 as.numeric(), rep(10, 80))
})

test_that("use_binning(dims = 2) has the expected output", {
  ff <- (system.file("extdata", "0877408774.B08", package = "flowCore") %>%
           read.FCS())
  tmp <- do.call(expand.grid, rep(list(1:2), ncol(ff)))
  ff <- ff[1:nrow(tmp),]
  colnames(tmp) <- colnames(ff)
  exprs(ff) <- tmp %>%
    as.matrix()
  expect_equal(use_binning(ff, dims = 2, bins = 2) %>%
                 as.numeric(), rep(bins^ncol(ff)/(dims^2),
                                    bins^dims * choose(ncol(ff), dims)))
})
