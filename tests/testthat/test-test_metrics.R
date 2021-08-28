
test_that("Produced Test Metrics correspond to the implementation in the stats package", {
  x <- rnorm(1000)
  y <- rnorm(1500)
  expect_equal(
    as.numeric(ecdf_test(x, y, "kolmsmir")),
    as.numeric(stats::ks.test(x, y,
                              alternative = "greater",
                              exact = FALSE)$statistic))
})

test_that("Adequate response to unknown method", {
  expect_error(ecdf_test(seq(-1e4, 1e4, 0.1),
                         seq(-1e4, 1e4, 0.1),
                         "gibberish"),
               "Method gibberish not known")

})
