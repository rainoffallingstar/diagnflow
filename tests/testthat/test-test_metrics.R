test_that("Test Metrics fulfil basic properties", {
  # To be amended, just checking for congruence seems hardly enough
  expect_equal(ecdf_test(seq(-1e4, 1e4, 0.1),
                         seq(-1e4, 1e4, 0.1),
                         "kolmsmir"), 0)
  expect_equal(ecdf_test(seq(-1e4, 1e4, 0.1),
                         seq(-1e4, 1e4, 0.1),
                         "wasserstein"), 0)
  expect_equal(ecdf_test(seq(-1e4, 1e4, 0.1),
                         seq(-1e4, 1e4, 0.1),
                         "cramervmises"), 0)
  # ToDo: Better value handling
  expect_error(ecdf_test(seq(-1e4, 1e4, 0.1),
                         seq(-1e4, 1e4, 0.1),
                         "gibberish"))

})
