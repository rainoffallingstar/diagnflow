test_that("Test Metrics fulfil basic properties", {
  expect_equal(kolmsmir(seq(-10000, 10000, 0.1),
                        seq(-10000, 10000, 0.1)), 0)
  expect_equal(wasserstein(seq(-10000, 10000, 0.1),
                        seq(-10000, 10000, 0.1)), 0)
  expect_equal(cramervmises(seq(-10000, 10000, 0.1),
                        seq(-10000, 10000, 0.1)), 0)
})
