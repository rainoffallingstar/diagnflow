
test_that("Correct test metrics produced for vectors of the same length", {
  expect_equal(ecdf_test(1:10,
                         110:120,
                         "kolmsmir"),
               stats::ks.test(1:10,
                              110:120,
                              alternative = "greater",
                              exact = FALSE)$statistic)
  expect_equal(max(abs(
    cumsum(110:120)/sum(110:120) -
      cumsum(10:20)/sum(10:20)
    )),
    max(abs(
      cumsum(ifelse(order(c(110:120, 10:20)) <= length(110:120),
             1/length(110:120),
             -1/length(10:20)))
      ))
})

test_that("Good Value Handling", {
  expect_error(ecdf_test(seq(-1e4, 1e4, 0.1),
                         seq(-1e4, 1e4, 0.1),
                         "gibberish"),
               "Method gibberish not known")

})
