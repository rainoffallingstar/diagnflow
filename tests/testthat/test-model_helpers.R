test_that("model_cv.glmnet() works", {
  X <- matrix(c(1:50, 100:51), nrow = 50)
  y <- rep(0, 25) %>%
    c(rep(1, 25)) %>%
    as.factor()
  lasso <- model_cv.glmnet(X, y)
  expect_true(((((lasso$model(lasso$object, X)) > 0) %>%
    ifelse(1,0)) == y) %>%
    all())
})
