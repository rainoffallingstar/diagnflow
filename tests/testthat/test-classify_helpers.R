test_that("model_glmnet() works", {
  X <- matrix(c(1:50, 100:51) + 0.1*stats::rnorm(100), nrow = 50)
  y <- rep(0, 25) %>%
    c(rep(1, 25))
  mod <- model_glmnet(X, y)
  expect_equal(mod$model(mod, X), y)
})

test_that("model_e1071() works", {
  X <- matrix(c(1:50, 100:51) + 0.1*stats::rnorm(100), nrow = 50)
  y <- rep(0, 25) %>%
    c(rep(1, 25))
  mod <- model_e1071(X, y)
  expect_equal(mod$model(mod, X), y)
})


test_that("model_nnet() works", {
  X <- matrix(c(1:50, 100:51) + 0.1*stats::rnorm(100), nrow = 50)
  y <- rep(0, 25) %>%
    c(rep(1, 25))
  mod <- model_nnet(X, y)
  expect_equal(mod$model(mod, X), y)
})
