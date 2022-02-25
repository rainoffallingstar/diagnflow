test_that("model_glmnet() works", {
  X <- matrix(c(1:50, 100:51) + 0.1*rnorm(100), nrow = 50)
  y <- rep(0, 25) %>%
    c(rep(1, 25)) %>%
    as.factor()
  mod <- model_glmnet(X, y)
  expect_equal(ifelse(mod$model(mod$object, X) > 0, 1, 0) %>%
                 as.factor(), y)
})

test_that("model_e1071() works", {
  X <- matrix(c(1:50, 100:51) + 0.1*rnorm(100), nrow = 50)
  y <- rep(0, 25) %>%
    c(rep(1, 25)) %>%
    as.factor()
  mod <- model_e1071(X, y)
  expect_equal(mod$model(mod$object, X), y)
})


test_that("model_nnet() works", {
  X <- matrix(c(1:50, 100:51) + 0.1*rnorm(100), nrow = 50)
  y <- rep(0, 25) %>%
    c(rep(1, 25)) %>%
    as.factor()
  mod <- model_nnet(X, y)
  expect_equal(mod$model(mod$object, X), y)
})
