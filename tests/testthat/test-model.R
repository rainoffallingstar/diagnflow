# Create test data analogue to test-model_helpers.R
fcs <- list()
fcs$mod$train$clean <- matrix(c(1:50, 100:51) + 0.1*rnorm(100), nrow = 50)
fcs$metadata <- tibble::tibble(
  facsid = 1:50 %>% as.character(),
  dlbclYN = rep(0, 25) %>%
    c(rep(1, 25)) %>%
    as.numeric())

test_that("model() works as intended with test data", {
  future::plan(
    strategy = "multicore",
    workers = 10
  )
  outp <- model(fcs = fcs,
                directory = "/g/huber/users/mammen/proj/diagnFlow/data-raw",
                id = "test", "glmnet", verbose = FALSE, cv_repeats = 10)
  expect_gt(mean(score_cv(outp)$auc), 0.95)
})
