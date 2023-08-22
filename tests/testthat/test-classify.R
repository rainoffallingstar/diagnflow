# Create test data analogue to test-model_helpers.R
# TODO Also test multinomial here
# fcs <- list()
# PositiveCondition <- "DLBCL"
# fcs$metadata <- tibble::tibble(
#   Individual = 1:50 %>% as.character(),
#   Condition = rep("Other NHL", 25) %>%
#     c(rep("DLBCL", 25))
# ) %>%
#   # This should be part of new_diagnFCS()
#   dplyr::mutate(
#     Condition = factor(Condition,
#                        levels = c(
#                          unique(Condition[!Condition == PositiveCondition]),
#                          PositiveCondition
#                        ))
#   )

fcs <- new_diagnFCS(data = NULL,
                    metadata = tibble::tibble(
                      Individual = 1:50 %>% as.character(),
                      Condition = rep("Other NHL", 25) %>%
                        c(rep("DLBCL", 25))),
                    PositiveCondition = "DLBCL")

fcs$mod$train$clean <- matrix(c(
  c(rep(-1, 25), rep(1, 25)) + 0.1 * stats::rnorm(50),
  stats::rnorm(50),
  c(rep(10, 25), rep(-10, 25)) + 0.1 * stats::rnorm(50),
  stats::rnorm(50),
  c(1:25, 101:125) + 0.1 * stats::rnorm(50)
), nrow = 50)

# new_diagnFCS call

test_that("classify() works as intended with test data", {
  set.seed(2463)
  outp <- classify(fcs = fcs,
                   directory = "/g/huber/users/mammen/proj/diagnFlow/data-raw",
                   id = "test", "glmnet", verbose = FALSE, cv_repeats = 5,
                   folds = 5, load = FALSE, save = FALSE)
  glmnet::coef.glmnet(outp$mod$model$object$glmnet.fit,
                      s = outp$mod$model$object$lambda.min)
  visualize_glmnet(outp)
  expect_gt(mean(score_cv(outp)$auc), 0.95)
})
