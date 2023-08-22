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

fcs$mod$train$clean <- matrix(
  c(1:50, 100:51) + 0.1*stats::rnorm(100), nrow = 50)
colnames(fcs$mod$train$clean) <- c("var1", "var2")

# new_diagnFCS call

test_that("The classify, visualize_glmnet, score_cv works with simple test data", {
  set.seed(2463)
  outp <- classify(fcs = fcs,
                   directory = tempdir(),
                   id = "test", "glmnet", verbose = FALSE, cv_repeats = 5,
                   folds = 5, load = FALSE, save = FALSE)
  coefs <- glmnet::coef.glmnet(outp$mod$model$object$glmnet.fit,
                      s = outp$mod$model$object$lambda.min)
  # Expected signs of coefficients?
  expect_true(coefs["var1",] > 0 | coefs["var2",] < 0)
  # Does visualize_glment run without an error?
  expect_s3_class(visualize_glmnet(outp), "ggplot")
  # Does score_cv work as intended?
  expect_gt(mean(score_cv(outp)$auc), 0.95)
})


# TODO Test score_cv

# TODO Test visualize_cv

# TODO Test visualize_glmnet
