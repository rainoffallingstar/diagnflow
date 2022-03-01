# fcs <- readRDS(
#   "/g/huber/users/mammen/proj/diagnFlow/data-raw/diagnFCS_dlbclYN.RDS"
# )
# fcs <- preprocess(fcs = fcs,
#                   directory = "/g/huber/users/mammen/proj/diagnFlow/data-raw",
#                  id = "test", "comp", verbose = TRUE)
# fcs <- generate_mat(fcs = fcs,
#     directory = "/g/huber/users/mammen/proj/diagnFlow/data-raw",
#     id = "test", use_methods = "binning",
#     binning_dims = 1:3, binning_bins = 10, verbose = TRUE) %>%
#   transform_mat()
#
# test_that("model() works as intended with our data", {
#   future::plan(
#     strategy = "multicore",
#     workers = 15
#   )
#   outp <- model(fcs = fcs,
#                 directory = "/g/huber/users/mammen/proj/diagnFlow/data-raw",
#                 id = "test", "glmnet", verbose = TRUE)
cv_output <- readRDS(file.path("/g/huber/users/mammen/proj/diagnFlow/data-raw",
                               "test", "mod", "cv", "output.RDS"))
pred <- ROCR::prediction(
  sapply(cv_output, function(rep) unlist(rep$predict)),
  matrix(rep(fcs$metadata$dlbclYN, 100), nrow = nrow(fcs$metadata)))
perf <- tibble::tibble(
  auc = ROCR::performance(pred, measure = "auc")@y.values %>%
    unlist(),
  aucpr = ROCR::performance(pred, measure = "aucpr")@y.values %>%
    unlist(),
  sens = ROCR::performance(pred, measure = "sens")@y.values %>%
    sapply(function(x) x[[2]]),
  spec = ROCR::performance(pred, measure = "spec")@y.values %>%
    sapply(function(x) x[[2]]))
summary(perf)
# })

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
  expect_gt(mean(
    sapply(outp$mod$cv$output, function(rep){
      right <- rep$test %>% unlist()
      return(sum(right) / length(right))})
  ), 0.95)
})
