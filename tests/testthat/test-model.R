# test_that("model() works as intended with our data", {
devtools::load_all(".")
# future::plan(
#   strategy = "multicore",
#   workers = 15
# )
# fcs <- readRDS(
#   "/g/huber/users/mammen/proj/diagnFlow/data-raw/diagnFCS_dlbclYN.RDS"
# )
# fcs <- preprocess(fcs = fcs,
#                   directory = "/g/huber/users/mammen/proj/diagnFlow/data-raw",
#                   id = "test", "comp", verbose = TRUE)
# fcs <- generate_mat(fcs = fcs,
#                     directory = "/g/huber/users/mammen/proj/diagnFlow/data-raw",
#                     id = "test", use_methods = "metrics",
#                     metrics_methods = "ks",
#                     # binning_bins = 10, binning_dims = 2,
#                     verbose = TRUE, save = FALSE) %>%
#   transform_mat()
# fcs <- model(
#   fcs = fcs,
#   directory = "/g/huber/users/mammen/proj/diagnFlow/data-raw",
#   id = "test", "glmnet",
#   cv_repeats = 100,
#   # method = "lssvmRadial",
#   verbose = TRUE, save = FALSE)
# summary(score_cv(fcs))
#
# })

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
  expect_gt(mean(
    sapply(outp$mod$cv$output, function(rep){
      right <- rep$test %>% unlist()
      return(sum(right) / length(right))})
  ), 0.95)
})
