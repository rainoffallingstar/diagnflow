fcs <- readRDS(
  "/g/huber/users/mammen/proj/diagnFlow/data-raw/diagnFCS_dlbclYN.RDS"
) %>% preprocess(directory = "/g/huber/users/mammen/proj/diagnFlow/data-raw",
                 id = "test", "comp", verbose = FALSE) %>%
  generate_mat(
    directory = "/g/huber/users/mammen/proj/diagnFlow/data-raw",
    id = "test", use_methods = "binning",
    binning_dims = 1, binning_bins = 10, verbose = FALSE) %>%
  transform_mat()

test_that("model() works as intended", {
  future::plan(
    strategy = "multicore",
    workers = 15
  )
  outp <- model(fcs = fcs,
                directory = "/g/huber/users/mammen/proj/diagnFlow/data-raw",
                id = "test", "glmnet", verbose = TRUE)
})
