test_that("gate() works as intended", {
  # future::plan(
  #   strategy = "multicore",
  #   workers = 15
  # )
  #
  # fcs <- readRDS(
  #   "/g/huber/users/mammen/proj/diagnFlow/data-raw/diagnFCS_dlbclYN.RDS"
  # ) %>%
  #   preprocess(directory = "/g/huber/users/mammen/proj/diagnFlow/data-raw",
  #              id = "test_gate", "comp", verbose = TRUE) %>%
  #   gate(gating_method = "quantile", alpha = list("gate" = c(1-10^(-2),
  #                                                            1-5*10^(-2),
  #                                                            1-10^(-1))),
  #        verbose = TRUE)
  #
  # fcs <- generate_mat(
  #   fcs = fcs,
  #   directory = "/g/huber/users/mammen/proj/diagnFlow/data-raw",
  #   id = "test_gate", use_methods = "metrics",
  #   metrics_methods = "ks",
  #   slot_in = c("filt", "tubes"),
  #   verbose = TRUE, save = TRUE) %>%
  #   transform_mat()
  #
  # fcs <- model(
  #   fcs = fcs,
  #   directory = "/g/huber/users/mammen/proj/diagnFlow/data-raw",
  #   id = "test_gate", "glmnet",
  #   cv_repeats = 100,
  #   verbose = TRUE, save = TRUE)

  fcs <- readRDS(
    "/g/huber/users/mammen/proj/diagnFlow/data-raw/diagnFCS_dlbclYN.RDS"
  ) %>%
    load_slots("data-raw/test", verbose = TRUE) %>%
    transform_mat()

  summary(score_cv(fcs))
})
