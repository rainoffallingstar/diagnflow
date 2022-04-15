test_that("gate() works as intended", {
  # future::plan(
  #   strategy = "multicore",
  #   workers = 15
  # )
  #
  # fcs <- diagnFCS(
  #   data = readRDS(
  #     "/g/huber/users/mammen/proj/diagnFlow/data-raw/fcs_lymYN.RDS"
  #   ),
  #   metadata = readRDS(
  #     "/g/huber/users/mammen/proj/diagnFlow/data-raw/fcs_metadata.RDS"
  #   )[[1]])

  # fcs <- fcs %>%
  #   preprocess(directory = "/g/huber/users/mammen/proj/diagnFlow/data-raw",
  #              id = "test_all_gated", "comp", verbose = TRUE) %>%
  #   gate(gating_method = "quantile",
  #        alpha = list("gate" = c(1-10^(-2),
  #                                1-5*10^(-2),
  #                                1-10^(-1))),
  #        verbose = TRUE)
  #
  # fcs <- generate_mat(
  #   fcs = fcs,
  #   directory = "/g/huber/users/mammen/proj/diagnFlow/data-raw",
  #   id = "test_all_gated", use_methods = "metrics",
  #   metrics_methods = "ks",
  #   slot_in = c("filt", "tubes"),
  #   verbose = TRUE, save = TRUE) %>%
  #   transform_mat()
  #
  # fcs <- model(
  #   fcs = fcs,
  #   directory = "/g/huber/users/mammen/proj/diagnFlow/data-raw",
  #   id = "test_all_gated", "glmnet",
  #   cv_repeats = 100,
  #   verbose = TRUE, save = TRUE)

  # fcs <- fcs %>%
  #   load_slots("data-raw/test_all_gated", verbose = TRUE) %>%
  #   transform_mat()
  #
  # write.csv2(score_cv(fcs), "data-raw/evaluate_cv/test_all_gated.CSV")
  #
  # summary(score_cv(fcs))
})
