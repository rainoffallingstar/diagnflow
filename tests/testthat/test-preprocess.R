fcs <- readRDS(
  "/g/huber/users/mammen/proj/diagnFlow/data-raw/diagnFCS_dlbclYN.RDS"
)

test_that("preprocess() produces a S3 object of type diagnFCS", {
  # system("rm -rf /g/huber/users/mammen/proj/diagnFlow/data-raw/test")
  expect_s3_class({
    message("-------------------------------")
    tmp <- preprocess(
      fcs = fcs, directory = "/g/huber/users/mammen/proj/diagnFlow/data-raw",
      id = "test", "comp")
    message("-------------------------------")
    future::plan(
      strategy = "multisession",
      workers = 15
    )
    tib <- generate_mat(
      fcs = tmp, directory = "/g/huber/users/mammen/proj/diagnFlow/data-raw",
      id = "test", use_methods = "binning",
      binning_dims = 1, binning_bins = 10, verbose = TRUE)
    message("-------------------------------")
    return(tib)
  }, "diagnFCS")
})
