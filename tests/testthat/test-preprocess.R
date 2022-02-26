fcs <- readRDS(
  "/g/huber/users/mammen/proj/diagnFlow/data-raw/diagnFCS_dlbclYN.RDS"
)

test_that(
  "the preprocess - generate_mat - transform_mat produces the expected matrix",
  {
    # system("rm -rf /g/huber/users/mammen/proj/diagnFlow/data-raw/test")
    expect_snapshot({
      tmp <- preprocess(
        fcs = fcs, directory = "/g/huber/users/mammen/proj/diagnFlow/data-raw",
        id = "test", "comp", verbose = FALSE) %>%
        generate_mat(
          directory = "/g/huber/users/mammen/proj/diagnFlow/data-raw",
          id = "test", use_methods = "binning",
          binning_dims = 1, binning_bins = 10, verbose = FALSE) %>%
        transform_mat()
      tmp$mod$train$clean
    })
  })
