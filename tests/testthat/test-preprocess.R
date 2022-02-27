bin <- 2
dim <- 1

fcs <- readRDS(
  "/g/huber/users/mammen/proj/diagnFlow/data-raw/diagnFCS_dlbclYN.RDS"
) %>%
  apply_QC2ff(function(ff){
    tmp <- do.call(expand.grid, rep(list(1:bin), ncol(ff)))
    ff <- ff[1:nrow(tmp),]
    colnames(tmp) <- colnames(ff)
    exprs(ff) <- tmp %>%
      as.matrix()
  })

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
          binning_dims = dim, binning_bins = bin, verbose = FALSE) %>%
        transform_mat()
      tmp$mod$train$clean
    })
  })
