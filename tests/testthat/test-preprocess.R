bin <- 2
dim <- 1

fcs <- readRDS(
  "/g/huber/users/mammen/proj/diagnFlow/data-raw/diagnFCS_dlbclYN.RDS"
) %>%
  apply_QC2ff(function(ff, verbose = FALSE){
    tmp <- do.call(expand.grid, rep(list(1:bin), ncol(ff)))
    if(verbose) message(tmp)
    colnames(tmp) <- colnames(ff)
    exprs(ff) <- tmp %>%
      as.matrix()
    if(verbose) message(colnames(ff))
    return(ff)
  }, slot_in = "data")

test_that(
  "generate_mat - transform_mat produces the expected matrix",
  {
    # system("rm -rf /g/huber/users/mammen/proj/diagnFlow/data-raw/test")
    expect_equal({
      future::plan(
        strategy = "multicore",
        workers = 15
      )
      tmp <- generate_mat(
        fcs = fcs,
        directory = "/g/huber/users/mammen/proj/diagnFlow/data-raw",
        id = "test2", use_methods = "binning",
        binning_dims = dim, binning_bins = bin, verbose = TRUE,
        save = FALSE) %>%
        transform_mat()
      system("rm -rf /g/huber/users/mammen/proj/diagnFlow/data-raw/test2")
      tmp$mod$train$clean %>%
        as.matrix() %>%
        as.numeric()
    },
    matrix(2048, nrow = 110, ncol = 48) %>%
      as.numeric())
  })
