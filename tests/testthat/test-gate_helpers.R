fcs <- readRDS("diagnFCS_testdata.RDS") %>%
  create_lookup_matrix()

test_that("lookup_matrix extracts the correct row names for our test dataset", {
  expect_snapshot_value(fcs$lookup_matrix, "deparse")
})

test_that("lookup_chan can reliably use fcs$lookup_matrix", {
  expect_identical(lookup_chan("CD19", fcs$lookup_matrix, 2),
                   "PE.Cy7.A")
})

