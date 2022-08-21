fcs <- readRDS("diagnFCS_testdata.RDS")
fcs$clean <- fcs$data

test_that("QC_comp runs without errors", {
  expect_s3_class(QC_comp(fcs, verbose = FALSE), "diagnFCS")
})

test_that("QC_debris runs without errors", {
  expect_s3_class(QC_debris(fcs, verbose = FALSE), "diagnFCS")
})
