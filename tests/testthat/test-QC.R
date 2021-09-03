fcs <- readRDS(
  "/g/huber/users/mammen/proj/diagnFlow/data-raw/diagnFCS_dlbclYN.RDS"
)

test_that("QC_comp works correctly", {
  expect_s3_class(QC_comp(fcs), "diagnFCS")
})

test_that("QC_comp works correctly", {
  expect_s3_class(QC_comp(fcs), "diagnFCS")
})
