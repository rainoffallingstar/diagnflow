fcs <- diagnFCS(
  data = readRDS(
    "/g/huber/users/mammen/proj/diagnFlow/data-raw/fcs_dlbclYN.RDS"
  ) %>% unlist(),
  metadata = readRDS(
    "/g/huber/users/mammen/proj/diagnFlow/data-raw/fcs_metadata.RDS"
  )[[2]])
fcs$clean <- fcs$data

test_that("QC_comp runs without errors", {
  expect_s3_class(QC_comp(fcs), "diagnFCS")
})

test_that("QC_debris runs without errors", {
  fcs <- QC_comp(fcs, verbose = TRUE)
  expect_s3_class(QC_debris(fcs), "diagnFCS")
})
