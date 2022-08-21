fcs <- readRDS("diagnFCS_testdata.RDS")

test_that("new_diagnFCS generates a valid diagnFCS object", {
  expect_s3_class(
    diagnFCS(fcs$data, fcs$metadata)
    , "diagnFCS"
  )
  # TODO Test out error conditions in validate_diagnFCS
})
