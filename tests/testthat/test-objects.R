fcs_dlbclYN <-
  readRDS(
    "/g/huber/users/mammen/proj/diagnFlow/data-raw/fcs_dlbclYN.RDS"
  )

fcs_dlbclYN_metadata <-
  readRDS(
    "/g/huber/users/mammen/proj/diagnFlow/data-raw/fcs_metadata.RDS"
  )[[2]]

test_that("new_diagnFCS generates a valid diagnFCS object", {
  expect_s3_class(
    diagnFCS(fcs_dlbclYN, fcs_dlbclYN_metadata),
    "diagnFCS"
  )
  # TODO Test out error conditions in validate_diagnFCS
})
