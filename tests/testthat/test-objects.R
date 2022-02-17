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
    diagnFCS(fcs_dlbclYN, fcs_dlbclYN_metadata) %>%
      suppressWarnings()
    # expect_warning(
    #   paste(
    #     "In one presumed control tube antibodies are noted for 1 of 110",
    #     "samples. All antibody names for this tube are set to NA."
    #   )
    # )
    , "diagnFCS"
  )
  # TODO Test out error conditions in validate_diagnFCS
})
