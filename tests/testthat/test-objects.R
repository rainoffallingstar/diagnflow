fcs_dlbclYN <-
  readRDS(paste0(
    "/g/huber/users/mammen/proj/",
    "diagnFlow/data-raw/fcs_dlbclYN.RDS"
  ))
test_that("new_diagnFCS generates a valid diagnFCS object", {
  expect_s3_class(fcs_dlbclYN %>%
                    diagnFCS(),
                  "diagnFCS")
  # TODO Test out error conditions in validate_diagnFCS

})
