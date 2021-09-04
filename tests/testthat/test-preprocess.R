fcs <- readRDS(
  "/g/huber/users/mammen/proj/diagnFlow/data-raw/diagnFCS_dlbclYN.RDS"
)

test_that("QC_comp works correctly", {
  expect_s3_class(preprocess(fcs,
                             "/g/huber/users/mammen/proj/diagnFlow/data-raw",
                             "test",
                             c("comp", "sat", "doub", "doub2", "debris"),
                             sat_cutoff = 0.01, doub_quant = 0.9), "diagnFCS")
})
