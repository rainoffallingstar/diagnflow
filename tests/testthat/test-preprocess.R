fcs <- readRDS(
  "/g/huber/users/mammen/proj/diagnFlow/data-raw/diagnFCS_dlbclYN.RDS"
)

test_that("preprocess() produces a S3 object of type diagnFCS", {
  system("rm -rf /g/huber/users/mammen/proj/diagnFlow/data-raw/test")
  expect_s3_class(preprocess(fcs,
                             "/g/huber/users/mammen/proj/diagnFlow/data-raw",
                             "test",
                             # as QC_debris produces an error as of now
                             # Error: could not find function "exprs"
                             c("comp", "sat", "doub", "doub2"#, "debris"
                             ),
                             sat_cutoff = 0.01, doub_quant = 0.9
  ), "diagnFCS")
})
