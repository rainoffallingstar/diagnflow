fcs <- readRDS("diagnFCS_testdata.RDS") %>%
  create_lookup_matrix()
fcs$clean <- fcs$data

test_that("gate() works as intended", {
  fcs <- gate(fcs, load = FALSE, save = FALSE, directory = tempdir(),
              gate_method = "quantile")
})
