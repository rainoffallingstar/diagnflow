fcs <- readRDS(
  "/g/huber/users/mammen/proj/diagnFlow/data-raw/diagnFCS_dlbclYN.RDS"
)

# gri <- create_grid(
#   QC_comp = TRUE,
#   QC_doub2 = c(TRUE, FALSE),
#   doub_cutoff = c(0.5, 0.8, 0.9),
#   doub2_prediction_level = c(0.8, 0.9, 0.99),
#   gating_method = c("mindens", "quantile")
# )
#
# QC <- colnames(gri) %>%
#   stringr::str_subset("^QC_") %>%
#   stringr::str_replace_all("^QC_", "")

# test_that("the hyperparameter grid is created correctly", {
#   # Columns only distinguished by number mutually exclusive
#   expect_true(all(!(gri$QC_doub & gri$QC_doub2)))
#
#   # IDs are unique
#   expect_length(gri$id, length(unique(gri$id)))
#
#   # gri$preproc is unique for the columns relevant to preprocessing
#   expect_length(
#     gri %>%
#       dplyr::mutate(
#         preproc = apply(
#           dplyr::across(c(
#             "gating_method",
#             dplyr::starts_with("QC_"),
#             dplyr::starts_with(QC)
#           )),
#           1, toString
#         )
#       ) %>%
#       dplyr::group_by(preproc) %>%
#       dplyr::mutate(id_preproc2 = id[1]) %>%
#       dplyr::distinct(id_preproc2,
#         .keep_all = TRUE
#       ) %>%
#       dplyr::ungroup() %>%
#       dplyr::pull(id_preproc2),
#     length(gri$id_preproc)
#   )
# })

test_that("evaluate_grid generates an diagnFCS object", {
  # # inelegant
  # future::plan(
  #   strategy = list(
  #     "sequential",
  #     "multisession"
  #   ),
  #   workers = c(1,15)
  # )
  # # Expecting the output to be a list is temporary
  # # TODO basic performance checks for generated performance metrics
  # expect_s3_class(
  #   {
  #     (evaluate_grid(
  #       fcs, "/g/huber/users/mammen/proj/diagnFlow/data-raw/test",
  #       binning_grid[1, ]
  #     ) %>% suppressWarnings())[[1]]
  #   },
  #   "diagnFCS"
  # )
  # # TODO check if all folder were created
})
