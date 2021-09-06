test_that("the hyperparameter grid is created correctly", {
  gri <- create_grid(
    QC_doub = c(TRUE, FALSE),
    QC_doub2 = c(TRUE, FALSE),
    doub_cutoff = c(0.5, 0.8, 0.9),
    doub2_prediction_level = c(0.8, 0.9, 0.99),
    gating_method = c("mindens", "quantile")
  )
  QC <- colnames(gri) %>%
    stringr::str_subset("^QC_") %>%
    stringr::str_replace_all("^QC_", "")

  # Columns only distinguished by number mutually exclusive
  expect_true(all(!(gri$QC_doub & gri$QC_doub2)))

  # IDs are unique
  expect_length(gri$id, length(unique(gri$id)))

  # gri$preproc is unique for the columns relevant to preprocessing
  expect_length(
    gri %>%
      dplyr::mutate(
        preproc = apply(
          dplyr::across(c(
            "gating_method",
            dplyr::starts_with("QC_"),
            dplyr::starts_with(QC)
          )),
          1, toString
        )
      ) %>%
      dplyr::group_by(preproc) %>%
      dplyr::mutate(id_preproc2 = id[1]) %>%
      dplyr::distinct(id_preproc2,
        .keep_all = TRUE
      ) %>%
      dplyr::ungroup() %>%
      dplyr::pull(id_preproc2),
    length(gri$id_preproc)
  )
})
