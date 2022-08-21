#' Generate a hyperparameter grid
#'
#' The expand.grid call is trivial, the main work consists of filtering out
#' irrelevant rows.
#'
#' @param ... Parameters passed as a list to expand.grid
#'
#' @details After the expand.grid call, the function filters out multiple rows
#'   only distinct in hyperparameters to QC methods set FALSE. The function
#'   generates a distinct hash for each row, but also assigns hashes only
#'   distinct for the preprocessing modalities (id_preproc). TRUE values in
#'   columns only distinguished by trailing numbers (e.g. QC_doub, C_doub2) are
#'   mutually exclusive.
#'
#'   Fails if no gating_method method provided.
#'
#'   Called by [evaluate_grid()]
#'
#' @return A tibble
#' @export
#'
create_grid <- function(...) {
  # TODO Allow for no gating_function / QC_ parameters
  hyperpar_grid <- expand.grid(rlang::list2(...))

  QC <- colnames(hyperpar_grid) %>%
    stringr::str_subset("^QC_") %>%
    stringr::str_replace_all("^QC_", "")

  hyperpar_grid <- hyperpar_grid %>%
    # Filtering out effective doublets
    # when providing different hyperparameters here we'd also filter out different
    # hyperparameters when their parameter is FALSE
    dplyr::filter(!(QC_doub & QC_doub2)) %>%
    dplyr::distinct() %>%
    # Generating an ID column
    dplyr::rowwise() %>%
    dplyr::mutate(
      # TODO id, id_preproc -> id_mod, id_preproc
      id = dplyr::across() %>%
        stringr::str_replace_all("-", "_") %>%
        paste0(collapse = "-"),
      id_preproc = dplyr::across(c(
        "gating_method",
        dplyr::starts_with("QC_"),
        dplyr::starts_with(QC)
      )) %>%
        stringr::str_replace_all("-", "_") %>%
        paste0(collapse = "-")
    ) %>%
    dplyr::ungroup()
  message(
    "Unique Preprocessing IDs / all IDs: ",
    length(unique(hyperpar_grid$id_preproc)) /
      length(hyperpar_grid$id_preproc) * 100, "%"
  )
  return(hyperpar_grid)
}

# TODO write validator function for grid

#' Central Wrapper function for processing
#'
#' @param fcs diagnFCS object
#' @param directory character(1), path to save output to, checked for existence
#' @param gri Optional user-supplied grid, otherwise automatically generated
#'
#' @return diagnFCS object
#' @export
#'
#' @details Creates an hyperparameter grid using [create_grid()], then runs the
#' [preprocess()] - [gate()] - [generate_mat()] workflow with each parameter
#' combination provided in the rows.
#'
evaluate_grid <- function(fcs, directory, gri = NULL) {
  # Value Handling
  # Check fcs object
  validate_diagnFCS(fcs)

  # Check output directory
  if (!dir.exists(directory)) {
    rlang::abort(directory, "doesn't exist")
  }

  # Generate Hyperparameter Grid
  if (is.null(gri)) {
    gri <- create_grid(
      # TODO instead load standard grid from inst/extdata
      QC_doub = c(TRUE, FALSE),
      QC_doub2 = c(TRUE, FALSE),
      doub_cutoff = c(0.5, 0.8, 0.9),
      doub2_prediction_level = c(0.8, 0.9, 0.99),
      gating_method = c("mindens", "quantile")
    )
    message("Automatically generated a grid")
  }

  # Prepare file output
  # Generate CSV files for metadata output
  # TODO no hard-coding, use columns of grid
  tibble::tibble(
    id = NA, perc_comp = NA, perc_sat = NA,
    perc_sat2 = NA, perc_debris = NA,
    perc_doub = NA, perc_doub2 = NA, .rows = 0
  ) %>%
    utils::write.csv2(file.path(directory, "1_preprocessing.csv"))

  # tibble::tibble(id = NA, perc_comp = NA, perc_sat = NA,
  #                perc_sat2 = NA, perc_debris = NA,
  #                perc_doub = NA, perc_doub2 = NA, .rows = 0) %>%
  #   utils::write.csv2(file.path(directory, "2_model.csv"))
  #
  # tibble::tibble(id = NA, auroc = NA, sens = NA,
  #                spec = NA, acc = NA,
  #                perc_doub = NA, perc_doub2 = NA, .rows = 0) %>%
  #   utils::write.csv2(file.path(directory, "3_crossvalidation.csv"))

  # Preprocessing
  # Preparing function parameters for preprocess()
  # QC functions
  QC_methods <- colnames(gri) %>%
    # Column starts with "QC_"
    stringr::str_subset("^QC_") %>%
    # Remove "QC_"
    stringr::str_replace_all("^QC_", "")

  # QC function hyperparameters
  dotdotdot <- colnames(gri) %>%
    # Column doesn't start with "QC_" or "id"
    stringr::str_subset("^(QC_|id)", negate = TRUE) %>%
    # Column starts one of the QC_methods
    stringr::str_subset(
      paste0(
        "^(",
        paste0(QC_methods, collapse = "|"),
        ")"
      )
    )


  # preprocess <- function(fcs, directory, id, QC_methods, ...,
  #                        own_functions = FALSE, verbose = TRUE)
  future.apply::future_apply(
    dplyr::distinct(gri,
      .data$id_preproc,
      .keep_all = TRUE
    ),
    1, function(ro) {
      do.call(
        preprocess,
        list(
          "fcs" = fcs,
          "directory" = directory,
          "id" = ro["id_preproc"],
          "QC_methods" = QC_methods,
          ro[dotdotdot]
        )
      )
    },
    future.seed = TRUE
  ) %>%
    as.list() %>%
    return()
}
