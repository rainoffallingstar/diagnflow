#' Wrapper function running [model_()] functions in a cross-validation step
#'
#' @param fcs A diagnFCS object
#' @param cv_repeats Number of cross-validation repeats
#'
#' @return A diagnFCS object
#' @export
model <- function(fcs, directory, id, model_methods, ...,
                  cv_repeats = 100,
                  own_functions = FALSE,
                  verbose = FALSE) {
  # TODO Which columns of the tibble in the slot metadat constitute what?
  # -> Either implement parameters for this or impose specific column names in
  # [diagnFCS()]
  # Create directory for downstream output
  output_dir <- file.path(directory, id)
  if (!dir.exists(output_dir)) dir.create(output_dir)

  if (!dir.exists(file.path(output_dir, "mod", "train"))) {
    if(verbose) message(paste(
      "Creating folder",
      file.path(output_dir, "mod", "train")
    ))
    dir.create(file.path(output_dir, "mod", "train"), recursive = TRUE)
  }
  # use_ functions should exist
  if (!own_functions) {
    if (verbose) message("Only using functions defined in diagnFlow")
    use_methods <- match.arg(
      use_methods, c(
        # Currently only use_binning implemented
        "binning"
      ),
      several.ok = TRUE
    )
  } else {
    if (verbose) message("Using user-defined functions")
    # Checking that these function at least exist
    stopifnot(all(sapply(paste0("use_", use_methods), exists,
                         mode = "function"
    )))
  }

  if (verbose) {
    message(
      "Chosen feature extraction methods: ", '"',
      paste(use_methods, collapse = '", "'), '"'
    )
  }

  # Passed parameters
  # Evaluate and store ... arguments
  use_parameters <- rlang::list2(...)
  # better solved in evaluate_grid
  # TODO resolve redundant structure
  use_param_list <- lapply(use_methods, function(nam) {
    params <- use_parameters[
      stringr::str_detect(names(use_parameters), paste0("^", nam))
    ]
    # Value Handling for length(params) == 0 necessary?
    names(params) <- stringr::str_replace(
      names(params),
      paste0("^", nam, "_"),
      ""
    )
    return(params)
  })
  names(use_param_list) <- use_methods
}
