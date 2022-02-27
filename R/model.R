#' Wrapper function running [model_()] functions in a cross-validation step
#'
#' @param fcs A diagnFCS object
#' @param directory character(1), path to save output to, checked for existence
#' @param id folder name of output folder, generated if not existent
#' @param model_methods character vector of function names that receive and
#'   output a matrix, may be a formula
#' @param ... Passed to called methods
#' @param cv_repeats Number of cross-validation repeats
#' @param own_functions logical(1), Does the user also provide their own
#'   functions in use_methods
#' @param verbose logical(1), Should the function output progress messages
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
    model_methods <- match.arg(
      model_methods, c(
        "glmnet",
        "e1071",
        "nnet"
      ),
      # In difference to generate_mat multiple methods make no sense here
      # Ensembles will be evaluated in tune()
      # after all hyperparameters are tuned
      several.ok = FALSE
    )
  } else {
    if (verbose) message("Using user-defined functions")
    # Checking that these function at least exist
    stopifnot(all(sapply(paste0("use_", model_methods), exists,
                         mode = "function"
    )))
  }

  if (verbose) {
    message(
      "Chosen feature extraction methods: ", '"',
      paste(model_methods, collapse = '", "'), '"'
    )
  }

  # Passed parameters
  # Evaluate and store ... arguments
  model_parameters <- rlang::list2(...)
  # better solved in evaluate_grid
  # TODO resolve redundant structure
  model_param_list <- lapply(model_methods, function(nam) {
    params <- model_parameters[
      stringr::str_detect(names(model_parameters), paste0("^", nam))
    ]
    # Value Handling for length(params) == 0 necessary?
    names(params) <- stringr::str_replace(
      names(params),
      paste0("^", nam, "_"),
      ""
    )
    return(params)
  })
  names(model_param_list) <- model_methods
}
