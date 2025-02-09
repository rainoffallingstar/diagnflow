#' Wrapper for multiple subsequent calls to QC functions
#'
#' @param fcs diagnFCS object with non-empty slot "data"
#' @param directory character(1), path to save output to, checked for existence,
#'   saved to `fcs$dir` and used for all downstream functions if not specified
#'   otherwise
#' @param id Folder name of output folder, folder generated if not existent,
#'   defaults to concatenated preprocess_methods, concatenated with parameters
#'   passed to QC functions and saved to `fcs$id$preprocess`
#' @param preprocess_methods Character Vector of the QC methods to be applied in
#'   order
#' @param ... Named Parameters for QC functions named after the corresponding
#'   function
#' @param own_functions logical(1), Does the user also provide their own
#'   functions in preprocess_methods?
#' @param verbose logical(1), Should the function output progress messages
#' @param save logical(1), Save fcs$clean Y/N
#' @param load logical(1), Load fcs$clean instead of generating it anew Y/N
#'
#' @details The function appends each element of the character to the character
#'   "QC_" and calls a function of this name
#'
#'   QC methods are applied to the data in the slot "data" and output is saved
#'   to a slot named "clean". The ID and directory are noted in the slots "dir"
#'   and "id."
#'
#'   The parameters specified in ... should be named according to the
#'   corresponding QC function as specified in preprocess_methods in the form
#'   of: *(Name of QC method)*_*(Parameter Name)*.
#'
#' @return diagnFCS object
#' @export
#' @examples
#' \dontrun{
#' preprocess(fcs, "data-raw", "test", c("comp", "sat"), sat_cutoff = 1e-3)
#' }
#'
preprocess <- function(fcs, directory, id = NULL, preprocess_methods = NULL,
                       ...,
                       own_functions = FALSE, verbose = FALSE,
                       load = TRUE, save = TRUE) {

  # Should be logicals of length one
  stopifnot(length(verbose) == 1 && is.logical(verbose))
  stopifnot(length(own_functions) == 1 && is.logical(own_functions))

  # QC functions should exist
  if(is.null(preprocess_methods)){
    preprocess_methods <- "none"
  } else {
    if (!own_functions) {
      if (verbose) message("- Only using functions defined in diagnFlow")
      preprocess_methods <- match.arg(
        preprocess_methods, c(
          "comp", "outlier", "transf", "debris",
          "sat", "doub", "doub2"
        ),
        several.ok = TRUE
      )
    } else {
      if (verbose) message("- Using user-defined functions")
      # Checking that these function at least exist
      stopifnot(all(sapply(paste0("QC_", preprocess_methods), exists,
                           mode = "function"
      )))
    }}

  # Evaluate and store ... arguments
  QC_parameters <- rlang::list2(...)
  QC_param_list <- sapply(preprocess_methods, function(nam) {
    params <- QC_parameters[
      stringr::str_detect(names(QC_parameters), paste0("^", nam))
    ]
    names(params) <- stringr::str_replace(
      names(params),
      paste0("^", nam, "_"),
      ""
    )
    return(params)
  })

  # Checking the output folder
  # Bare minimum of bad value handling
  # Directory
  stopifnot(length(directory) == 1)
  stopifnot(dir.exists(directory))
  fcs$dir <- path.expand(directory)

  # ID
  id_param_col <- params2string(QC_param_list)

  if (!is.null(id)) {
    if (is.numeric(id)) id <- as.character(id)
    stopifnot(is.character(id) && length(id) == 1)
    fcs$id$preprocess <- file.path(id, id_param_col)
    if(preprocess_methods[1] == "none") fcs$id$preprocess <- "none"
  } else {
    fcs$id$preprocess <- file.path(
      paste0(gsub("_", "", preprocess_methods), collapse = "_"),
      id_param_col)
    if(preprocess_methods[1] == "none") fcs$id$preprocess <- "none"
    if((load | save)) {
      fcs$id$preprocess <- create_id(id_string = fcs$id$preprocess,
                                     directory = directory,
                                     category = "preprocess",
                                     verbose = verbose)
    }
  }

  # Create directory for downstream output
  output_dir <- file.path(fcs$dir, fcs$id$preprocess)
  if (save & !dir.exists(output_dir)) dir.create(output_dir, recursive = TRUE)

  if (preprocess_methods[1] != "none") {
    if (verbose) {
      message(
        "- Chosen QC methods: ", '"',
        paste(preprocess_methods, collapse = '", "'), '"'
      )
    }
    if (!load | !file.exists(file.path(output_dir, "clean.RDS"))) {
      if (verbose & !load &
          file.exists(file.path(output_dir, "clean.RDS"))
      ) {
        message("- Not loading previously saved cleaned data")
      }
      if (verbose &
          !file.exists(file.path(output_dir, "clean.RDS"))
      ) {
        message("- No previously saved cleaned data found")
      }
      fcs$clean <- fcs$data

      if (verbose) message("- Applying QC measures")
      for (command in preprocess_methods) {
        # BUG: does not work if preprocess_methods is length(1)
        # This should never occur in practice as compensation doesn't require
        # parameters
        if (length(QC_param_list[[command]]) == 0) {
          fcs <- rlang::exec(paste0("QC_", command),
                             fcs = fcs, verbose = verbose
          )
        } else {
          fcs <- rlang::exec(paste0("QC_", command),
                             fcs = fcs, verbose = verbose,
                             !!!QC_param_list[[command]]
          )
        }
      }

      if (save) {
        if (verbose) message("- Saving data with QC measures applied")
        saveRDS(fcs$clean, file.path(output_dir, "clean.RDS"))
        # Also saving the slot filt to preserve any filter generated by QC_*()
        # functions
        if (!dir.exists(file.path(output_dir, "filt"))) {
          dir.create(file.path(output_dir, "filt"))
        }
        saveRDS(fcs$filt$obj, file.path(output_dir, "filt", "obj.RDS"))
      }
    } else if (load & file.exists(file.path(output_dir, "clean.RDS"))) {
      if (verbose) message("- Reading in previously saved preprocessed data")
      fcs$clean <- readRDS(file.path(output_dir, "clean.RDS"))
      fcs$filt$obj <- readRDS(file.path(output_dir, "filt", "obj.RDS"))
    } else {
      stop("An unexpected error occurred checking ",
           "whether the data can be loaded from file.")
    }
  } else {
    if (verbose) message("- No QC measures applied")
    fcs$clean <- fcs$data
    if (save & !file.exists(file.path(output_dir, "clean.RDS"))) {
      if (verbose) message("- Saving fcs$clean for principle's sake, ",
                           "filt/obj.RDS is a NULL object")
      saveRDS(fcs$clean, file.path(output_dir, "clean.RDS"))
      if (!dir.exists(file.path(output_dir, "filt"))) {
        dir.create(file.path(output_dir, "filt"))
      }
      saveRDS(NULL, file.path(output_dir, "filt", "obj.RDS"))
    } else if (save & file.exists(file.path(output_dir, "clean.RDS"))) {
      message("- Previously saved data found, not saving it again")
    }
  }

  return(fcs)
}


#' Generate a matrix from preprocessed flow cytometry data
#'
#' @param fcs diagnFCS object with non-empty slots "clean" and "filt"
#' @param directory character(1), defaults to
#'   `file.path(fcs$dir, fcs$id$preprocess, fcs$id$gate)`
#' @param id folder name of output folder, generated if `NULL`
#' @param slot_in slot of fcs with data to use
#' @param scatter_channels Scatter channels passed to `apply2ff()`
#' @param generate_mat_methods character vector of function names, e.g.
#'   "binning" for [use_binning()]
#' @param ... Passed to called methods
#' @param own_functions logical(1), Does the user also provide their own
#'   functions in generate_mat_methods
#' @param verbose logical(1), Should the function output progress messages
#' @param progressbar logical(1), Should the function display a progress bar
#' @param save Save output to directory Y/N
#' @param load Load output from directory Y/N
#'
#' @details Calls upon use_* functions to generate a matrix from the flow
#'   cytometry files provided in the slot "clean" and "filt". The function fails
#'   if "clean" is empty and is designed to be used in conjunction with
#'   [preprocess()] and possibly [gate()]. The matrix is saved in a slot named
#'   "mat".
#'
#'   If multiple use_* functions are specified in generate_mat_methods, the results
#'   of each function are concatenated using [dplyr::bind_cols()]
#'
#'   The folder specified in id can be identical to the one specified in
#'   [preprocess()] or [gate()] which might be a good idea to keep a clear
#'   folder structure. The wrapper [run_diagnFlow()] implements this.
#'
#'   The parameters specified in ... should be named according to the
#'   corresponding QC function as specified in preprocess_methods in the form of:
#' *(Name of used method)*_*(Parameter Name)*.
#'   As noted in [preprocess()], it may be worthwhile to change the expected
#'   input of ... to a nested named list:
#' `names(paramlist) = function_names, names(paramlist[[function_name]] = parameter_names)`
#'
#' @return diagnFCS object
#' @export
#'
generate_mat <- function(fcs, generate_mat_methods, ...,
                         slot_in = "clean", scatter_channels = NULL,
                         directory = NULL, id = NULL,
                         own_functions = FALSE,
                         verbose = FALSE, progressbar = FALSE,
                         load = TRUE, save = TRUE) {

  if (!is.null(directory)) {
    stopifnot(length(directory) == 1)
    stopifnot(dir.exists(directory))
    directory <- path.expand(directory)
  } else {
    stopifnot(!is.null(fcs$dir),
              !is.null(fcs$id$preprocess),
              !is.null(fcs$id$gate))
    directory <- file.path(fcs$dir, fcs$id$preprocess, fcs$id$gate)
  }

  id_param_col <- params2string(rlang::dots_list(...))

  if (!is.null(id)) {
    if (is.numeric(id)) id <- as.character(id)
    stopifnot(is.character(id) && length(id) == 1)
    fcs$id$generate_mat <- file.path(id, id_param_col)
  } else {
    fcs$id$generate_mat <- file.path(generate_mat_methods, id_param_col)

    if(load | save) {
      fcs$id$generate_mat <- create_id(id_string = fcs$id$generate_mat,
                                       directory = directory,
                                       category = "generate_mat",
                                       verbose = verbose)
    }
  }

  # Create directory for downstream output
  output_dir <- file.path(directory, fcs$id$generate_mat)


  if (load & file.exists(file.path(output_dir, "mod", "train", "raw.RDS"))) {
    # Load file if exists
    if (verbose) {
      message("Reading in previously saved matrix")
    }
    fcs$mod$train$raw <- readRDS(
      file.path(output_dir, "mod", "train", "raw.RDS")
    )
  } else if (!load |
             !file.exists(file.path(output_dir, "mod", "train", "raw.RDS"))) {
    if (!file.exists(file.path(output_dir, "mod", "train", "raw.RDS"))) {
      message("No previously saved matrix")
    } else if (!load) {
      message("Not loading previously saved matrix")
    }

    # Run feature extraction
    if (save & !dir.exists(file.path(output_dir, "mod", "train"))) {
      if (verbose) {
        message(paste(
          "Creating folder",
          file.path(output_dir, "mod", "train")
        ))
      }
      dir.create(file.path(output_dir, "mod", "train"), recursive = TRUE)
    }
    # use_ functions should exist
    if (!own_functions) {
      if (verbose) message("Only using functions defined in diagnFlow")
      generate_mat_methods <- match.arg(
        generate_mat_methods, c(
          "binning", "metrics", "gating", "clustering"
        ),
        several.ok = TRUE
      )
    } else {
      if (verbose) message("Using user-defined functions")
      # Checking that these function at least exist
      stopifnot(all(sapply(paste0("use_", generate_mat_methods), exists,
                           mode = "function"
      )))
    }

    if (verbose & length(generate_mat_methods) != 1) {
      message(
        "Chosen feature extraction methods: ", '"',
        paste(generate_mat_methods, collapse = '", "'), '"'
      )
    }

    # Passed parameters
    # Evaluate and store ... arguments
    use_parameters <- rlang::list2(...)
    use_param_list <- lapply(generate_mat_methods, function(nam) {
      params <- use_parameters[
        stringr::str_detect(names(use_parameters), paste0("^", nam))
      ]
      names(params) <- stringr::str_replace(
        names(params),
        paste0("^", nam, "_"),
        ""
      )
      return(params)
    })
    names(use_param_list) <- generate_mat_methods

    # Apply functions
    if("clustering" %in% generate_mat_methods &
       is.null(fcs$cluster$proportion$clean)){
      fcs <- diagnFlow::cluster(fcs, save = FALSE, load = FALSE)
    }

    if("clustering" %in% generate_mat_methods &
       length(generate_mat_methods) == 1){
      fcs$mod$train$raw <- fcs$cluster$proportion$clean
    } else {
      fcs$mod$train$raw <- lapply(generate_mat_methods[
        generate_mat_methods != "clustering"],
        function(meth) {
          if (verbose) message("Applying method: ", meth)

          if (length(use_param_list[[meth]]) == 0) {
            apply2ff(
              fcs = fcs, fu = paste0("use_", meth),
              output_dir = output_dir,
              scatter_channels = scatter_channels,
              verbose = verbose, slot_in = slot_in,
              progressbar = progressbar,
              load = TRUE, save = TRUE
            )
          } else {
            apply2ff(
              fcs = fcs, fu = paste0("use_", meth),
              output_dir = output_dir,
              scatter_channels = scatter_channels,
              !!!use_param_list[[meth]],
              verbose = verbose, slot_in = slot_in,
              progressbar = progressbar,
              load = TRUE, save = TRUE
            )
          }
        }) %>%
        dplyr::bind_cols(.name_repair = "unique_quiet") %>%
        tibble::as_tibble() %>%
        dplyr::mutate(dplyr::across(dplyr::everything(), as.numeric))
    }

    if (save) {
      saveRDS(
        fcs$mod$train$raw,
        file.path(output_dir, "mod", "train", "raw.RDS")
      )
    }
    if (verbose) message("Matrix with extracted features generated",
                         ifelse(save, " and saved to file", ""))
  } else {
    stop(
      "An unexpected error occurred checking ",
      "whether the data can be loaded from file."
    )
  }

  return(fcs)
}

#' Transform the matrix generated in generate_mat
#'
#' @param fcs A diagnFCS object with the matrix raw in the slot $mod$train
#' @param directory character(1), path to save output to, checked for existence, TODO
#' @param id folder name of output folder, generated if not existent, TODO
#' @param transform_methods character vector of function names that receive and
#'   output a matrix, may be a formula, TODO
#' @param ... Passed to called methods, TODO
#' @param own_functions logical(1), Does the user also provide their own
#'   functions in generate_mat_methods, TODO
#' @param dummy_variable1 Character vector,
#' @param dummy_operator Character vector, possible elements: "log", "sum"
#' @param dummy_variable2 Chracter vector.
#' @param verbose logical(1), Should the function output progress messages
#'
#' @return A diagnFCS object with the matrix clean in the slot $mod$train
#' @export
transform_mat <- function(fcs, directory = NULL, id = NULL,
                          transform_methods = NULL,
                          dummy_variable1 = NULL,
                          dummy_operator = NULL,
                          dummy_variable2 = NULL,
                          ...,
                          own_functions = FALSE,
                          verbose = FALSE) {
  . <- "Prevent R CMD CHECK Note"
  fcs$mod$train$clean <- fcs$mod$train$raw

  if(!is.null(fcs$filt_amount)){
    fcs$mod$train$clean <- fcs$mod$train$clean %>%
      dplyr::bind_cols(
        fcs$filt$amount %>%
          dplyr::rename_with(function(nam) {
            nam %>%
              gsub("^cd", "^CD", .) %>%
              gsub("(^[a-z])", "\\U\\1", ., perl = TRUE) %>%
              paste0(".n")
          })
      )
  }

  if(!is.null(fcs$filt_perc)){
    fcs$mod$train$clean <- fcs$mod$train$clean %>%
      dplyr::bind_cols(
        fcs$filt$perc %>%
          dplyr::rename_with(function(nam) {
            nam %>%
              gsub("^cd", "^CD", .) %>%
              gsub("(^[a-z])", "\\U\\1", ., perl = TRUE) %>%
              paste0(".perc")
          })
      )
  }

  if(!is.null(fcs$cluster$proportion$clean) &
     !any(colnames(fcs$cluster$proportion$clean) %in%
          colnames(fcs$mod$train$clean)) &
     !grepl("subset_cells", fcs$id$gate)){
    fcs$mod$train$clean <- fcs$mod$train$clean %>%
      dplyr::bind_cols(fcs$cluster$proportion$clean)
  }


  if(!is.null(dummy_variable1) &
     !is.null(dummy_operator) &
     !is.null(dummy_variable2)){
    if (verbose) message("Creating dummy variables")

    stopifnot(length(dummy_variable1) == length(dummy_operator),
              length(dummy_variable1) == length(dummy_variable2))
    stopifnot(is.character(dummy_variable1),
              is.character(dummy_operator),
              is.character(dummy_variable2))

    antibodies <- gsub(
      "^[a-zA-Z]*_", "",
      colnames(fcs$mod$train$clean))
    stopifnot(dummy_variable1 %in% antibodies,
              dummy_variable2 %in% antibodies)
    stopifnot(dummy_operator %in% c("log", "sum"))


    metrics <- regmatches(colnames(fcs$mod$train$clean),
                          regexpr("(^[a-zA-Z]*_)",
                                  colnames(fcs$mod$train$clean)))

    for(metr in unique(metrics)){
      colnam_dummy <-
        paste(paste0(metr, dummy_operator),
              dummy_variable1,
              dummy_variable2, sep = "_")

      if("log" %in% dummy_operator){
        dummy_log <-
          mapply(function(var1, var2){
            abs(log(fcs$mod$train$raw[metrics == metr & var1 == antibodies] /
                      (fcs$mod$train$raw[metrics == metr & var2 == antibodies] +
                         1e-10)))
          }, dummy_variable1[dummy_operator == "log"],
          dummy_variable2[dummy_operator == "log"]) %>% as.data.frame()
        colnames(dummy_log) <- colnam_dummy[dummy_operator == "log"]
        fcs$mod$train$clean <- fcs$mod$train$clean %>%
          dplyr::bind_cols(dummy_log)}

      if("sum" %in% dummy_operator){
        dummy_sum <-
          mapply(function(var1, var2){
            fcs$mod$train$raw[metrics == metr & var1 == antibodies] +
              fcs$mod$train$raw[metrics == metr & var2 == antibodies]
          }, dummy_variable1[dummy_operator == "sum"],
          dummy_variable2[dummy_operator == "sum"]) %>% as.data.frame()
        colnames(dummy_sum) <- colnam_dummy[dummy_operator == "sum"]
        fcs$mod$train$clean <- fcs$mod$train$clean %>%
          dplyr::bind_cols(dummy_sum)}
    }
  }

  return(fcs)
}
