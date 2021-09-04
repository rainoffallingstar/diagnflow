#' Wrapper for QC functions
#'
#' @param fcs diagnFCS object with non-empty slot "data"
#' @param directory character(1), path to save output to, checked for existence
#' @param id Folder name of output folder, folder generated if not existent
#' @param QC_methods Character Vector of the QC methods to be applied in order
#' @param ... Named Parameters for QC functions named after the corresponding
#'   function
#' @param own_functions logical(1), Does the user also provide their own
#'   functions?
#' @param verbose logical(1), Should the function output progress messages
#'
#' @details The function appends each element of the character to the character
#'   "QC_" and calls a function of this name
#'
#'   QC methods are applied to the data in the slot "data" and output is saved
#'   to a slot named "clean". The ID and directory are noted in the slots "dir"
#'   and "id."
#'
#'   The parameters specified in ... should be named according to the
#'   corresponding QC function as specified in QC_methods in the form of:
#'   *(Name of QC method)*_*(Parameter Name)*.
#'
#' @return diagnFCS object
#' @export
#' @examples
#' \dontrun{
#' preprocess(fcs, "data-raw", "test", c("comp", "sat"), sat_cutoff = 1e-3)
#' }
#'
preprocess <- function(fcs, directory, id, QC_methods,
                       own_functions = FALSE, verbose = TRUE, ...) {

  # Should be logicals of length one
  stopifnot(length(verbose) == 1 && is.logical(verbose))
  stopifnot(length(own_functions) == 1 && is.logical(own_functions))

  # QC functions should exist
  if (!own_functions) {
    if (verbose) message("Only using functions defined in diagnFlow")
    QC_methods <- match.arg(
      QC_methods, c(
        "comp", "sat",
        "debris", "doub", "doub2", "transf"
      ),
      several.ok = TRUE
    )
  } else {
    if (verbose) message("Using user-defined functions")
    # Checking that these function at least exist
    stopifnot(all(sapply(paste0("QC_", QC_methods), exists,
                         mode = "function"
    )))
    # TODO write validator function for QC functions
  }
  if (verbose) {
    message(
      "Chosen QC methods: ", '"',
      paste(QC_methods, collapse = '", "'), '"'
    )
  }

  # Evaluate and store ... arguments
  QC_parameters <- rlang::list2(...)
  QC_param_list <- sapply(QC_methods, function(nam) {
    params <- QC_parameters[
      stringr::str_detect(names(QC_parameters), paste0("^", nam))
    ]
    # Value Handling for length(params) == 0 necessary?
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
  fcs$dir$preprocess <- path.expand(directory)

  # ID
  if (is.numeric(id)) id <- as.character(id)
  stopifnot(is.character(id) && length(id) == 1)
  fcs$id$preprocess <- id

  # Create directory for downstream output
  output_dir <- file.path(directory, id)
  if (!dir.exists(output_dir)) dir.create(output_dir)

  # -----------------------------------------
  # TODO
  # -----------------------------------------
  # fcs$filt <- list()
  if (length(QC_methods) != 0) {
    if (!file.exists(file.path(output_dir, "clean.RDS"))) {
      message("No previously saved cleaned data found")
      fcs$clean <- fcs$data

      if (verbose) message("Applying QC measures")
      for (command in QC_methods) {
        if (length(QC_param_list[[command]]) == 0) {
          fcs <- rlang::exec(paste0("QC_", command),
                             fcs = fcs
          )
        } else {
          fcs <- rlang::exec(paste0("QC_", command),
                             fcs = fcs,
                             !!!QC_param_list[[command]]
          )
        }
      }

      if (verbose) message("Saving data with QC measures applied")
      saveRDS(fcs$clean, file.path(output_dir, "clean.RDS"))

      if (!dir.exists(file.path(output_dir, "filt"))) {
        dir.create(file.path(output_dir, "filt"))
      }

      saveRDS(fcs$filt$obj, file.path(output_dir, "filt", "obj.RDS"))
    } else {
      message("Reading in previously saved cleaned data")
      fcs$clean <- readRDS(file.path(output_dir, "clean.RDS"))
      fcs$filt$obj <- readRDS(file.path(output_dir, "filt", "obj.RDS"))
    }
  } else {
    if (verbose) message("No QC measures applied")
    fcs$clean <- fcs$data
  }
  return(fcs)
}

#' Wrapper for various flow cytometry gating functions
#'
#' @param fcs diagnFCS object with non-empty slot "clean"
#' @param directory character(1), path to save output to, checked for existence
#' @param id Folder name of output folder, folder generated if not existent
#' @param ... Parameters for used gating function
#'
#' @details
#' Gated subpopulations are saved in slot "filt".
#'
#' The folder specified in id can be identical to the one specified in
#' [preprocess()], which might be a good idea to keep a clear folder
#' structure. The wrapper [process()] implements this.
#'
#' @return diagnFCS object
#' @export
#'
gate <- function(fcs, directory, id, ...) {
  # ... = alpha_gate1, alpha_gate2, alpha_gate3

  # -----------------------------------------
  # TODO
  # -----------------------------------------
  if (length(gating_method) != 1 |
      !gating_method[1] %in% c("quantile", "mindens")) {
    stop(paste0(
      "'",
      paste0(gating_method, collapse = "', '"),
      "'", " is not a valid gating method."
    ))
  }


  ## Gating
  ## ----loop-choose-quantile--------------------------------------------------------------------------------
  fcs$opt$alpha <- alpha$gate
  message("Quantiles used for gating: ", paste(fcs$opt$alpha, collapse = ", "))

  ### CD45
  #### Threshold CD19-positive cells
  ## ----loop-threshold-CD45---------------------------------------------------------------------------------
  if (verbose) message("Gating for CD45")
  filt <- list()
  filt$obj$cd45 <- fsApply(
    fcs$clean[[1]][[1]],
    function(rawd) {
      thresh(
        marker = "CD45",
        tube = 1, alpha_thresh = fcs$opt$alpha,
        rawdata = rawd
      )
    }
  )


  #### Filter Cells

  ## ----loop-use-threshold-CD45-----------------------------------------------------------------------------
  filt$amount$cd45 <- lapply(1:length(filt$obj$cd45), function(i) {
    filter(fcs$clean[[1]][[2]][[i]], filt$obj$cd45[[i]]) %>%
      summary()
  })

  filt$pos$cd45 <- lapply(1:length(filt$obj$cd45), function(i) {
    Subset(fcs$clean[[1]][[2]][[i]], filt$obj$cd45[[i]])
  })



  ### CD19
  #### Threshold CD19-positive cells

  ## ----loop-threshold-CD19---------------------------------------------------------------------------------
  if (verbose) message("Gating for CD19")
  filt$obj$cd19 <- fsApply(fcs$clean[[1]][[1]], function(rawd) {
    thresh(
      marker = "CD19",
      tube = 1,
      alpha_thresh = fcs$opt$alpha,
      rawdata = rawd
    )
  })


  #### Filter Cells

  ## ----loop-use-threshold-CD19-----------------------------------------------------------------------------
  filt$amount$cd19 <- lapply(1:length(filt$obj$cd19), function(i) {
    filter(fcs$clean[[1]][[2]][[i]], filt$obj$cd19[[i]]) %>%
      summary()
  })

  filt$tubes$all <- lapply(rep("list", 2), new)
  filt$tubes$all[[1]] <- lapply(1:length(filt$obj$cd19), function(i) {
    Subset(fcs$clean[[1]][[2]][[i]], filt$obj$cd19[[i]])
  })


  ## ----loop-use-threshold-CD45posCD19----------------------------------------------------------------------
  filt$amount$cd45_cd19 <- lapply(1:length(filt$obj$cd19), function(i) {
    filter(filt$pos$cd45[[i]], filt$obj$cd19[[i]]) %>%
      summary()
  })

  filt$tubes$cd45pos <- lapply(rep("list", 2), new)
  filt$tubes$cd45pos[[1]] <- lapply(1:length(filt$obj$cd19), function(i) {
    Subset(filt$pos$cd45[[i]], filt$obj$cd19[[i]])
  })


  #### Define Quantile for Lambda/Kappa and CD4/CD8

  ## ----loop-quantile-kappa/lambda--------------------------------------------------------------------------
  # fcs$opt$alpha2 <- c(
  #   1-10^(-2),
  #   1-5*10^(-2),
  #   1-10^(-1)
  # )

  fcs$opt$alpha2 <- fcs$opt$alpha
  fcs$opt$alpha2



  #### Filter CD19-positive Lambda-negative

  ## ----loop-build-threshold-lambda-------------------------------------------------------------------------
  if (verbose) message("Gating for LC")
  filt$obj$lambda <- fsApply(fcs$clean[[1]][[1]], function(rawd) {
    thresh(
      marker = "Lambda",
      tube = 1,
      alpha_thresh = fcs$opt$alpha2,
      rawdata = rawd
    )
  })



  #### Filter CD19-positive Kappa-negative

  ## ----loop-build-threshold-kappa--------------------------------------------------------------------------
  filt$obj$kappa <- fsApply(fcs$clean[[1]][[1]], function(rawd) {
    thresh(
      marker = "Kappa",
      tube = 1,
      alpha_thresh = fcs$opt$alpha2,
      rawdata = rawd
    )
  })



  #### Filter CD19+/Kappa-/Lambda+

  ## ----loop-use-threshold-Lambda---------------------------------------------------------------------------
  filt$amount$lambda <- lapply(1:length(filt$tubes$all[[1]]), function(i) {
    filter(
      filt$tubes$all[[1]][[i]],
      filt$obj$lambda[[i]] & !filt$obj$kappa[[i]]
    ) %>%
      summary()
  })

  filt$pos$lambda <- lapply(1:length(filt$tubes$all[[1]]), function(i) {
    Subset(
      filt$tubes$all[[1]][[i]],
      filt$obj$lambda[[i]] & !filt$obj$kappa[[i]]
    )
  })


  ## ----loop-use-threshold-CD45pos-Lambda-------------------------------------------------------------------
  filt$amount$cd45_lambda <- lapply(1:length(filt$tubes$all[[1]]), function(i) {
    filter(
      filt$tubes$cd45pos[[1]][[i]],
      filt$obj$lambda[[i]] & !filt$obj$kappa[[i]]
    ) %>%
      summary()
  })

  filt$pos$cd45_lambda <- lapply(1:length(filt$tubes$all[[1]]), function(i) {
    Subset(
      filt$tubes$cd45pos[[1]][[i]],
      filt$obj$lambda[[i]] & !filt$obj$kappa[[i]]
    )
  })


  #### Filter CD19+/Lambda-/Kappa+

  ## ----loop-use-threshold-Kappa----------------------------------------------------------------------------
  filt$amount$kappa <- lapply(1:length(filt$tubes$all[[1]]), function(i) {
    filter(
      filt$tubes$all[[1]][[i]],
      filt$obj$kappa[[i]] & !filt$obj$lambda[[i]]
    ) %>%
      summary()
  })

  filt$pos$kappa <- lapply(1:length(filt$tubes$all[[1]]), function(i) {
    Subset(
      filt$tubes$all[[1]][[i]],
      filt$obj$kappa[[i]] & !filt$obj$lambda[[i]]
    )
  })


  ## ----loop-use-threshold-CD45pos-Kappa--------------------------------------------------------------------
  filt$amount$cd45_kappa <- lapply(1:length(filt$tubes$all[[1]]), function(i) {
    filter(
      filt$tubes$cd45pos[[1]][[i]],
      filt$obj$kappa[[i]] & !filt$obj$lambda[[i]]
    ) %>%
      summary()
  })

  filt$pos$cd45_kappa <- lapply(1:length(filt$tubes$all[[1]]), function(i) {
    Subset(
      filt$tubes$cd45pos[[1]][[i]],
      filt$obj$kappa[[i]] & !filt$obj$lambda[[i]]
    )
  })


  ### CD3
  #### Build Thresholds

  ## ----loop-build-threshold-CD3----------------------------------------------------------------------------
  if (verbose) message("Gating for CD3")
  filt$obj$cd3 <- fsApply(fcs$clean[[1]][[1]], function(rawd) {
    thresh(
      marker = "CD3",
      tube = 2,
      alpha_thresh = fcs$opt$alpha,
      rawdata = rawd
    )
  })


  #### Filter Cells

  ## ----loop-use-threshold-CD3------------------------------------------------------------------------------
  filt$amount$cd3 <- lapply(1:length(filt$obj$cd3), function(i) {
    filter(fcs$clean[[1]][[3]][[i]], filt$obj$cd3[[i]]) %>%
      summary()
  })

  filt$tubes$all[[2]] <- lapply(1:length(filt$obj$cd3), function(i) {
    Subset(fcs$clean[[1]][[3]][[i]], filt$obj$cd3[[i]])
  })


  #### Filter CD4-positive

  ## ----loop-build-threshold-CD4----------------------------------------------------------------------------
  if (verbose) message("Gating for CD4/CD8")
  filt$obj$cd4 <- fsApply(fcs$clean[[1]][[1]], function(rawd) {
    thresh(
      marker = "CD4",
      tube = 2,
      alpha_thresh = fcs$opt$alpha,
      rawdata = rawd
    )
  })



  #### Filter CD8-positive

  ## ----loop-build-threshold-CD8----------------------------------------------------------------------------
  filt$obj$cd8 <- fsApply(fcs$clean[[1]][[1]], function(rawd) {
    thresh(
      marker = "CD8",
      tube = 2,
      alpha_thresh = fcs$opt$alpha,
      rawdata = rawd
    )
  })



  #### Filter CD3+/CD8-/CD4+

  ## ----loop-use-threshold-CD4------------------------------------------------------------------------------
  filt$amount$cd4 <- lapply(1:length(filt$tubes$all[[2]]), function(i) {
    filter(filt$tubes$all[[2]][[i]], filt$obj$cd4[[i]] & !filt$obj$cd8[[i]]) %>%
      summary()
  })

  filt$pos$cd4 <- lapply(1:length(filt$tubes$all[[2]]), function(i) {
    Subset(filt$tubes$all[[2]][[i]], filt$obj$cd4[[i]] & !filt$obj$cd8[[i]])
  })


  #### Filter CD19+/CD4-/CD8+

  ## ----loop-use-threshold-CD8------------------------------------------------------------------------------
  filt$amount$cd8 <- lapply(1:length(filt$tubes$all[[2]]), function(i) {
    filter(filt$tubes$all[[2]][[i]], filt$obj$cd8[[i]] & !filt$obj$cd4[[i]]) %>%
      summary()
  })

  filt$pos$cd8 <- lapply(1:length(filt$tubes$all[[2]]), function(i) {
    Subset(filt$tubes$all[[2]][[i]], filt$obj$cd8[[i]] & !filt$obj$cd4[[i]])
  })


  ## QC
  ### How many cells are CD19- and CD3-positive?

  ## ----loop-CD19-pos/CD3-pos-------------------------------------------------------------------------------
  sapply(1:length(fcs$clean[[1]][[3]]), function(i) {
    (filter(fcs$clean[[1]][[3]][[i]], filt$obj$cd3[[i]] * filt$obj$cd19[[i]]) %>%
       summary())$p
  }) %>% summary()
}


#' Generate a matrix from flow cytometry data
#'
#' @param fcs diagnFCS object with non-empty slots "clean" and "filt"
#' @param directory character(1), path to save output to, checked for existence
#' @param gating_method character(1), Choice of "mindens"
#' @param dummy Logical(1), Generate Dummy-Variables?
#' @param id folder name of output folder, generated if not existent
#' @param verbose logical(1), Should the function output progress messages
#'
#' @details
#' Calls upon ..., ... ,... to generate a matrix from the flow cytometry files
#' provided in the slot "clean" and "filt". The function fails if "clean" is
#' empty and is designed to be used in conjunction with [preprocess()]
#' and [gate()]. The matrix is saved in a slot named "mat".
#'
#' The folder specified in id can be identical to the one specified in
#' [preprocess()] and [gate()], which might be a good idea
#' to keep a clear folder structure. The wrapper [process()]
#' implements this.
#'
#' @return diagnFCS object
#' @export
#'
generate_mat <- function(fcs, directory, gating_method, dummy,
                         id, verbose = FALSE) {

  ## Create test statistics
  ### Test over all Cells

  ## ----test-bnhl-bin---------------------------------------------------------------------------------------
  if (verbose) message("Generating Test Statistics for all cells")

  methods <- c("kolmsmir")
  fcs$test$all <-
    matrix(
      nrow = length(fcs$data[[1]]),
      ncol = (ncol(
        fcs$data[[1]][[1]]
      ) * (length(fcs$data) -
             sum(stringr::str_detect(
               names(fcs$data), "contr"
             ))) *
        length(methods))
    )

  newcolnames <- list()
  tubenames <- stringr::str_subset(names(fcs$data), "contr",
                                   negate = TRUE
  )

  for (method in seq_along(methods)) {
    for (tube in seq_along(tubenames)) {
      for (sample in seq_along(fcs$data[[1]])) {
        channelnames <- fcs$data[names(fcs$data) %in%
                                   tubenames[[tube]]][[1]][[sample]] %>%
          parameters() %>%
          dplyr::pull("desc") %>%
          purrr::discard(is.na)
        for (channel in seq_along(channelnames)) {
          fcs$test$all[
            sample,
            channel + ((tube - 2) *
                         length(fcs$bin[[1]][[sample]])) +
              (method - 1) *
              (length(fcs$bin[[1]][[sample]]) +
                 (length(fcs$bin) - 2) *
                 (length(fcs$bin[[1]][[sample]])))
          ] <-
            ifelse(!is.na(fcs$lookup_matrix[channel, tube]),
                   ecdf_test(fcs$bin[[1]][[sample]][[channel]],
                             fcs$bin[[tube]][[sample]][[channel]],
                             method = methods[[method]]
                   ),
                   NA
            )
        }
      }
    }

    # Discard NA
    fcs$test$all[[dataset]] <-
      fcs$test$all[[dataset]][, !is.na(fcs$test$all[[dataset]][1, ])]

    # Generate new colnames
    newcolnames[[dataset]] <- fcs$lookup_matrix[[dataset]] %>%
      dplyr::select(-dplyr::one_of("channel")) %>%
      purrr::flatten() %>%
      stringr::str_replace("$", ".ks") # %>%
    # c(fcs$lookup_matrix[[dataset]] %>%
    # dplyr::select(-dplyr::one_of("channel"))%>%
    # purrr::flatten() %>%
    #   stringr::str_replace("$", ".ws"))

    colnames(fcs$test$all[[dataset]]) <- newcolnames[[dataset]][
      !is.na(newcolnames[[dataset]])
    ] %>%
      make.names() %>%
      stringr::str_replace("$", ".all") %>%
      stringr::str_replace("CD45.APC.H7", "CD45")

    fcs$test$all[[dataset]] <- fcs$test$all[[dataset]][, colnames(
      fcs$test$all[[dataset]]
    ) %>% unique()]
  }

  rm(methods, newcolnames, dataset, tube, sample, channel, tubenames)

  fcs$test$all[[1]] <- cbind(
    fcs$test$all[[1]],
    abs(fcs$test$all[[1]][, "Lambda.ks.all"] -
          fcs$test$all[[1]][, "Kappa.ks.all"])
  )
  colnames(fcs$test$all[[1]])[dim(fcs$test$all[[1]])[2]] <- "Lambda.Kappa.ks.all"

  # saveRDS(fcs$test$all, file.path(output_dir, "fcs", "test", "all.RDS"))
  #
  # fcs$test$all <- readRDS(file.path(output_dir, "fcs", "test", "all.RDS"))

  colnames(fcs$test$all[[1]])



  ### Test gated Cells (CD19+/CD3+)

  ## ----loop-test-subpopulations----------------------------------------------------------------------------
  if (verbose) message("Generating Test Statistics for gated populations")
  methods <- c("kolmsmir")
  fcs$test$tubes <- matrix(
    nrow = length(fcs$bin[[1]][[2]]),
    ncol = (sum(!is.na(fcs$lookup_matrix[[1]][, 2])) * 2 +
              sum(!is.na(fcs$lookup_matrix[[1]][, 3])) * 2) *
      length(methods)
  )

  for (method in seq_along(methods)) {
    for (dataset in seq_along(filt$bin_tubes)) {
      for (panel in seq_along(filt$bin_tubes[[dataset]])) {
        for (sample in seq_along(filt$bin_tubes[[dataset]][[panel]])) {
          for (channel in which(!is.na(fcs$lookup_matrix[[1]][, -1][, panel]))) {
            fcs$test$tubes[
              sample,
              which(
                which(
                  !is.na(fcs$lookup_matrix[[1]][, -1][, panel])
                ) %in%
                  channel
              ) +
                (panel - 1) *
                sum(
                  !is.na(fcs$lookup_matrix[[1]][, -1][, panel - 1])
                )
              +
                (dataset - 1) *
                (sum(!is.na(fcs$lookup_matrix[[1]][, 2])) +
                   sum(!is.na(fcs$lookup_matrix[[1]][, 3]))) +
                (method - 1) *
                (sum(!is.na(fcs$lookup_matrix[[1]][, 2])) * 2 +
                   sum(!is.na(fcs$lookup_matrix[[1]][, 3])) * 2)
            ] <-
              ecdf_test(fcs$bin[[1]][[1]][[sample]][[channel]],
                        filt$bin_tubes[[dataset]][[panel]][[sample]][[channel]],
                        method = methods[[method]]
              ) %>%
              tidyr::replace_na(0)
          }
        }
      }
    }
  }

  newcolnames <- fcs$lookup_matrix[[1]] %>%
    dplyr::select(-dplyr::one_of("channel")) %>%
    dplyr::mutate(tube1 = stringr::str_replace(.data$tube1, "$", "_CD19")) %>%
    dplyr::mutate(tube2 = stringr::str_replace(.data$tube2, "$", "_CD3")) %>%
    purrr::flatten()

  colnames(fcs$test$tubes) <-
    newcolnames[!is.na(newcolnames)] %>%
    c(newcolnames[!is.na(newcolnames)] %>%
        stringr::str_replace("$", "_CD45")) %>%
    stringr::str_replace("$", ".ks") %>%
    # c(
    #   newcolnames[!is.na(newcolnames)] %>%
    #     c(newcolnames[!is.na(newcolnames)] %>%
    #         stringr::str_replace("$", "_CD45")) %>%
    #     stringr::str_replace("$", ".ws")
    #   ) %>%
    make.names()

  fcs$test$tubes <-
    fcs$test$tubes[, !stringr::str_detect(
      colnames(fcs$test$tubes),
      ".*(CD3_CD3)|(CD19_CD19)|(CD45_).*"
    )]

  rm(newcolnames, dataset, panel, sample, channel)

  head(fcs$test$tubes)



  ## Lab Results
  ### Explore Available Parameters

  ## ----load-matrix-lab-------------------------------------------------------------------------------------
  # ...


  ## ----NA-management-lab-----------------------------------------------------------------------------------
  # ...



  ## Conjoin Parameters to mod$training Matrix

  ## ----conjoin-results-from-looped-workflow----------------------------------------------------------------
  # Generate Lambda-Kappa-Ratio
  if (verbose) message("Generate dummy variables")
  lambda_kappa_diff <- function(x, y) {
    (x$true - y$true)
  }

  lambda_kappa_rat <- function(x, y) {
    log(x$true + 1) - log(y$true + 1)
  }

  # Create mod$training matrix
  mod <- list()
  mod$train$raw <-
    # metrics for CD19-/Cd3-pos. cells
    fcs$test$tubes %>%
    # Count of gated cells
    cbind(
      tibble::tibble(
        CD19.perc = sapply(filt$amount$cd19, function(x) x$p),
        CD19_CD45.perc = sapply(filt$amount$cd45_cd19, function(x) x$p),
        CD3.perc = sapply(filt$amount$cd3, function(x) x$p),
        CD4.perc = sapply(filt$amount$cd4, function(x) x$p),
        CD8.perc = sapply(filt$amount$cd8, function(x) x$p),
        Kappa.perc = sapply(filt$amount$kappa, function(x) x$p),
        Kappa_CD45.perc = sapply(filt$amount$cd45_kappa, function(x) x$p),
        Lambda.perc = sapply(filt$amount$lambda, function(x) x$p),
        Lambda_CD45.perc = sapply(filt$amount$cd45_lambda, function(x) x$p),
        CD45.perc = sapply(filt$amount$cd45, function(x) x$p),
        # Dummy Variables
        # CD4-CD8-Ratio
        CD4.CD8 = sapply(
          1:length(filt$amount$cd4),
          function(x) {
            (filt$amount$cd4[[x]]$true + 1) /
              (filt$amount$cd8[[x]]$true + 1)
          }
        ),
        # CD4-CD8-Ratio
        CD4.CD8.log = sapply(
          1:length(filt$amount$cd4),
          function(x) {
            log(filt$amount$cd4[[x]]$true + 1) -
              log(filt$amount$cd8[[x]]$true + 1)
          }
        ),
        # Lambda*Kappa (Light Chain Expression)
        LambdaXKappa = mapply(
          function(x, y) {
            x$true * y$true
          },
          filt$amount$kappa,
          filt$amount$lambda
        ),
        # Log Lambda*Kappa (Light Chain Expression)
        LambdaXKappa.log = mapply(
          function(x, y) {
            log(x$true * y$true + 1)
          },
          filt$amount$kappa,
          filt$amount$lambda
        ),
        # Lambda+Kappa (Light Chain Expression)
        LambdaPKappa = mapply(
          function(x, y) {
            x$true + y$true
          },
          filt$amount$kappa,
          filt$amount$lambda
        ),
        # Log Lambda+Kappa (Light Chain Expression)
        LambdaPKappa.log = mapply(
          function(x, y) {
            log(x$true + y$true + 1)
          },
          filt$amount$kappa,
          filt$amount$lambda
        ),
        # Lambda-Kappa-Diff. (Light Chain Restriction)
        Lambda.Kappa.abs = mapply(
          lambda_kappa_diff,
          filt$amount$kappa,
          filt$amount$lambda
        ) %>%
          abs(),
        # Lambda-Kappa-Diff. (Light Chain Restriction)
        Lambda.Kappa.squ = mapply(
          lambda_kappa_diff,
          filt$amount$kappa,
          filt$amount$lambda
        ) %>%
          `^`(2),
        # Lambda-Kappa-Diff. (Light Chain Restriction)
        Lambda.Kappa.log = mapply(
          lambda_kappa_diff,
          filt$amount$kappa,
          filt$amount$lambda
        ) %>%
          `^`(2) %>%
          `+`(1) %>%
          log(),
        # Lambda-Kappa-Rat. (Light Chain Restriction)
        Lambda.Kappa.rat.abs = mapply(
          lambda_kappa_rat,
          filt$amount$kappa,
          filt$amount$lambda
        ) %>%
          abs(),
        # Lambda-Kappa-Rat. (Light Chain Restriction)
        Lambda.Kappa.rat.squ = mapply(
          lambda_kappa_rat,
          filt$amount$kappa,
          filt$amount$lambda
        ) %>%
          `^`(2),
        # Lambda-Kappa-Ratio
        Lambda.Kappa_CD45.abs = mapply(
          lambda_kappa_diff,
          filt$amount$cd45_kappa,
          filt$amount$cd45_lambda
        ) %>%
          abs(),
        # Lambda-Kappa-Ratio
        Lambda.Kappa_CD45.squ = mapply(
          lambda_kappa_diff,
          filt$amount$cd45_kappa,
          filt$amount$cd45_lambda
        ) %>%
          `^`(2),
        # Lambda-Kappa-Ratio
        Lambda.Kappa_CD45.log = mapply(
          lambda_kappa_diff,
          filt$amount$cd45_kappa,
          filt$amount$cd45_lambda
        ) %>%
          `^`(2) %>%
          `+`(1) %>%
          log(),
        # Lambda-Kappa-Rat. (Light Chain Restriction)
        Lambda.Kappa_CD45.rat.abs = mapply(
          lambda_kappa_rat,
          filt$amount$cd45_kappa,
          filt$amount$cd45_lambda
        ) %>%
          abs(),
        # Lambda-Kappa-Rat. (Light Chain Restriction)
        Lambda.Kappa_CD45.rat.squ = mapply(
          lambda_kappa_rat,
          filt$amount$cd45_kappa,
          filt$amount$cd45_lambda
        ) %>%
          `^`(2)
      )
    ) %>%
    as.matrix() %>%
    # metrics over all cells
    cbind(fcs$test$all[[1]][])

  if (!dir.exists(file.path(output_dir, "mod", "train"))) {
    message(paste(
      "Creating folder",
      file.path(output_dir, "mod", "train")
    ))
    dir.create(file.path(output_dir, "mod", "train"), recursive = TRUE)
  }
  saveRDS(mod$train$raw, file.path(output_dir, "mod", "train", "raw.RDS"))
  if (verbose) message("Done!")
  mod$train$raw %>% colnames()


  # Distribution of variables

  ## ----scatter-plots---------------------------------------------------------------------------------------
  # ...
}

#' Generate a hyperparameter grid
#'
#' The expand.grid call is trivial, the main work consists of filtering out
#' irrelevant rows.
#'
#' @details After the expand.grid call, the function filters out multiple rows
#' distinct in hyperparameters to QC methods set FALSE. The function generates a
#' distinct hash for each row, but also assigns hashes only distinct for the
#' preprocessing modalities (id_preproc). QC_doub == TRUE and QC_doub2 == TRUE
#' are mutually exclusive.
#'
#' Currently expects the parameters QC_doub, QC_doub2 and gating_method.
#'
#' @return A tibble
#' @export
#'
create_grid <- function(...){
  hyperpar_grid <- expand.grid(rlang::list2(...)) %>%
    # Filtering out effective doublets
    # when providing different hyperparameters here we'd also filter out different
    # hyperparameters when their parameter is FALSE
    dplyr::filter(!(QC_doub & QC_doub2)) %>%
    dplyr::distinct() %>%
    # Generating an ID column
    dplyr::rowwise() %>%
    dplyr::mutate(id = paste0(dplyr::across(), collapse = "") %>%
             digest::digest(algo = "xxhash32"),
           id_preproc = paste0(dplyr::across(
             c(gating_method,
               dplyr::starts_with("QC_"),
               dplyr::starts_with("alpha_"))
           ), collapse = "") %>%
             digest::digest(algo = "xxhash32")) %>%
    dplyr::ungroup()
  if(length(hyperpar_grid$id) !=
     length(unique(hyperpar_grid$id))) stop("Hash Collision")
  message("Unique Preprocessing IDs / all IDs: ", length(unique(hyperpar_grid$id_preproc)) /
            length(hyperpar_grid$id_preproc) * 100, "%")

  id_preproc2 <- hyperpar_grid %>%
    dplyr::mutate(preproc =
             apply(dplyr::across(c(gating_method,
                            starts_with("QC_"),
                            starts_with("alpha_"))),
                   1, toString)
    ) %>%
    dplyr::group_by(preproc) %>%
    dplyr::mutate(id_preproc2 = id[1]) %>%
    dplyr::distinct(id_preproc2, .keep_all = TRUE) %>%
    dplyr::ungroup() %>%
    dplyr::pull(id_preproc2)

  if(length(id_preproc2) !=
     length(unique(hyperpar_grid$id_preproc))) stop("Hash Collision")

  return(hyperpar_grid)
}

#' Central Wrapper function for processing
#'
#' @return diagnFCS object
#' @export
#'
#' @details
#' Calls [preprocess()], [gate()] and [generate_mat()]
#'
process <- function(fcs, directory) {
  # TODO Generate / Use Hyperparameter Grid in this function
  # Own function for grid creation / grids as a parameter?
  # preprocess(fcs, directory, id, QC_methods,
  #            own_functions = FALSE, verbose = TRUE, ...)
}
