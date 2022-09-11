#' Wrapper for various flow cytometry gating functions
#'
#' @param fcs diagnFCS object with non-empty slot "clean"
#' @param gate_method Gating Function evaluated by [thresh()]
#' @param ... Parameters passed to [thresh()],
#' @param directory character(1), path to save output to, checked for existence,
#'   defaults to `file.path(fcs$dir, fcs$id$preprocess)`
#' @param id Folder name of output folder, folder generated if not existent,
#'   defaults to `gate_method`, saved to `fcs$id$gate` concatenated with the
#'   parameters passed to [thresh()]
#' @param QC_plots Visualize every performed gating step
#' @param save logical(1), Saved to `file.path(fcs$dir, fcs$id$preprocess, id)`
#'   Y/N
#' @param load logical(1), Load data from
#' `file.path(fcs$dir, fcs$id$preprocess, id)`
#' if it exists Y/N
#' @param verbose logical(1), Display progress messages Y/N
#' @param progressbar logical(1), Display a progress bar Y/N
#'
#' @details Gated subpopulations are saved in `fcs$filt$tubes` and
#'   `fcs$filt$pos`, filter objects in `fcs$filt$obj`
#'
#'   The folder specified in id can be identical to the one specified in
#'   [preprocess()], which might be a good idea to keep a clear folder
#'   structure. The wrapper [run_diagnFlow()] implements this.
#'
#' @return diagnFCS object
#' @export
gate <- function(fcs, gate_method = NULL, ...,
                 directory = NULL, id = NULL, QC_plots = FALSE,
                 verbose = TRUE, progressbar = FALSE,
                 load = TRUE, save = TRUE) {

  # Gating modality
  if(is.null(gate_method)){
    gate_method <- "none"
  } else if (gate_method != "none") {
    if (length(gate_method) != 1 |
        !gate_method[[1]] %in% c(
          "quantile", "norm2", "mindens",
          "tail", "mindens2", "flowclust1d",
          "tailstained"
        )) {
      stop(paste0(
        "'",
        paste0(gate_method, collapse = "', '"),
        "'", " is not a valid gating method."
      ))
    }
    if (verbose) message("Using gating method \"", gate_method, "\"")
  }

  # Checking the output folder
  # Bare minimum of bad value handling
  # Directory
  if (!is.null(directory)) {
    stopifnot(length(directory) == 1)
    stopifnot(dir.exists(directory))
    directory <- path.expand(directory)
  } else {
    stopifnot(!is.null(fcs$dir), !is.null(fcs$id$preprocess))
    directory <- file.path(fcs$dir, fcs$id$preprocess)
  }

  # ID
  id_param_col <- params2string(rlang::dots_list(...))

  if (!is.null(id)) {
    if (is.numeric(id)) id <- as.character(id)
    stopifnot(is.character(id) && length(id) == 1)
    fcs$id$gate <- file.path(id, id_param_col)

    if(gate_method == "none") fcs$id$gate <- "none"
  } else {
    fcs$id$gate <- file.path(gate_method, id_param_col)

    if(gate_method == "none") fcs$id$gate <- "none"

    if(load | save) {
      fcs$id$gate <- create_id(id_string = fcs$id$gate,
                               directory = directory,
                               category = "gate",
                               verbose = verbose)
    }
  }

  # Create directory for downstream output
  output_dir <- file.path(directory, fcs$id$gate)

  if (save & !dir.exists(file.path(output_dir))) {
    dir.create(file.path(output_dir), recursive = TRUE)
  }

  # --------- Finally exiting if no gate_method was NULL intially ------
  if(gate_method == "none"){
    message("Not gating data as gate_method is NULL")
    return(fcs)}

  if (QC_plots & !dir.exists(file.path(output_dir, "filt", "QC_plots"))) {
    dir.create(file.path(output_dir, "filt", "QC_plots"), recursive = TRUE)
  }

  if (load & file.exists(file.path(output_dir, "filt.RDS"))) {
    if (verbose) message("Reading in previously saved gated data")
    fcs$filt <- readRDS(file.path(output_dir, "filt.RDS"))
  } else if (!load | !file.exists(file.path(output_dir, "filt.RDS"))) {
    if (!file.exists(file.path(output_dir, "filt.RDS"))) {
      message("No previously saved gated data")
    } else if (!load) {
      message("Not loading previously saved gated data")
    }

    # Gating
    # # ----loop-choose-quantile---------------------------------------------------
    # if (!is.null(alpha$gate)) {
    #   warning("Please use alpha$quantiles instead of alpha$gate.")
    #   message("Replacing parameter quantiles", quantiles, "with alpha$gate")
    #   quantiles <- alpha$gate
    # } else if (!is.null(alpha$quantiles)) {
    #   message(
    #     "Replacing parameter quantiles", quantiles,
    #     "with alpha$quantiles"
    #   )
    #   quantiles <- alpha$quantiles
    # }
    # if (!is.null(alpha$gaterange)) {
    #   message(
    #     "Replacing parameter gaterange", gaterange,
    #     "with alpha$gaterange"
    #   )
    #   gaterange <- alpha$gaterange
    # }
    #
    # if (verbose) {
    #   message(
    #     "Quantiles used for Quantile Gating: ",
    #     paste(sort(quantiles), collapse = ", ")
    #   )
    #   message(
    #     "Gate Range used for other gating: ",
    #     paste(sort(gaterange), collapse = ", ")
    #   )
    # }



    ## Threshold CD19-positive cells in tube 1
    if (verbose) message("Gating for CD19 in tube 1")

    ### ----loop-threshold-CD19--------------------------------------------------
    thresh_warnings <- NULL
    warn_handler <- function(w) {
      thresh_warnings <<- c(thresh_warnings, list(w))
      invokeRestart("muffleWarning")
    }
    if (is.null(fcs$filt$obj$tubes)) {
      fcs$filt$obj$tubes <- list()
      fcs$filt$obj$tubes[[2]] <- list()
      fcs$filt$obj$tubes[[3]] <- list()
    }
    fcs$filt$obj$tubes[[2]]$CD19 <- withCallingHandlers(
      {
        mapply(function(sample_names, rawdata, data) {
          thresh(
            marker = "CD19",
            tubepos = 2,
            ...,
            gate_method = gate_method,
            rawdata = rawdata,
            data = data
          ) %>%
            return()
        },
        flowCore::sampleNames(fcs$clean[[1]]),
        rawdata = fcs$clean[[1]],
        data = fcs$clean[[2]], SIMPLIFY = FALSE
        )
      },
      warning = warn_handler
    )

    ### ----loop-use-threshold-CD19----------------------------------------------
    fcs$filt$tubes <- lapply(rep("list", length(fcs$clean)), new)

    fcs$filt$tubes[[1]] <- fcs$clean[[1]]
    if (progressbar) pb <- utils::txtProgressBar(min = 0, max = length(fcs$clean[[1]]), style = 3)
    fcs$filt$tubes[[2]] <- mapply(
      function(data, filt) {
        if (progressbar) utils::setTxtProgressBar(pb, utils::getTxtProgressBar(pb) + 1)
        flowCore::Subset(data, filt)
      },
      fcs$clean[[2]],
      fcs$filt$obj$tubes[[2]]$CD19,
      SIMPLIFY = FALSE
    ) %>%
      as("flowSet")
    if (progressbar) close(pb)

    if (is.null(fcs$filt$amount)) {
      fcs$filt$amount <- tibble::tibble(.rows = length(fcs$clean[[2]]))
    }
    if (is.null(fcs$filt$perc)) {
      fcs$filt$perc <- tibble::tibble(.rows = length(fcs$clean[[2]]))
    }

    fcs$filt$amount[, "cd19"] <- mapply(function(pos, al) nrow(pos),
                                        pos = fcs$filt$tubes[[2]],
                                        al = fcs$clean[[2]], USE.NAMES = FALSE
    )
    fcs$filt$perc[, "cd19"] <- mapply(function(pos, al) nrow(pos) / nrow(al),
                                      pos = fcs$filt$tubes[[2]],
                                      al = fcs$clean[[2]], USE.NAMES = FALSE
    )

    if (QC_plots) {
      grDevices::pdf(file.path(output_dir, "filt", "QC_plots", paste0(
        names(fcs[["clean"]])[[2]],
        "_", "FSC.A", "_", "CD19", ".pdf"
      )),
      onefile = TRUE, paper = "a4r", width = 11, height = 8
      )
      create_QCplot(
        fcs = fcs, chan_x = "FSC.A", chan_y = "CD19",
        tube_pos_unstained = 1,
        tube_pos_stained = 2,
        filter_names = "CD19", align_scales = FALSE,
        transform = TRUE, slot_in = "clean",
        dens_y = TRUE, dens_x = TRUE, geomrug = TRUE,
        verbose = verbose, exclude_n_cells = 15,
        print_plots = TRUE
      )
      grDevices::dev.off()
    }


    #### Define Quantile for Lambda/Kappa and CD4/CD8

    ## ----loop-quantile-kappa/lambda-------------------------------------------
    # quantiles2 <- c(
    # 1-10^(-2),
    # 1-5*10^(-2),
    # 1-10^(-1)
    # )

    # Keeo same alpha for Kappa/Lambda
    # quantiles2 <- quantiles
    # quantiles2



    #### fcs$filter CD19-positive Lambda-negative

    ## ----loop-build-threshold-lambda-------------------------------------------------------------------------
    if (verbose) message("Gating for LC")
    fcs$filt$obj$tubes[[2]]$Lambda <- withCallingHandlers(
      {
        mapply(function(sample_names, rawdata, data) {
          thresh(
            marker = "Lambda",
            tubepos = 2,
            ...,
            gate_method = gate_method,
            rawdata = rawdata,
            data = data
          ) %>%
            return()
        },
        flowCore::sampleNames(fcs$clean[[1]]),
        rawdata = fcs$clean[[1]],
        data = fcs$filt$tubes[[2]],
        SIMPLIFY = FALSE
        )
      },
      warning = warn_handler
    )



    #### fcs$filter CD19-positive Kappa-negative

    ## ----loop-build-threshold-kappa--------------------------------------------------------------------------

    fcs$filt$obj$tubes[[2]]$Kappa <-
      withCallingHandlers(
        {
          mapply(function(sample_names, rawdata, data) {
            thresh(
              marker = "Kappa",
              tubepos = 2,
              ...,
              gate_method = gate_method,
              rawdata = rawdata,
              data = data
            ) %>%
              return()
          },
          flowCore::sampleNames(fcs$clean[[1]]),
          rawdata = fcs$clean[[1]],
          data = fcs$filt$tubes[[2]],
          SIMPLIFY = FALSE
          )
        },
        warning = warn_handler
      )



    #### fcs$filter CD19+/Kappa-/Lambda+

    ## ----loop-use-threshold-Lambda---------------------------------------------------------------------------

    if (progressbar) pb <- utils::txtProgressBar(min = 0, max = length(fcs$clean[[1]]), style = 3)
    fcs$filt$pos$lambda <- mapply(
      function(data, filt, filt2) {
        if (progressbar) utils::setTxtProgressBar(pb, utils::getTxtProgressBar(pb) + 1)
        flowCore::Subset(
          data,
          filt & !filt2
        )
      },
      fcs$filt$tubes[[2]],
      fcs$filt$obj$tubes[[2]]$Lambda,
      fcs$filt$obj$tubes[[2]]$Kappa,
      SIMPLIFY = FALSE
    )
    if (progressbar) close(pb)

    fcs$filt$amount[, "lambda"] <- mapply(function(pos, al) nrow(pos),
                                          pos = fcs$filt$pos$lambda,
                                          al = fcs$filt$tubes[[2]], USE.NAMES = FALSE
    )
    fcs$filt$perc[, "lambda"] <- mapply(function(pos, al) nrow(pos) / nrow(al),
                                        pos = fcs$filt$pos$lambda,
                                        al = fcs$filt$tubes[[2]], USE.NAMES = FALSE
    )

    #### fcs$filter CD19+/Lambda-/Kappa+

    if (progressbar) pb <- utils::txtProgressBar(min = 0, max = length(fcs$clean[[1]]), style = 3)
    fcs$filt$pos$kappa <- mapply(
      function(data, filt, filt2) {
        if (progressbar) utils::setTxtProgressBar(pb, utils::getTxtProgressBar(pb) + 1)
        flowCore::Subset(
          data,
          !filt & filt2
        )
      },
      fcs$filt$tubes[[2]],
      fcs$filt$obj$tubes[[2]]$Lambda,
      fcs$filt$obj$tubes[[2]]$Kappa,
      SIMPLIFY = FALSE
    )
    if (progressbar) close(pb)

    fcs$filt$amount[, "kappa"] <- mapply(function(pos, al) nrow(pos),
                                         pos = fcs$filt$pos$kappa,
                                         al = fcs$filt$tubes[[2]], USE.NAMES = FALSE
    )
    fcs$filt$perc[, "kappa"] <- mapply(function(pos, al) nrow(pos) / nrow(al),
                                       pos = fcs$filt$pos$kappa,
                                       al = fcs$filt$tubes[[2]], USE.NAMES = FALSE
    )


    ### CD3 in tube 2
    if (verbose) message("Gating for CD3 in tube 2")

    ## ----loop-build-threshold-CD3----------------------------------------------------------------------------

    fcs$filt$obj$tubes[[3]]$CD19 <- withCallingHandlers(
      {
        mapply(function(sample_names, rawdata, data) {
          thresh(
            marker = "CD19",
            tubepos = 3,
            ...,
            gate_method = gate_method,
            rawdata = rawdata,
            data = data
          ) %>%
            return()
        },
        flowCore::sampleNames(fcs$clean[[1]]),
        rawdata = fcs$clean[[1]],
        data = fcs$clean[[3]], SIMPLIFY = FALSE
        )
      },
      warning = warn_handler
    )

    fcs$filt$obj$tubes[[3]]$CD3 <-
      withCallingHandlers(
        {
          mapply(function(sample_names, rawdata, data) {
            thresh(
              marker = "CD3",
              tubepos = 3,
              ...,
              gate_method = gate_method,
              rawdata = rawdata,
              data = data
            ) %>%
              return()
          },
          flowCore::sampleNames(fcs$clean[[1]]),
          rawdata = fcs$clean[[1]],
          data = fcs$clean[[3]],
          SIMPLIFY = FALSE
          )
        },
        warning = warn_handler
      )


    #### fcs$filter Cells

    ## ----loop-use-threshold-CD3------------------------------------------------------------------------------

    if (progressbar) pb <- utils::txtProgressBar(min = 0, max = length(fcs$clean[[1]]), style = 3)
    fcs$filt$tubes[[3]] <- mapply(function(data, filt) {
      if (progressbar) utils::setTxtProgressBar(pb, utils::getTxtProgressBar(pb) + 1)
      flowCore::Subset(data, filt)
    }, fcs$clean[[3]], fcs$filt$obj$tubes[[3]]$CD3) %>%
      as("flowSet")
    if (progressbar) close(pb)

    fcs$filt$amount[, "cd3"] <- mapply(function(pos, al) nrow(pos),
                                       pos = fcs$filt$tubes[[3]],
                                       al = fcs$clean[[3]], USE.NAMES = FALSE
    )
    fcs$filt$perc[, "cd3"] <- mapply(function(pos, al) nrow(pos) / nrow(al),
                                     pos = fcs$filt$tubes[[3]],
                                     al = fcs$clean[[3]], USE.NAMES = FALSE
    )

    if (QC_plots) {
      grDevices::pdf(file.path(output_dir, "filt", "QC_plots", paste0(
        names(fcs[["clean"]])[[3]],
        "_", "FSC.A", "_", "CD3", ".pdf"
      )),
      onefile = TRUE, paper = "a4r", width = 11, height = 8
      )
      create_QCplot(
        fcs = fcs, chan_x = "FSC.A", chan_y = "CD3",
        tube_pos_unstained = 1,
        tube_pos_stained = 3,
        filter_names = "CD3", align_scales = FALSE,
        transform = TRUE, slot_in = "clean",
        dens_y = TRUE, dens_x = TRUE, geomrug = TRUE,
        verbose = verbose, exclude_n_cells = 15,
        print_plots = TRUE
      )
      grDevices::dev.off()
    }


    if (QC_plots) {
      grDevices::pdf(file.path(output_dir, "filt", "QC_plots", paste0(
        names(fcs[["clean"]])[[2]],
        "_", "CD19", "_", "CD3", ".pdf"
      )),
      onefile = TRUE, paper = "a4r", width = 11, height = 8
      )
      create_QCplot(
        fcs = fcs, chan_x = "CD19", chan_y = "CD3",
        tube_pos_unstained = 1,
        tube_pos_stained = 3,
        filter_names = c("CD19", "CD3"), align_scales = FALSE,
        transform = TRUE, slot_in = "clean",
        dens_y = TRUE, dens_x = TRUE, geomrug = TRUE,
        verbose = verbose, exclude_n_cells = 15,
        print_plots = TRUE
      )
      grDevices::dev.off()
    }


    #### fcs$filter CD4-positive

    ## ----loop-build-threshold-CD4----------------------------------------------------------------------------
    if (verbose) message("Gating for CD4/CD8")

    fcs$filt$obj$tubes[[3]]$CD4 <- withCallingHandlers(
      {
        mapply(function(sample_names, rawdata, data) {
          thresh(
            marker = "CD4",
            tubepos = 3,
            ...,
            gate_method = gate_method,
            rawdata = rawdata,
            data = data
          ) %>%
            return()
        },
        flowCore::sampleNames(fcs$clean[[1]]),
        rawdata = fcs$clean[[1]],
        data = fcs$filt$tubes[[3]],
        SIMPLIFY = FALSE
        )
      },
      warning = warn_handler
    )



    #### fcs$filter CD8-positive

    ## ----loop-build-threshold-CD8----------------------------------------------------------------------------

    fcs$filt$obj$tubes[[3]]$CD8 <- withCallingHandlers(
      {
        mapply(function(sample_names, rawdata, data) {
          thresh(
            marker = "CD8",
            tubepos = 3,
            ...,
            gate_method = gate_method,
            rawdata = rawdata,
            data = data
          ) %>%
            return()
        },
        flowCore::sampleNames(fcs$clean[[1]]),
        rawdata = fcs$clean[[1]],
        data = fcs$filt$tubes[[3]],
        SIMPLIFY = FALSE
        )
      },
      warning = warn_handler
    )



    #### fcs$filter CD3+/CD8-/CD4+

    ## ----loop-use-threshold-CD4------------------------------------------------------------------------------

    if (progressbar) pb <- utils::txtProgressBar(min = 0, max = length(fcs$clean[[1]]), style = 3)
    fcs$filt$pos$cd4 <- mapply(function(data, filt, filt2) {
      if (progressbar) utils::setTxtProgressBar(pb, utils::getTxtProgressBar(pb) + 1)
      flowCore::Subset(data, filt & !filt2)
    }, fcs$filt$tubes[[3]], fcs$filt$obj$tubes[[3]]$CD4, fcs$filt$obj$tubes[[3]]$CD8)
    if (progressbar) close(pb)

    fcs$filt$amount[, "cd4"] <- mapply(function(pos, al) nrow(pos),
                                       pos = fcs$filt$pos$cd4,
                                       al = fcs$filt$tubes[[3]], USE.NAMES = FALSE
    )
    fcs$filt$perc[, "cd4"] <- mapply(function(pos, al) nrow(pos) / nrow(al),
                                     pos = fcs$filt$pos$cd4,
                                     al = fcs$filt$tubes[[3]], USE.NAMES = FALSE
    )

    #### fcs$filter CD19+/CD4-/CD8+

    ## ----loop-use-threshold-CD8------------------------------------------------------------------------------


    if (progressbar) pb <- utils::txtProgressBar(min = 0, max = length(fcs$clean[[1]]), style = 3)
    fcs$filt$pos$cd8 <- mapply(function(data, filt, filt2) {
      if (progressbar) utils::setTxtProgressBar(pb, utils::getTxtProgressBar(pb) + 1)
      flowCore::Subset(data, !filt & filt2)
    }, fcs$filt$tubes[[3]], fcs$filt$obj$tubes[[3]]$CD4, fcs$filt$obj$tubes[[3]]$CD8)
    if (progressbar) close(pb)


    fcs$filt$amount[, "cd8"] <- mapply(function(pos, al) nrow(pos),
                                       pos = fcs$filt$pos$cd8,
                                       al = fcs$filt$tubes[[3]], USE.NAMES = FALSE
    )
    fcs$filt$perc[, "cd8"] <- mapply(function(pos, al) nrow(pos) / nrow(al),
                                     pos = fcs$filt$pos$cd8,
                                     al = fcs$filt$tubes[[3]], USE.NAMES = FALSE
    )

    if (QC_plots) {
      grDevices::pdf(file.path(output_dir, "filt", "QC_plots", paste0(
        names(fcs[["clean"]])[[3]],
        "_", "CD19", "_", "CD8", ".pdf"
      )),
      onefile = TRUE, paper = "a4r", width = 11, height = 8
      )
      create_QCplot(
        fcs = fcs, chan_x = "CD19", chan_y = "CD8",
        tube_pos_unstained = 1,
        tube_pos_stained = 3,
        filter_names = c("CD19", "CD3"),
        align_scales = FALSE,
        transform = TRUE, slot_in = "clean",
        dens_y = TRUE, dens_x = TRUE, geomrug = TRUE,
        verbose = verbose, exclude_n_cells = 0,
        print_plots = TRUE
      )
      grDevices::dev.off()
      grDevices::pdf(file.path(output_dir, "filt", "QC_plots", paste0(
        names(fcs[["clean"]])[[3]],
        "_", "CD19", "_", "CD4", ".pdf"
      )),
      onefile = TRUE, paper = "a4r", width = 11, height = 8
      )
      create_QCplot(
        fcs = fcs, chan_x = "CD19", chan_y = "CD4",
        tube_pos_unstained = 1,
        tube_pos_stained = 3,
        filter_names = c("CD19", "CD4"),
        align_scales = FALSE,
        transform = TRUE, slot_in = "clean",
        dens_y = TRUE, dens_x = TRUE, geomrug = TRUE,
        verbose = verbose, exclude_n_cells = 0,
        print_plots = TRUE
      )
      grDevices::dev.off()
    }


    if (length(fcs$clean) == 8) {
      ## Threshold CD19-positive cells in tube 3-6
      if (verbose) message("Gating for CD19 in tube 3-6")


      fcs$filt$tubes[[4]] <- fcs$clean[[4]]

      for (j in (3:6 + 2)) {
        ### ----loop-threshold-CD19--------------------------------------------------
        if (length(fcs$filt$obj$tubes) < j) fcs$filt$obj$tubes[[j]] <- list()
        fcs$filt$obj$tubes[[j]]$CD19 <- withCallingHandlers(
          {
            mapply(function(sample_names, rawdata, data) {
              thresh(
                marker = "CD19",
                tubepos = j,
                ...,
                gate_method = gate_method,
                rawdata = rawdata,
                data = data
              ) %>%
                return()
            },
            flowCore::sampleNames(fcs$clean[[4]]),
            rawdata = fcs$clean[[4]],
            data = fcs$clean[[j]],
            SIMPLIFY = FALSE
            )
          },
          warning = warn_handler
        )

        if (progressbar) pb <- utils::txtProgressBar(min = 0, max = length(fcs$clean[[1]]), style = 3)
        fcs$filt$tubes[[j]] <- mapply(function(data, filt) {
          if (progressbar) utils::setTxtProgressBar(pb, utils::getTxtProgressBar(pb) + 1)
          flowCore::Subset(data, filt)
        }, fcs$clean[[j]], fcs$filt$obj$tubes[[j]]$CD19) %>%
          as("flowSet")
        if (progressbar) close(pb)

        if (QC_plots) {
          grDevices::pdf(file.path(output_dir, "filt", "QC_plots", paste0(
            names(fcs[["clean"]])[[j]],
            "_", "FSC.A", "_", "CD19", ".pdf"
          )),
          onefile = TRUE, paper = "a4r", width = 11, height = 8
          )
          create_QCplot(
            fcs = fcs, chan_x = "FSC.A", chan_y = "CD19",
            tube_pos_unstained = 4,
            tube_pos_stained = j,
            filter_names = "CD19",
            align_scales = FALSE,
            transform = TRUE, slot_in = "clean",
            dens_y = TRUE, dens_x = TRUE, geomrug = TRUE,
            verbose = verbose, exclude_n_cells = 15,
            print_plots = TRUE
          )
          grDevices::dev.off()
        }
      }
    }

    # Naming
    names(fcs$filt$tubes) <- colnames(lookup_matrix)[1:length(fcs$filt$tubes)]

    for (i in 1:length(fcs$filt$tubes)) {
      flowCore::sampleNames(fcs$filt$tubes[[i]]) <- flowCore::sampleNames(fcs$clean[[i]])
    }

    # Summarise warnings
    if (!is.null(thresh_warnings)) {
      thesh_warning_messages <-
        sapply(thresh_warnings, function(wn) wn$message) %>%
        vctrs::vec_count()
      message(
        "! The calls to diagnFlow::thresh() produced ",
        length(thresh_warnings),
        " warnings !\n",
        apply(
          thesh_warning_messages, 1,
          function(ro) {
            paste0(ro[["count"]], " with message: ", "\"", ro[["key"]], "\"\n")
          }
        ), "\n",
        "Please refer to fcs$warnings$thresh for all original messages."
      )
      fcs$warnings$thresh <- c(fcs$warnings$thresh, thresh_warnings)
    }
    if (save) {
      if (verbose) message("Saving gated data")
      saveRDS(fcs$filt, file = file.path(output_dir, "filt.RDS"))
    }
  } else {
    stop(
      "An unexpected error occurred checking ",
      "whether the data can be loaded from file."
    )
  }

  # QC
  ## Check that there are no NULL tubes
  nulltubes_no <- sapply(fcs$filt$tubes, function(tube) {
    flowCore::fsApply(tube, nrow) %>%
      is.null() %>%
      sum()
  }) %>% sum()
  if (nulltubes_no != 0) {
    warning(ifelse(nulltubes_no == 1, "One tube is NULL",
                   paste(nulltubes_no, "tubes are NULL")
    ))
  }

  ## Check that there are no empty tubes
  emptytubes_no <- sapply(fcs$filt$tubes, function(tube) {
    (flowCore::fsApply(tube, nrow) == 0) %>% sum()
  }) %>% sum()
  if (emptytubes_no != 0) {
    warning(ifelse(emptytubes_no == 1, "One flowFrame has no cells left.",
                   paste(emptytubes_no, "flowFrames have no cells left.")
    ))
  }

  return(fcs)
}
