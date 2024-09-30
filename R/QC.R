#' Functional to directly apply functions
#'
#' Directly apply a function to each flowframe of a diagnFCS object
#'
#' @param fcs diagnFCS object
#' @param fu Filter-Creating Function
#' @param funname For internal use, only relevant for progress messages
#' @param filter_name Name of filter to be constructed
#' @param filter_list List of filters as provided by a previous call to
#'   [apply_QC2ff()]
#' @param return_flowset Automatically set to TRUE if filter_list is passed
#' @param ... Parameters to function 'fu'
#' @param slot_in Slot to apply the data to
#' @param slot_out Slot to save the transformed data in
#' @param verbose Should the function print progress messages?
#'
#' @details
#' The QC_* wrapper functions belong to three distinct categories
#' \cr
#' * Create one filter for each flowCore::flowFrame (fF) and apply it to each fF
#' \cr
#' -> Use [create_QCfilt()] and then [apply_QC2ff()] passing an appropriately
#' provided nested list of filters to filter_list, for an implementation of
#' this see [create_QCfilt()]
#' \cr
#' * Create one filter for all fFs (e.g. [QC_sat()]) and apply it on each fF /
#' flowCore::flowSet (fS)
#' \cr
#' -> Use custom filter-creating function and then [apply_QC2ff()] /
#' [apply_QC2fs()]
#' \cr
#' * Apply a specific function directly to each fF / fS
#' \cr
#' -> Use [apply_QC2ff()] / [apply_QC2fs()] directly
#'
#' @return diagnFCS object
#' @name apply_QC
NULL
#' @describeIn apply_QC Apply the function separately to all flowFrames
#' @export
apply_QC2ff <- function(fcs, fu, return_flowset = TRUE,
                        ..., funname = NULL,
                        filter_list = NULL,
                        slot_in = "clean",
                        slot_out = "clean",
                        filter_name = NULL,
                        verbose = FALSE) {
  if (is.null(funname)) funname <- as.character(substitute(fu))
  if (paste0(funname, collapse = "") == "fu") funname <- "function"
  # Use that bit of purrr magic (esp. anonymous functions)
  fu <- rlang::as_function(fu)
  if (verbose) message("--- Applying ", funname)
  # Create slot structure
  for (i in seq_along(slot_out)) {
    if (is.null(fcs[[slot_out[1:i]]])) fcs[[slot_out[1:i]]] <- list()
  }
  # Warning Handler
  fu_warnings <- NULL
  warn_handler <- function(w) {
    fu_warnings <<- c(fu_warnings, list(w))
    invokeRestart("muffleWarning")
  }
  # Message Handler
  fu_messages <- NULL
  message_handler <- function(w) {
    fu_messages <<- c(fu_messages, list(w))
    invokeRestart("muffleMessage")
  }
  if (is.null(filter_list)) {
    fcs[[slot_out]] <- withCallingHandlers(
      {
        lapply(
          fcs[[slot_in]],
          function(tube) {
            tmp <- future.apply::future_mapply(
              function(elem) {
                fu(elem, ...)
              }, tube, SIMPLIFY = FALSE, future.seed = TRUE
            )
            names(tmp) <- flowCore::sampleNames(tube)
            if (return_flowset) {
              as(tmp, "flowSet") %>% return()
            } else {
              if (!is.null(filter_name)) {
                tmplist <- list()
                tmplist[[filter_name]] <- tmp
                return(tmplist)
              } else {
                return(tmp)
              }
            }
          }
        )
      },
      warning = warn_handler,
      message = message_handler
    )
  } else {
    fcs[[slot_out]] <- withCallingHandlers(
      {
        mapply(
          function(tube, filts) {
            if (!is.null(filter_name)) filts <- filts[[filter_name]]
            outp <- future.apply::future_mapply(function(elem, filt) {
              fu(elem, filt)
            }, tube, filts, future.seed = TRUE) %>%
              flowCore::flowSet()
            flowCore::sampleNames(outp) <- flowCore::sampleNames(tube)
            return(outp)
          }, fcs[[slot_in]],
          filter_list
        )
      },
      warning = warn_handler,
      message = message_handler
    )
  }
  # Summarise warnings
  if (!is.null(fu_warnings)) {
    fu_warning_messages <-
      sapply(fu_warnings, function(wn) wn$message) %>%
      vctrs::vec_count()
    message(
      "--- ! The calls to ", funname, " produced ", length(fu_warnings),
      " warnings !\n",
      apply(
        fu_warning_messages, 1,
        function(ro) {
          paste0(ro[["count"]], " with message: ", "\"", ro[["key"]], "\"\n")
        }
      ), "\n",
      "--- Please refer to fcs$warnings[[\"", funname,
      "\"]] for all original messages."
    )
    fcs$warnings[[funname]] <- c(fcs$warnings[[funname]], fu_warnings)
  }
  # Summarise messages
  if (!is.null(fu_messages)) {
    fu_message_texts <-
      sapply(fu_messages, function(wn) wn$message) %>%
      vctrs::vec_count()
    message(
      "--- ! The calls to ", funname, " produced ", length(fu_messages),
      " messages !\n",
      apply(
        fu_message_texts, 1,
        function(ro) {
          paste0(ro[["count"]], " with text: ", "\"", ro[["key"]], "\"\n")
        }
      )
    )
  }

  if (verbose) message("-- Successfully applied ", funname)
  return(fcs)
}
#' @describeIn apply_QC Apply the function directly to the flowSets in the slot
#' @export
apply_QC2fs <- function(fcs, fu,
                        ...,
                        funname = NULL,
                        slot_in = "clean",
                        slot_out = "clean",
                        verbose = FALSE) {
  if (is.null(funname)) funname <- as.character(substitute(fu))
  if (paste0(funname, collapse = "") == "fu") funname <- "function"
  # Use that bit of purrr magic (esp. anonymous functions)
  fu <- rlang::as_function(fu)
  if (verbose) message("--- Applying ", funname)
  fcs[[slot_out]] <- future.apply::future_lapply(
    fcs[[slot_in]],
    function(tube) {
      fu(tube, ..., verbose = verbose)
    }
  )
  if (verbose) message("--- Successfully applied ", funname)
  return(fcs)
}

#' Functional to apply filter-creating QC functions
#'
#' Use the supplied function to create one filter for each flowframe. For
#' applying the created filters, see [apply_QC2ff()].
#'
#' @param fcs diagnFCS object
#' @param fu Filter-Creating Function
#' @param funname For internal use, only relevant for progress messages
#' @param ... Parameters to function 'fu'
#' @param slot_in Slot to apply the function to
#' @param filter_name Name of the filter to be created
#'
#' @return diagnFCS object
create_QCfilt <- function(fcs, fu,
                          ..., funname = NULL,
                          slot_in = "clean",
                          filter_name = as.character(substitute(fu)) %>%
                            stringr::str_replace("QC_", "")) {
  if (is.null(funname)) funname <- as.character(substitute(fu))
  apply_QC2ff(fcs, fu, ...,
              funname = funname,
              slot_in = slot_in, return_flowset = FALSE,
              slot_out = c("filt", "obj", "tubes"),
              filter_name = filter_name
  )
}

#' Compensate a diagnFCS object
#'
#' Simple [flowCore::compensate()] wrapper for diagnFCS objects
#'
#' For now, the wrapper function fails if no spillover matrix is provided under
#' the keyword `$SPILL` in the FCS header.
#'
#' @param fcs diagnFCS object
#' @param slot_in Slot with data to compensate
#' @param slot_out Slot to write compensated data to
#' @param verbose Should the function print progress messages?
#'
#' @return a diagnFCS object
#' @export
#'
QC_comp <- function(fcs,
                    slot_in = "data",
                    slot_out = "clean",
                    verbose = FALSE) {

  fcs <- apply_QC2ff(fcs, compensation,
                     slot_in = slot_in, slot_out = slot_out, verbose = verbose)
  return(fcs)
}

compensation <- function(ff){
  present_spillover <- ff@description[["SPILL"]]

  if (is.null(present_spillover))
    present_spillover <- ff@description[["$SPILL"]]

  if (is.null(present_spillover))
    present_spillover <- ff@description[["SPILLOVER"]]

  if (is.null(present_spillover))
    present_spillover <- ff@description[["$SPILLOVER"]]

  if(is.null(present_spillover)){
    warning("No Spillover Matrix found in FCS header\n",
            "(No column SPILL, $SPILL, SPILLOVER or $SPILLOVER present.)\n",
            "Data will not be compensated")
    return(ff)
  } else { return(flowCore::compensate(ff, present_spillover)) }
}

#' Remove saturated values
#'
#' @param fcs A diagnFCS object
#' @param cutoff 1-q Quantile used for thresholding
#' @param channels Channels to threshold
#' @param slot_in diagnFCS slot to use data from
#' @param slot_out diagnFCS slot to output data to
#' @param verbose Verbosity Y/N
#'
#' @return A diagnFCS object
#' @export
QC_sat <- function(fcs, cutoff = 262144 - (1e-3 * 262144),
                   channels = c("FSC.A", "SSC.A"),
                   slot_in = "clean", slot_out = "clean",
                   verbose = FALSE) {

  # TODO # Choose channels
  # if (length(channels) == 1 && channels == "all_channels") {
  #   lookupmatrix <- create_lookup_matrix(fcs[[slot_in]])
  #   channels <- lookupmatrix[lookupmatrix$tube == "fluorophore", -1] %>%
  #     as.character()
  # }

  # Report chosen channels
  if (verbose) {
    message(paste(
      "Removing saturated values from",
      paste(channels, collapse = ", "),
      "with cutoff", substitute(cutoff)
    ))
  }

  # Construct matrix for filter object
  saturated_filter <- rep(list(c(-Inf, cutoff)), length(channels))
  names(saturated_filter) <- channels

  # Create the filter object
  fcs$filt$obj$sat <- flowCore::rectangleGate(
    saturated_filter,
    filterId = "Saturated Values"
  )

  # Apply filters and return
  return(apply_QC2fs(
    fcs = fcs, fu = flowCore::Subset,
    fcs$filt$obj$sat,
    funname = "flowCore::Subset",
    slot_in = slot_in,
    slot_out = slot_out
  ))
}

singlets <- function(rawdata, quant, fsc_a = "FSC.A",
                     fsc_h = "FSC.H") {
  # Calculate threshold from raw data
  # We could also use ratio and transform
  ratios <-
    (flowCore::exprs(rawdata)[, fsc_a] -
       flowCore::exprs(rawdata)[, fsc_h])^2

  cutoff_doub <- ratios %>%
    stats::quantile(probs = quant, type = 7) %>%
    mean()

  # Return FilterObject
  # Using rlang::exec to use quasi-quotation of channel name
  rawdata[ratios < cutoff_doub, ]
}

QC_doub <- function(fcs,
                    quant = 0.8,
                    slot_in = "clean",
                    slot_out = "clean") {
  message("Using singlets() with ", quant, " quantile")
  return(apply_QC2ff(fcs, singlets, quant,
                     slot_in = slot_in,
                     slot_out = slot_out
  ))
}

QC_doub2 <- function(fcs,
                     prediction_level = 0.99,
                     use_sidescatter = FALSE,
                     sidescatter = "SSC.A",
                     fsc_a = "FSC.A",
                     fsc_h = "FSC.H",
                     slot_in = "clean",
                     slot_out = "clean") {
  # Use sidescatter for gate_singlet call?
  if (!use_sidescatter) {
    use_sidescatter <- NULL
  } else {
    use_sidescatter <- sidescatter
  }
  # Workflow
  fcs <- create_QCfilt(fcs, flowStats::gate_singlet, fsc_a, fsc_h,
                       sidescatter = use_sidescatter,
                       prediction_level = prediction_level,
                       slot_in = slot_in,
                       filter_name = "doub2"
  )

  apply_QC2ff(fcs, flowCore::Subset,
              filter_list = fcs$filt$obj$tubes$doub2,
              slot_in = slot_in,
              slot_out = slot_out
  ) %>%
    return()
}


#' QC_debris
#'
#' @param fcs diagnFCS file
#' @param modality character(1) with choice of [openCyto::gate_mindensity2()],
#'   [openCyto::gate_mindensity()], cutoff, [flowStats::lymphGate()],
#'   [openCyto::gate_flowclust_2d()], method to use to gate out debris in the
#'   specified channels, defaults to flowStats::lymphGate
#' @param scatter_channels character(2), names of forward and side-scatter in
#'   that order
#' @param slot_in character(1)
#' @param slot_out character(1)
#' @param verbose logical(1)
#' @param QC_plots logical(1)
#' @param output_dir character(1)
#' @param y_transform function, applied to QC plot ggplot object
#' @param ... Passed to [create_QCfilt()]
#'
#' @details Additional details...
#'
#'
#' @return diagnFCS file
QC_debris <- function(fcs, modality = "flowStats::lymphGate",
                      scatter_channels = c("FSC.A", "SSC.A"), ...,
                      slot_in = "clean", slot_out = "clean", verbose = FALSE,
                      QC_plots = FALSE, output_dir = NULL,
                      y_transform = ggcyto::scale_y_flowjo_biexp) {
  if (verbose) message("-- Create debris filter")
  if (modality == "openCyto::gate_mindensity2") {
    fcs <- create_QCfilt(fcs, openCyto::gate_mindensity2, scatter_channels[[1]],
                         ...,
                         verbose = verbose, pivot = TRUE,
                         slot_in = slot_in, filterId = "Debris",
                         filter_name = "Debris"
    )
  } else if (modality == "openCyto::gate_mindensity") {
    fcs <- create_QCfilt(fcs, openCyto::gate_mindensity, scatter_channels[[1]],
                         ...,
                         verbose = verbose, pivot = TRUE,
                         slot_in = slot_in, filterId = "Debris",
                         filter_name = "Debris"
    )
  } else if (modality == "cutoff") {
    passed_params <- rlang::dots_list(...)
    fcs <- create_QCfilt(fcs, flowCore::rectangleGate,
                         rlang::exec(
                           list,
                           !!scatter_channels[[1]] := passed_params$cutoff
                         ),
                         verbose = verbose,
                         slot_in = slot_in,
                         ...,
                         filterId = "Debris",
                         filter_name = "Debris"
    )
  } else if (modality == "flowStats::lymphGate") {
    fcs <- create_QCfilt(fcs,
                       flowStats::lymphGate,
                       channels = scatter_channels,
                       verbose = verbose,
                       slot_in = slot_in,
                       ...,
                       filterId = "Debris",
                       filter_name = "Debris"
    )
  } else if (modality == "openCyto::gate_flowclust_2d") {
    fcs <- create_QCfilt(fcs, openCyto::gate_flowclust_2d,
                         xChannel = scatter_channels[[1]],
                         yChannel = scatter_channels[[2]],
                         K = 1, usePrior = "no",
                         ...,
                         verbose = verbose,
                         slot_in = slot_in,
                         filterId = "Debris",
                         filter_name = "Debris"
    )
  } else {
    stop("Modality \"", modality, "\" not implemented")
  }


  if (QC_plots) {
    if (is.null(output_dir)) {
      stop("output_dir may not be NULL when QC_plots is TRUE.")
    }
    if (!dir.exists(file.path(output_dir, "filt", "QC_plots"))) {
      dir.create(file.path(output_dir, "filt", "QC_plots"), recursive = TRUE)
    }
    # Loop over tubes
    if (verbose) {
      message(
        "-- Saving QC plots to ",
        file.path(output_dir, "filt", "QC_plots")
      )
    }
    for (tubeno in seq_along(fcs$clean)) {
      if (verbose) message("-- Plotting QC plots for Debris Gating in Tube ", tubeno)
      # Progress Bar
      pb <- utils::txtProgressBar(
        min = 0,
        max = length(fcs$clean[[tubeno]]),
        style = 3
      )
      # Write to pdf
      grDevices::pdf(file.path(
        output_dir, "filt", "QC_plots",
        paste0(
          "QC_debris_",
          names(fcs$clean)[[tubeno]], ".pdf"
        )
      ),
      onefile = TRUE, paper = "a4r", width = 11, height = 8
      )
      create_QCplot(
        fcs = fcs, chan_x = scatter_channels[[1]],
        chan_y = scatter_channels[[2]],
        tube_pos_stained = tubeno,
        tube_pos_unstained = NULL,
        filter_names = "debris", align_scales = FALSE,
        transform = TRUE, slot_in = "clean",
        verbose = verbose, exclude_n_cells = 0,
        print_plots = TRUE
      )
      grDevices::dev.off()
      # Close Progress Bar
      close(pb)
    }
  }


  if (verbose) message("-- Apply debris filter")
  apply_QC2ff(fcs, flowCore::Subset,
              filter_list = fcs$filt$obj$tubes,
              verbose = verbose,
              slot_in = slot_in,
              slot_out = slot_out,
              filter_name = "Debris"
  ) %>%
    return()
}

#' Apply tranformation
#'
#' As described in
#' https://bmcbioinformatics.biomedcentral.com/articles/10.1186/1471-2105-11-546#Sec12
#'
#' @param fcs A diagnFCS object
#' @param fun_scatter,fun_fluor Transformation method passed to
#'   [flowCore::transform()] [flowTrans::flowTrans()] if `grepl("mclMultiv",
#'   fun)` is `TRUE`
#' @param fun_scatter_params,fun_fluor_params Transformation method passed to
#'   [flowCore::transform()] if `grepl("mclMultiv", fun)` is `FALSE`
#' @param discard_fsc_under,discard_ssc_under numeric(1), Discard cells with a
#'   FSC.A/SSC.A value under the one specified
#' @param scatter_channels Channels to be transformed by `fun_scatter`
#' @param normalise_scatter,normalise_fluor, Antibody names of which channels
#'   should be normalised if normalise_channels is `TRUE`
#' @param normalize_scatter,normalize_fluor Default to `normalise_scatter` /
#'   `normalise_fluor` respectively, equivalent
#' @param normalise_markers,normalize_markers Markers to normalize if `normalize_fluor` is `TRUE`
#' @param slot_in Passed to [apply_QC2fs()]
#' @param slot_out Passed to [apply_QC2fs()]
#' @param verbose Passed to [apply_QC2fs()]
#'
#' @return A diagnFCS object
#' @export
QC_transf <- function(fcs,
                      fun_scatter = NULL,
                      fun_scatter_params = list(),
                      discard_ssc_under = 4e3, # = sinh(9)
                      discard_fsc_under = 4e3, # = sinh(9)
                      scatter_channels = c("FSC.A", "SSC.A", "FSC.H"),
                      fun_fluor = NULL,
                      fun_fluor_params = list(),
                      normalise_scatter = FALSE,
                      normalize_scatter = normalise_scatter,
                      normalise_fluor = FALSE,
                      normalize_fluor = normalise_fluor,
                      normalise_markers = c("CD19", "CD20", "CD3"),
                      normalize_markers = normalise_markers,
                      slot_in = "clean", slot_out = "clean",
                      verbose = FALSE) {
  fcs[[slot_out]] <- fcs[[slot_in]]
  if (normalize_scatter) {
    if (verbose) message("-- Normalizing scatter channels ")
    fcs <- apply_QC2fs(
      fcs = fcs,
      fu = function(..., verbose) {
        suppressMessages(flowStats::gaussNorm(...))$flowset
      },
      channel.names = scatter_channels,
      max.lms = 1,
      slot_in = slot_out, slot_out = slot_out,
      verbose = verbose
    )
  }

  if (!is.null(fun_scatter)) {
    if (verbose) message("-- Transforming scatter channels using ",
                         fun_scatter)
    if (grepl("mclMultiv", fun_scatter)) {
      # Apply to scatter channels of all tubes
      fcs <- apply_QC2ff(fcs, function(tube) {
        flowTrans::flowTrans(tube, fun_scatter,
                             scatter_channels,
                             n2f = FALSE,
                             parameters.only = FALSE
        )$result
      },
      slot_in = slot_out, slot_out = slot_out, verbose = verbose,
      return_flowset = TRUE, funname = "flowTrans::flowTrans"
      )
    } else {
      # Remove cells with SSC.A under discard_ssc_under
      if(!is.null(discard_ssc_under)){
        fcs <- apply_QC2fs(fcs, flowCore::Subset,
                           flowCore::rectangleGate(
                             rlang::exec(
                               list,
                               !!scatter_channels[[2]] :=
                                 c(discard_ssc_under, Inf)
                             )),
                           slot_in = slot_out, slot_out = slot_out,
                           verbose = verbose, return_flowset = TRUE,
                           funname = "SSC Filter")}
      if(!is.null(discard_fsc_under)){
        fcs <- apply_QC2fs(fcs, flowCore::Subset,
                           flowCore::rectangleGate(
                             rlang::exec(
                               list,
                               !!scatter_channels[[1]] :=
                                 c(discard_fsc_under, Inf)
                             )),
                           slot_in = slot_out, slot_out = slot_out,
                           verbose = verbose, return_flowset = TRUE,
                           funname = "FSC Filter")}

      fcs <- apply_QC2fs(fcs, function(tube, ...) {
        flowCore::transform(
          tube,
          flowCore::transformList(
            from = scatter_channels,
            to = scatter_channels,
            tfun = do.call(fun_scatter, fun_scatter_params),
            transformationId = fun_scatter
          )
        )
      },
      slot_in = slot_out, slot_out = slot_out, verbose = verbose,
      return_flowset = TRUE, funname = "flowCore::transform"
      )
    }
  }


  # Apply to channels with antibodies "CD3" and "CD19" in stained tubes
  if (!is.null(fun_fluor)) {
    if (verbose) message("-- Transforming fluorescence channels using ",
                         fun_fluor)

    is_flowtrans <- grepl("mclMultiv", fun_fluor)
    # is_flowcore <- grepl("Transform$", fun_fluor)
    # is_flowWorkspace <- grepl("^flowWorkspace::", fun_fluor)

    if (is_flowtrans) {
      if (verbose) message("--- Applying flowTrans::flowTrans")
    } else {
      if (verbose) message("--- Applying flowCore::transform")
      if (is.character(fun_fluor)) transfun <- str2lang(fun_fluor)
      transfun <- rlang::exec(transfun, !!!fun_fluor_params)
    }

    fcs[[slot_out]] <- mapply(function(tube, antibodies, is_flowtrans) {
      if (any(!is.na(antibodies))) {
        if (is_flowtrans) {
          outp <- mapply(
            function(ff) {
              flowTrans::flowTrans(
                ff, fun_fluor,
                colnames(fcs$lookup_matrix)[!is.na(antibodies)],
                n2f = FALSE,
                parameters.only = FALSE
              )$result
            },
            ff = tube
          ) %>%
            as("flowSet")
          flowCore::sampleNames(outp) <- flowCore::sampleNames(tube)
        } else {
          if (fun_fluor == "biexponentialTransform") {
            warning(
              "-- Parameters not automatically adjusted,",
              "artefacts such as splitting of populations around 0 possible"
            )
            # Adjust parameter w
            smallest_val <- mapply(
              function(elem) apply(elem@exprs, 2, min), tube
            ) %>%
              apply(2, min)
            # TODO Create transfun as list with element for each channel
            # lapply()
          }

          outp <- flowCore::transform(
            tube,
            flowCore::transformList(
              from = colnames(fcs$lookup_matrix)[!is.na(antibodies)],
              to = colnames(fcs$lookup_matrix)[!is.na(antibodies)],
              tfun = transfun,
              transformationId = fun_fluor
            )
          )
        }
        return(outp)
      } else {
        return(tube)
      }
    },
    tube = fcs[[slot_out]],
    antibodies = fcs$lookup_matrix %>% t() %>% as.data.frame() %>% as.list(),
    MoreArgs = list(is_flowtrans = is_flowtrans)
    )

    if (is_flowtrans) {
      if (verbose) message("--- Successfully applied flowTrans::flowTrans")
    } else {
      if (verbose) message("--- Successfully applied flowCore::transform")
    }

    if (normalize_fluor) {
      if (verbose) {
        message(
          "-- Normalizing channels ",
          paste(normalize_markers, collapse = ", ")
        )
      }
      fcs[[slot_out]] <- mapply(function(tube, antibodies) {
        if (any(!is.na(antibodies))) {
          normalize_channel_names <- colnames(fcs$lookup_matrix)[
            antibodies %in% normalize_markers
          ]
          if (verbose) {
            message(
              "--- Normalizing channels ",
              paste(normalize_channel_names, collapse = ", ")
            )
          }
          return(
            suppressMessages(flowStats::gaussNorm(
              tube,
              channel.names = normalize_channel_names
            ))$flowset
          )
        } else {
          return(tube)
        }
      },
      tube = fcs[[slot_out]],
      antibodies = fcs$lookup_matrix %>% t() %>% as.data.frame() %>% as.list()
      )
    }
  }

  return(fcs)
}

#' Remove outliers
#'
#' @param fcs diagnFCS object
#' @param lower_quantile_fluor,lower_quantile_scatter Quantile of stained
#'   channels / scatter channels used to identify cells to be removed on the
#'   left-side of each flowFrame, defaults to 0
#' @param upper_quantile_fluor,upper_quantile_scatter Quantile of stained
#'   channels / scatter channels used to identify cells to be removed on the
#'   left-side of each flowFrame, defaults to 1
#' @param scatter_channels Channels to consider besides stained channels
#' @param slot_in Slot with data to be used
#' @param slot_out Slot to save data to
#' @param verbose Print progress messages
#'
#' @return diagnFCS object
#' @export
QC_outlier <- function(fcs, lower_quantile_scatter = 0,
                       lower_quantile_fluor = 0,
                       upper_quantile_scatter = 1,
                       upper_quantile_fluor = 1,
                       scatter_channels = c("FSC.A", "SSC.A"),
                       slot_in = "clean", slot_out = "clean",
                       verbose = TRUE) {
  if (min(
    lower_quantile_scatter, lower_quantile_fluor,
    upper_quantile_scatter, upper_quantile_fluor
  ) < 0 |
  max(
    lower_quantile_scatter, lower_quantile_fluor,
    upper_quantile_scatter, upper_quantile_fluor
  ) > 1) {
    stop("Quantiles must be in [0,1]")
  }

  # TODO
  if (verbose) message("-- Discarding outliers")
  # if (lower_quantile != 0){
  #   if(verbose) message("Discarding cells below ", lower_quantile*100,
  #                       "% quantile")}
  # if(upper_quantile < 0 | upper_quantile > 1){
  #   stop("Parameter upper_quantile must be in [0,1]")
  # } else if(upper_quantile != 1){
  #   if(verbose) message("Discarding cells over ", upper_quantile*100,
  #                       "% quantile")}

  fcs[[slot_out]] <- mapply(function(tube, antibodies) {
    if (any(!is.na(antibodies))) {
      # Create Named List of Filters
      filterlis <- mapply(function(nam, elem) {
        # - Create cutoff
        # -- Scatter channels
        cutoffs_scatter <- elem@exprs[, scatter_channels, drop = FALSE] %>%
          apply(2, function(chan) {
            c(
              ifelse(lower_quantile_scatter == 0,
                     -Inf, stats::quantile(chan, lower_quantile_scatter)
              ),
              ifelse(upper_quantile_scatter == 1,
                     Inf, stats::quantile(chan, upper_quantile_scatter)
              )
            )
          },
          simplify = FALSE
          )
        # -- Fluorescence channels
        cutoffs_fluor <- elem@exprs[, !is.na(antibodies), drop = FALSE] %>%
          apply(2, function(chan) {
            c(
              ifelse(lower_quantile_fluor == 0,
                     -Inf, stats::quantile(chan, lower_quantile_fluor)
              ),
              ifelse(upper_quantile_fluor == 1,
                     Inf, stats::quantile(chan, upper_quantile_fluor)
              )
            )
          },
          simplify = FALSE
          )
        # - Create filter
        flowCore::rectangleGate(c(cutoffs_scatter, cutoffs_fluor),
                                filterId = "Outliers"
        )
      }, sampleNames(tube), tube, SIMPLIFY = FALSE)
      # Subset flowSet
      outp <- flowCore::Subset(tube, subset = filterlis)
      return(outp)
    } else {
      return(tube)
    }
  },
  tube = fcs[[slot_in]],
  antibodies = fcs$lookup_matrix %>% t() %>% as.data.frame() %>% as.list()
  )
  return(fcs)
}
