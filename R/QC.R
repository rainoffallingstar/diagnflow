#' Functional to directly apply functions
#'
#' Directly apply a function to each flowframe of a diagnFCS object
#'
#' @param fcs diagnFCS object
#' @param fu Filter-Creating Function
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
                        verbose = FALSE) {
  if(is.null(funname)) funname <- as.character(substitute(fu))
  # Use that bit of purrr magic (esp. anonymous functions)
  fu <- purrr::as_mapper(fu)
  if(verbose) message("Applying ", funname)
  # Create slot structure
  for (i in seq_along(slot_out)) {
    if (is.null(fcs[[slot_out[1:i]]])) fcs[[slot_out[1:i]]] <- list()
  }
  if (is.null(filter_list)) {
    fcs[[slot_out]] <- lapply(
      fcs[[slot_in]],
      function(tube) {
        tmp <- future_mapply(function(elem) {
          fu(elem, ...)
        }, tube, SIMPLIFY = FALSE, future.seed = TRUE)
        names(tmp) <- sampleNames(tube)
        if(return_flowset) {
          as(tmp, "flowSet") %>% return()
        } else {
          return(tmp)
        }
      }
    )
  } else {
    fcs[[slot_out]] <- future_mapply(
      function(tubes, filts) {
        mapply(function(tube, filt) {
          fu(tube, filt)
        }, tubes, filts) %>%
          flowSet()
      }, fcs[[slot_in]],
      filter_list,
      future.seed = TRUE
    )
  }
  if(verbose) message("Successfully applied ", funname)
  return(fcs)
}
#' @describeIn apply_QC Apply the function directly to the flowSets in the slot
#' @export
apply_QC2fs <- function(fcs, fu,
                        ...,
                        slot_in = "clean",
                        slot_out = "clean",
                        verbose = FALSE) {
  funname <- as.character(substitute(fu))
  # Use that bit of purrr magic (esp. anonymous functions)
  fu <- purrr::as_mapper(fu)
  if(verbose) message("Applying ", funname)
  fcs[[slot_out]] <- future_lapply(
    fcs[[slot_in]],
    function(tube) {
      fu(tube, ..., verbose = verbose)
    }
  )
  if(verbose) message("Successfully applied ", funname)
  return(fcs)
}

#' Functional to apply filter-creating QC functions
#'
#' Use the supplied function to create one filter for each flowframe. For
#' applying the created filters, see [apply_QC2ff()].
#'
#' @param fcs diagnFCS object
#' @param fu Filter-Creating Function
#' @param ... Parameters to function 'fu'
#' @param slot_in Slot to apply the function to
#' @param filter_name Name of the filter to be created
#'
#' @return diagnmFCS object
#' @export
create_QCfilt <- function(fcs, fu,
                          ..., funname = NULL,
                          slot_in = "clean",
                          filter_name = as.character(substitute(fu)) %>%
                            stringr::str_replace("QC_", "")) {
  # TODO pass fu with the name substitute(fu)
  if(is.null(funname)) funname <- as.character(substitute(fu))
  apply_QC2ff(fcs, fu, ..., funname = funname,
              slot_in = slot_in, return_flowset = FALSE,
              slot_out = c("filt", "obj", filter_name)
  )
}

#' Compensate a diagnFCS object
#'
#' Simple [flowCore::compensate()] wrapper for diagnFCS objects
#'
#' For now, the wrapper function fails if no spillover matrix is provided under
#' the keyword `$SPILL` in the FCS header.
#'
#' @param fcs diagnFSC object
#' @param slot_in Slot with data to compensate
#' @param slot_out Slot to write compensated data to
#' @param verbose Should the function print progress messages?
#'
#' @return a diagnFSC object
#' @export
#'
QC_comp <- function(fcs,
                    slot_in = "data",
                    slot_out = "clean",
                    verbose = FALSE) {
  fcs <- apply_QC2ff(fcs, ~ compensate(.x, .x@description$SPILL),
                     slot_in = slot_in, slot_out = slot_out, verbose = verbose
  )
  if(verbose) message("Data compensated")
  return(fcs)
}

#' Remove saturated values
#'
#' @param fcs A diagnFCS object
#' @param cutoff 1-q Quantile used for thresholding
#' @param channels Channels to threshold
#' @param slot_in diagnFCS slot to use data from
#' @param slot_out diagnFCS slot to output data to
#'
#' @return A diagnFCS object
#' @export
#'
QC_sat <- function(fcs, cutoff = 1e-3,
                   channels = c("FSC.A", "SSC.A"),
                   slot_in = "clean", slot_out = "clean",
                   verbose = FALSE, QC_plots = FALSE, output_dir = NULL,
                   y_transform = ggcyto::scale_y_flowjo_biexp) {

  # Choose channels
  if (length(channels) == 1 && channels == "all_channels") {
    lookupmatrix <- create_lookup_matrix(fcs[[slot_in]])
    channels <- lookupmatrix[lookupmatrix$tube == "fluorophore", -1] %>%
      as.character()
  }

  # Report chosen channels
  if(verbose) message(paste(
    "Removing saturated values from",
    paste(channels, collapse = ", "),
    "with cutoff", cutoff
  ))

  # Construct matrix for filter object
  saturated_filter <- matrix(262144 - cutoff * 262144,
                             nrow = 2, ncol = length(channels)
  )
  colnames(saturated_filter) <- channels
  saturated_filter[1, ] <- -Inf

  # Create the filter object
  fcs$filt$obj$sat <- rectangleGate(
    filterId = "QC_sat",
    saturated_filter
  )


  if(QC_plots){
    if(is.null(output_dir)){
      stop("output_dir may not be NULL when QC_plots is TRUE.")
    }
    if (!dir.exists(file.path(output_dir, "filt", "QC_plots"))) {
      dir.create(file.path(output_dir, "filt", "QC_plots"), recursive = TRUE)
    }
    # Loop over tubes
    if(verbose) message("Saving QC plots to ",
                         file.path(output_dir, "filt", "QC_plots"))
    for(tubeno in seq_along(fcs$clean)) {
      if(verbose) message("Plotting QC plots for Debris Gating in Tube ", tubeno)
      # Progress Bar
      pb <- utils::txtProgressBar(min = 0,
                                  max = length(fcs$clean[[tubeno]]),
                                  style = 3)
      # Write to pdf
      pdf(file.path(output_dir, "filt", "QC_plots",
                    paste0("tube", tubeno, ".pdf")),
          onefile = TRUE, paper = "a4r", width = 11, height = 8)
      # Create Plot
      plotlist <- mapply(
        function(ff, ffname){
          # update progress bar
          utils::setTxtProgressBar(pb, utils::getTxtProgressBar(pb) + 1)

          # Exclude clutter
          channels <- pData(ff@parameters)$name
          cluttermat <- matrix(Inf, nrow = 2, ncol = length(channels),
                               dimnames=list(c("min", "max"),
                                             channels))
          cluttermat[1,] <- pData(ff@parameters)$minRange * 0.25
          clutterfilt <- rectangleGate(cluttermat)

          # Plot
          # plot <-
          (ggplot(ff[clutterfilt,],
                  aes_string(x = "FSC.A", y = "SSC.A")) +
              geom_hex(bins = 128) +
              # scale_fill_gradientn(colours = gray.colors(9)) +
              y_transform() +
              geom_vline(xintercept = fcs$filt$obj$sat@max[["FSC.A"]]) +
              geom_hline(yintercept = fcs$filt$obj$sat@max[["SSC.A"]]) +
              theme_minimal() +
              theme(legend.position = "bottom") +
              ggtitle(paste(
                ffname, "Debris Gating"
              ))) %>%
            suppressMessages() %>%
            print()
          # plot1 <- (ggplot(filt[clutterfilt,],
          #                  aes_string(x = "FSC.A", y = "SSC.A")) +
          #             geom_hex(bins = 128) +
          #             # scale_fill_gradientn(colours = gray.colors(9)) +
          #             y_transform() +
          #             geom_hline(yintercept = filtobj@min) +
          #             theme_minimal() +
          #             theme(legend.position = "bottom") +
          #             ggtitle(paste(
          #               ffname, "CD19"
          #             ))) %>%
          #   suppressMessages()
          # if(align_scales){
          #   plot1 <- (plot1 +
          #               aplot::ylim2(plot2)) %>%
          #     suppressMessages()
          #   plot2 <- (plot2 +
          #               aplot::ylim2(plot2)) %>%
          #     suppressMessages()
          # }
          #
          # print(plot1 + plot2) %>%
          #   suppressWarnings()
        },
        as(fcs$clean[[tubeno]], "list"),
        sampleNames(fcs$clean[[tubeno]]),
        SIMPLIFY = FALSE) %>% purrr::flatten()
      dev.off()
      # Close Progress Bar
      close(pb)}
  }

  # Apply filters and return
  return(apply_QC2fs(fcs, Subset, fcs$filt$obj$sat,
                     slot_in = slot_in,
                     slot_out = slot_out
  ))
}

singlets <- function(rawdata, quant) {
  # Calculate threshold from raw data
  # We could also use ratio and transform
  ratios <-
    (flowCore::exprs(rawdata)[, "FSC.A"] - flowCore::exprs(rawdata)[, "FSC.H"])^2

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
                     slot_in = "clean",
                     slot_out = "clean") {
  # Use sidescatter for gate_singlet call?
  if (use_sidescatter) {
    use_sidescatter <- NULL
  } else {
    use_sidescatter <- "SSC.A"
  }
  # Workflow
  fcs <- create_QCfilt(fcs, flowStats::gate_singlet, "FSC.A", "FSC.H",
                       sidescatter = use_sidescatter,
                       prediction_level = prediction_level,
                       slot_in = slot_in,
                       filter_name = "doub2"
  )

  apply_QC2ff(fcs, Subset,
              filter_list = fcs$filt$obj$doub2,
              slot_in = slot_in,
              slot_out = slot_out
  ) %>%
    return()
}


# TODO Fix this, current error: could not find function "exprs"
QC_debris <- function(fcs, modality = "openCyto::gate_mindensity2",
                      cutoff = 0.5e5, slot_in = "clean",
                      slot_out = "clean", verbose = FALSE,
                      QC_plots = FALSE, output_dir = NULL,
                      y_transform = ggcyto::scale_y_flowjo_biexp) {
  if(verbose) message("Create debris filter")
  if(modality == "openCyto::gate_mindensity2"){
    fcs <- create_QCfilt(fcs, openCyto::gate_mindensity2, "FSC.A",
                         gate_range = c(0, cutoff),
                         verbose = verbose,
                         slot_in = slot_in,
                         filter_name = "debris")
  } else if(modality == "cutoff"){
    fcs <- create_QCfilt(fcs, flowCore::rectangleGate,
                         "FSC.A" = cutoff, verbose = verbose,
                         slot_in = slot_in,
                         filter_name = "debris")
  } else {
    stop("Modality \"",  modality, "\"not implemented")
  }


  if(QC_plots){
    if(is.null(output_dir)){
      stop("output_dir may not be NULL when QC_plots is TRUE.")
    }
    if (!dir.exists(file.path(output_dir, "filt", "QC_plots"))) {
      dir.create(file.path(output_dir, "filt", "QC_plots"), recursive = TRUE)
    }
    # Loop over tubes
    if (verbose) message("Saving QC plots to ",
                         file.path(output_dir, "filt", "QC_plots"))
    for(tubeno in seq_along(fcs$clean)) {
      if (verbose) message("Plotting QC plots for Debris Gating in Tube ", tubeno)
      # Progress Bar
      pb <- utils::txtProgressBar(min = 0,
                                  max = length(fcs$clean[[tubeno]]),
                                  style = 3)
      # Write to pdf
      pdf(file.path(output_dir, "filt", "QC_plots",
                    paste0(names(fcs$clean)[[tubeno]], ".pdf")),
          onefile = TRUE, paper = "a4r", width = 11, height = 8)
      # Create Plot
      plotlist <- mapply(
        function(ff, ffname, filtobj){
          # update progress bar
          utils::setTxtProgressBar(pb, utils::getTxtProgressBar(pb) + 1)

          # Exclude clutter
          channels <- pData(ff@parameters)$name
          cluttermat <- matrix(Inf, nrow = 2, ncol = length(channels),
                               dimnames=list(c("min", "max"),
                                             channels))
          cluttermat[1,] <- pData(ff@parameters)$minRange * 0.25
          clutterfilt <- rectangleGate(cluttermat)

          # Plot
          # plot <-
          (ggplot(ff[clutterfilt,],
                  aes_string(x = "FSC.A", y = "SSC.A")) +
              geom_hex(bins = 128) +
              # scale_fill_gradientn(colours = gray.colors(9)) +
              y_transform() +
              geom_vline(xintercept = filtobj@min) +
              theme_minimal() +
              theme(legend.position = "bottom") +
              ggtitle(paste(
                ffname, "Debris Gating"
              ))) %>%
            suppressMessages() %>%
            print()
          # plot1 <- (ggplot(filt[clutterfilt,],
          #                  aes_string(x = "FSC.A", y = "SSC.A")) +
          #             geom_hex(bins = 128) +
          #             # scale_fill_gradientn(colours = gray.colors(9)) +
          #             y_transform() +
          #             geom_hline(yintercept = filtobj@min) +
          #             theme_minimal() +
          #             theme(legend.position = "bottom") +
          #             ggtitle(paste(
          #               ffname, "CD19"
          #             ))) %>%
          #   suppressMessages()
          # if(align_scales){
          #   plot1 <- (plot1 +
          #               aplot::ylim2(plot2)) %>%
          #     suppressMessages()
          #   plot2 <- (plot2 +
          #               aplot::ylim2(plot2)) %>%
          #     suppressMessages()
          # }
          #
          # print(plot1 + plot2) %>%
          #   suppressWarnings()
        },
        as(fcs$clean[[tubeno]], "list"),
        sampleNames(fcs$clean[[tubeno]]),
        fcs$filt$obj$debris[[tubeno]],
        SIMPLIFY = FALSE) %>% purrr::flatten()
      dev.off()
      # Close Progress Bar
      close(pb)}
  }


  if(verbose) message("Apply debris filter")
  apply_QC2ff(fcs, Subset,
              filter_list = fcs$filt$obj$debris,
              verbose = verbose,
              slot_in = slot_in,
              slot_out = slot_out
  ) %>%
    return()
}

#' Title
#'
#' @param fcs A diagnFCS object
#' @param fun Transformation
#' @param slot_in Passed to QC_transf
#' @param slot_out Passed to QC_transf
#' @param verbose Passed to QC_transf
#'
#' @return A diagnFCS object
#' @export
QC_transf <- function(fcs, fun = "mclMultivArcSinh",
                      slot_in = "clean", slot_out = "clean",
                      verbose = FALSE) {
  if(verbose) message("Transforming data using ", fun)
  fcs <- apply_QC2ff(fcs, function(tube){
    flowTrans::flowTrans(tube, fun,
                         colnames(tube)[-(1:4)], n2f = FALSE,
                         parameters.only = FALSE)$result},
    slot_in = slot_in, slot_out = slot_out, verbose = verbose)
  return(fcs)
}
