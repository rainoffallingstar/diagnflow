#' Functional to directly apply functions
#'
#' Directly apply a function to each flowframe of a diagnFCS object
#'
#' @param fcs diagnFCS object
#' @param fu Filter-Creating Function
#' @param filter_list List of filters as provided by a previous call to
#'   [apply_QC2ff()]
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
apply_QC2ff <- function(fcs, fu,
                        ...,
                        filter_list = NULL,
                        slot_in = "clean",
                        slot_out = "clean",
                        verbose = FALSE) {
  funname <- as.character(substitute(fu))
  # Use that bit of purrr magic (esp. anonymous functions)
  fu <- purrr::as_mapper(fu)
  if(verbose) message("Applying ", funname)
  # Goal of this part is unclear to me months later
  # for (i in seq_along(slot_out)) {
  #   if (is.null(fcs[[slot_out[1:i]]])) fcs[[slot_out[1:i]]] <- list()
  # }
  if (is.null(filter_list)) {
    fcs[[slot_out]] <- lapply(
      fcs[[slot_in]],
      function(tube) {
       future_mapply(function(elem) {
          fu(elem, ...)
        }, tube, SIMPLIFY = FALSE) %>%
          as("flowSet")
      },
      future.seed = TRUE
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
                          ...,
                          slot_in = "clean",
                          filter_name = as.character(substitute(fu)) %>%
                            stringr::str_replace("QC_", "")) {
  # TODO pass fu with the name substitute(fu)
  apply_QC2ff(fcs, fu, ...,
              slot_in = slot_in,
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
                   slot_in = "clean",
                   slot_out = "clean") {

  # Choose channels
  if (length(channels) == 1 && channels == "all_channels") {
    lookupmatrix <- create_lookup_matrix(fcs[[slot_in]])
    channels <- lookupmatrix[lookupmatrix$tube == "fluorophore", -1] %>%
      as.character()
  }

  # Report chosen channels
  message(paste(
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
QC_debris <- function(fcs,
                      cutoff = 0.5e5,
                      slot_in = "clean",
                      slot_out = "clean") {
  fcs <- create_QCfilt(fcs, gate_mindensity, "FSC.A",
                       gate_range = c(0, cutoff),
                       slot_in = slot_in,
                       filter_name = "debris"
  )

  apply_QC2ff(fcs, Subset,
              filter_list = fcs$filt$obj$debris,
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
  apply_QC2ff(fcs, function(tube){
    flowTrans::flowTrans(tube, fun,
                         colnames(tube)[-(1:4)], n2f = FALSE,
                         parameters.only = FALSE)$result},
    slot_in = slot_in, slot_out = slot_out, verbose = verbose)

  # Usage
  # flowTrans::flowTrans(data, alpha_transf,
  #                      colnames(data), n2f=FALSE,
  #                      parameters.only=FALSE)

  # TODO Refactoring
  # if (alpha_transf == "logicle") {
  #   fcs$data <- lapply(fcs$data, function(tube) {
  #     transform(tube, transformList(
  #       fsApply(tube, function(elem) parameters(elem)$name) %>%
  #         as.data.frame() %>%
  #         unique() %>%
  #         as.character() %>%
  #         subset(.data, !is.na(.data)),
  #       logicleTransform()
  #     ))
  #   })
  # } else if (alpha_transf == "boxcox") {
  #   fcs$data <- lapply(fcs$data, function(tube) {
  #     fsApply(
  #       tube,
  #       function(elem) {
  #         apply(flowCore::exprs(elem), 2, function(co) {
  #           co[co < 0] <- 0
  #           co <- co + 0.01
  #           bo <- MASS::boxcox(co ~ 1)
  #           flowClust::box(co, bo$x[which.max(bo$y)])
  #         })
  #       }
  #     )
  #   })
  # } else if (alpha_transf == "estlogicle") {
  #   fcs$data <- lapply(fcs$data, function(tube) {
  #     fsApply(
  #       tube,
  #       function(elem) {
  #         transform(
  #           elem,
  #           estimateLogicle(
  #             elem,
  #             parameters(elem)$name %>%
  #               as.character() %>%
  #               subset(.data, !is.na(.data))
  #           )
  #         )
  #       }
  #     )
  #   })
  # } else if (alpha_transf == "biexp") {
  #   fcs$data <- lapply(fcs$data, function(tube) {
  #     transform(tube, transformList(
  #       fsApply(
  #         tube, function(elem) {
  #           {
  #             parameters(elem)$name
  #           } %>%
  #             as.data.frame() %>%
  #             unique() %>%
  #             as.character() %>%
  #             subset(.data, !is.na(.data))
  #         },
  #         biexponentialTransform()
  #       )
  #     ))
  #   })
  # } else {
  #   fcs$data <- lapply(fcs$data, function(tube) {
  #     transform(tube, transformList(
  #       fsApply(tube, function(elem) parameters(elem)$name) %>%
  #         as.data.frame() %>%
  #         unique() %>%
  #         as.character() %>%
  #         subset(.data, !is.na(.data)),
  #       alpha_transf
  #     ))
  #   })
  # }
  return(fcs)
}

#' Title
#' Ugly, but the best way to transform the gates etc the same way
#' @param val Numeric Vector
#' @param transf Transform? Logical
#' @param transf_meth Transformation Method, Character Vector
#'
#' @return Numeric Vector
#' @export
#'
transf_val <- function(val, transf = TRUE,
                       transf_meth = "logicleTransform") {
  # TODO Refactoring
  if (transf) {
    x <- matrix(val)
    colnames(x) <- "value"
    flowFrame(x) %>%
      transform(transformList(
        "value",
        do.call(transf_meth, list())
      )) %>%
      flowCore::exprs() %>%
      as.numeric()
  } else {
    val
  }
}
