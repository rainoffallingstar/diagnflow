#' Create biplot for all samples in the specified diagnFCS slot
#'
#' @param fcs diagnFCS object
#' @param output_dir character(1), files are saved to
#'   [output_dir]/filt/QC_plots/[names(fcs[[slot_in]])[[tube_pos_stained]]_chan_x_chan_y].pdf
#'
#'
#' @param chan_x,chan_y character(1), Channel to plot against each other, can be
#'   a fluorophore or antibody name
#' @param tube_pos_unstained Integer(1), Tube Position in fcs[[slot_in]]
#' @param tube_pos_stained Integer(1), Tube Position in fcs[[slot_in]]
#' @param filter_names character(n), Names under which the filters to be plotted are
#'   saved in fcs$filt$obj; Beware that this is not the name specified in the
#'   flowCore::filter call.
#' @param align_scales logical(1), Should the y scales be aligned? Calls
#'   aplot::ylim2
#' @param y_transform,x_transform Function to call on the x-axis, defaults to
#'   [ggcyto::scale_y_flowjo_biexp] / [ggcyto::scale_y_flowjo_biexp]; Can be set
#'   to NULL if not transformation is needed
#' @param slot_in character(1), Slot the data is saved in
#' @param verbose logical(1), Progress messages Y/N
#'
#' @return Called to plot the figures to file, invisibly returns a list of
#'   ggplots
#' @export
#'
#' @examples
create_QCplot <- function(fcs, output_dir,
                          chan_x, chan_y,
                          tube_pos_unstained,
                          tube_pos_stained,
                          filter_names, align_scales = FALSE,
                          y_transform = ggcyto::scale_y_flowjo_biexp,
                          x_transform = ggcyto::scale_x_flowjo_biexp,
                          slot_in = "clean", verbose = FALSE){
  # Resolve Samples
  chan_x_orig <- chan_x
  if(!chan_x %in% rownames(lookup_matrix)){
    chan_x_orig <- chan_x
    chan_x <- lookup_chan(chan_x, tubepos = tube_pos_stained)
  }
  chan_y_orig <- chan_y
  if(!chan_y %in% rownames(lookup_matrix)){
    chan_y_orig <- chan_y
    chan_y <- lookup_chan(chan_y, tubepos = tube_pos_stained)
  }

  if (verbose) message("Plotting QC plots for ", chan_y_orig, " vs. ",
                       chan_x_orig, " in ", names(fcs[[slot_in]])[[tube_pos_stained]])
  # Progress Bar
  pb <- utils::txtProgressBar(min = 0,
                              max = length(fcs[[slot_in]][[tube_pos_stained]]),
                              style = 3)
  # Write to pdf
  pdf(file.path(output_dir, "filt", "QC_plots", paste0(
    names(fcs[[slot_in]])[[tube_pos_stained]],
    "_", chan_x_orig, "_", chan_y_orig, ".pdf")),
    onefile = TRUE, paper = "a4r", width = 11, height = 8)
  # Loop over samples
  # plotlist <-  ggcyto::ggcyto(
  #   fcs[[slot_in]][[2]], aes_string("FSC.A", lookup_chan("CD19", 1))) +
  #   geom_hex(bins = 128)
  plotlist <- mapply(
    function(unstained, ffname, filtobj, stained){
      # update progress bar
      utils::setTxtProgressBar(pb, utils::getTxtProgressBar(pb) + 1)

      # Exclude clutter
      channels <- pData(unstained@parameters)$name
      cluttermat <- matrix(Inf, nrow = 2, ncol = length(channels),
                           dimnames=list(c("min", "max"),
                                         channels))
      cluttermat[1,] <- pData(unstained@parameters)$minRange * 0.25
      clutterfilt <- rectangleGate(cluttermat)

      # Plot
      plot1 <- (ggcyto::ggcyto(unstained[clutterfilt,],
                               aes_string(x = chan_x, y = chan_y)) +
                  geom_hex(bins = 128) +
                  # geom_hline(yintercept = filtobj@min) +
                  # scale_fill_gradientn(colours = gray.colors(9)) +
                  y_transform() +
                  theme_minimal() +
                  theme(legend.position = "bottom") +
                  ggtitle(paste(
                    ffname, "CD19"
                  ))) %>%
        ggcyto::as.ggplot() %>%
        suppressMessages()

      plot2 <- (ggcyto::ggcyto(stained[clutterfilt,],
                               aes_string(x = chan_x, y = chan_y)) +
                  geom_hex(bins = 128) +
                  ggcyto::geom_gate(filtobj) +
                  # geom_hline(yintercept = filtobj@min) +
                  # scale_fill_gradientn(colours = gray.colors(9)) +
                  y_transform() +
                  theme_minimal() +
                  theme(legend.position = "bottom") +
                  ggtitle(paste(
                    ffname, "CD19", "Filtered"
                  ))) %>%
        ggcyto::as.ggplot() %>%
        suppressMessages()

      if(align_scales){
        plot1 <- (plot1 +
                    aplot::ylim2(plot2)) %>%
          suppressMessages()
        plot2 <- (plot2 +
                    aplot::ylim2(plot2)) %>%
          suppressMessages()
      }

      print(plot1 + plot2) %>%
        suppressWarnings()
    },
    as(fcs[[slot_in]][[tube_pos_unstained]], "list"),
    sampleNames(fcs[[slot_in]][[tube_pos_unstained]]),
    (fcs$filt$obj[[filter_names]]),
    as(fcs[[slot_in]][[tube_pos_stained]], "list"), # as(fcs$filt$tubes[[2]], "list"),
    SIMPLIFY = FALSE) %>% purrr::flatten()
  dev.off()
  # Close Progress Bar
  close(pb)
  invisible(plotlist)
}



#' Create lookup matrix for antibodies used in each tube
#'
#' For convenience in the downstream workflow. Also serves as a quality control.
#'
#' @param data List of uniform flowSets constituting different sample aliquots ("tubes")
#' @param regex Regular Expression defining FCS header fields of interest
#' @details Use "^\\$P\\d+S$" to focus on antibodies or e.g. "^\\$P\\d+N$" for the used fluorophores.
#' @return Character Matrix
#' @export
#'
create_antibody_matrix <- function(data, regex = "^\\$P\\d+S$") {
  stopifnot(is.character(regex))
  # Looping through all tubes
  # antibodies is a list of named character vectors
  antibodies <- lapply(data, function(data) {
    # Looping through all samples of that tube
    # tubeantib is a named character or NULL
    # NULL if all values are NA
    tubeantib <- flowCore::fsApply(data, function(elem) {
      # Identifiying relevant header fields
      relevfields <- stringr::str_detect(names(elem@description), regex)
      # Grabbing those relevant fields
      antib <- elem@description[relevfields] %>%
        # List to named character vector
        unlist()
      # as_tibble_row fails on NULL input
      if (!is.null(antib)) {
        # Removes the row names and feels nicer to handle
        # Maybe unnecessary
        antib <- tibble::as_tibble_row(antib, .name_repair = "unique")
        colnames(antib) <- vctrs::vec_as_names(colnames(antib),
                                               repair = "unique",
                                               quiet = TRUE
        )
      }
      return(antib)
    })
    nonull <- sum(sapply(tubeantib, is.null))
    if (nonull != length(tubeantib) & nonull != 0) {
      rlang::warn(paste(
        "In one presumed control tube antibodies are noted for",
        length(tubeantib) - nonull, "of",
        length(tubeantib), "samples.",
        "All antibody names for this tube are set to NA."
      ))
      tubeantib <- NULL
    }
    tubeantib <- tubeantib %>%
      unique() %>%
      unlist()
    if (!is.null(nrow(tubeantib))) {
      if (nrow(tubeantib) != 1) {
        rlang::abort(paste(
          "Heterogenous dataset:", nrow(tubeantib),
          "different antibody combinations"
        ))
      }
    }
    return(tubeantib)
  })
  maxantiblength <- max(sapply(antibodies, length))
  antibodies <- mapply(function(ro, roname) {
    if (is.null(ro)) {
      ro <- c("tube" = roname, rep(NA, maxantiblength))
    } else {
      ro <- c(
        "tube" = roname, ro,
        rep(NA, maxantiblength - length(ro))
      )
    }
    return(ro)
  }, antibodies, names(antibodies), SIMPLIFY = FALSE)
  columnnames <- sapply(antibodies, names) %>%
    apply(1, dplyr::na_if, "") %>%
    stats::na.omit() %>%
    unique()

  if (nrow(columnnames) != 1) {
    rlang::abort(paste(
      "Heterogenous dataset:",
      nrow(columnnames),
      "different header field name combinations"
    ))
  }
  contrtubes <- sapply(antibodies, function(ro) is.na(ro) %>% sum() != 0)
  antibodies[contrtubes] <-
    lapply(antibodies[contrtubes], function(ro) {
      names(ro) <- as.character(columnnames)
      return(ro)
    })
  # antibodies <- mapply(function(ro, roname){
  #   ro <- c("tube" = roname, ro)
  # }, antibodies, names(antibodies))
  antibodies %>%
    dplyr::bind_rows() %>%
    return()
}


#' Create an antibody-to-channel lookup table
#'
#' @param data List of uniform flowSets constituting different sample aliquots ("tubes")
#'
#' @details Internally calls upon the function create_antibody_matrix twice with the parameters regex = "^\\$P\\dS$" and regex = "^\\$P\\dN$" respectively, then creates a lookup matrix combining the two outputs
#' @return A Character Matrix
#' @export
#'
create_lookup_matrix <- function(data) {
  antibmat <- create_antibody_matrix(data = data, regex = "^\\$P\\d+S$")
  fluormat <- create_antibody_matrix(data = data, regex = "^\\$P\\d+N$")
  relevcol <- colnames(antibmat) %>%
    stringr::str_replace("S", "N")
  fluormat <- fluormat[relevcol]
  fluorophores <- fluormat[, -1] %>%
    unique()
  if (nrow(fluorophores) != 1) {
    rlang::abort(paste(
      "Heterogenous dataset:",
      nrow(fluormat),
      "different flurophore combinations"
    ))
  }
  out <- stringr::str_replace_all(as.character(fluorophores), "-", ".")
  names(out) <- names(fluorophores) %>%
    stringr::str_replace("N", "S")
  dplyr::bind_rows(
    antibmat,
    c(
      "tube" = "fluorophore",
      out
    )
  ) %>%
    return()
}

#' Look up fluorophore
#'
#' Quickly look up a fluorophore for a specified antibody
#'
#' @param antibody Character Vector of length one
#' @param tubename Tube Number if tubes have names tube\d
#' @param tubepos Tube Position as a more reasonable alternative
#'
#' @return Character Vector
#' @export
#'
lookup_chan <- function(antibody, tubename = NULL, tubepos = NULL) {
  stopifnot(is.character(antibody))
  stopifnot(!is.null(tubename) | !is.null(tubepos))
  if(!is.null(tubename)){
    stopifnot(is.numeric(tubename))
    lookup <- rownames(lookup_matrix)[
      which(lookup_matrix[,paste0("tube", tubename)] == antibody)]} else {
        lookup <- rownames(lookup_matrix)[
          which(lookup_matrix[,tubepos] == antibody)]
      }
  if (length(lookup) != 1) {
    return(NA)
  }
  return(lookup)
}

#' Create a threshold from an unstained tube
#'
#' To implement: Use basic clustering here.
#' @param marker Antibody
#' @param tube Tube
#' @param quantiles Quantiles used
#' @param rawdata Unstained flowFrame
#' @param gating_method Used gating Method
#' @param data Stained flowFrame, not necessary for gating_method = "quantile"
#'
#' @return rectangleGate for gating_method = "quantile"
#' @export
#'
thresh <- function(marker, tube,
                   rawdata, gating_method = "quantile",
                   data = NULL, gaterange = 1e3,
                   quantiles = c(
                     1 - 10^(-3),
                     1 - 5 * 10^(-3),
                     1 - 10^(-2)
                   )) {
  # Look up fluorophore for antibody
  chan <- lookup_chan(marker, tube)

  # Calculate threshold from raw data
  if(gating_method == "quantile"){
    if(nrow(rawdata) == 0){
      filt_thresh <- 0
    } else {
      filt_thresh <-
        flowCore::exprs(rawdata)[, chan] %>%
        stats::quantile(probs = quantiles, type = 7) %>%
        mean()
    }

    # Return FilterObject
    # Using rlang::exec to use quasi-quotation of channel name
    rlang::exec("rectangleGate",
                filterId = marker,
                !!chan := c(filt_thresh, Inf))
  } else if(gating_method == "norm2"){
    flowStats::norm2Filter(chan, "SSC.A", filterId = marker)
  }  else if(gating_method == "mindens"){
    # flowStats::rangeGate(data, chan, filterId = marker, sd = 0) %>% return()
    tryCatch({
      openCyto::gate_mindensity2(data, chan, filterId = marker,
                                 gate_range = gaterange)},
      error = function(e){
        warning("openCyto::gate_mindensity2 failed,",
                "falling back to quantile gating.")
        thresh(marker = marker, tube = tube,
               rawdata = rawdata, gating_method = "quantile",
               data = data, gaterange = gaterange, quantiles = quantiles)})
  }
}
