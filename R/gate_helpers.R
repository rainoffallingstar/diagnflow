#' Create biplot for all samples in the specified diagnFCS slot
#'
#' @param fcs diagnFCS object
#' @param chan_x,chan_y character(1), Channel to plot against each other, can be
#'   a fluorophore or antibody name
#' @param tube_pos_unstained Integer(1), Tube Position in `fcs[[slot_in]]`
#' @param tube_pos_stained Integer(1), Tube Position in `fcs[[slot_in]]`
#' @param filter_names character(n), Names under which the filters to be plotted
#'   are saved in `fcs$filt$obj[[tube_pos_stained]]`; Beware that this is not
#'   the name specified in the flowCore::filter call.
#' @param align_scales logical(1), Should the y scales be aligned? Calls
#'   aplot::ylim2
#' @param transform Logical(1), transform using
#'   [flowWorkspace::flowjo_biexp_trans] Y/N
#' @param slot_in character(1), Slot the data is saved in
#' @param print_plots logical(1), Print plots
#' @param exclude_n_cells numeric(1), Exclude n top and n bottom cells in every
#'   channel, defaults to 0, negative values are ignored
#' @param dens_x,dens_y Whether to append a density plot to the x- or y-axis
#' @param geomrug Call ggplot2::geom_rug
#' @param verbose logical(1), Progress messages Y/N
#' @param progressbar logical(1), Display progress bar Y/N
#'
#' @return Invisibly returns a list of ggplots, also prints them if print_plots
#'   is TRUE
#' @export
create_QCplot <- function(fcs, chan_x, chan_y,
                          tube_pos_unstained, tube_pos_stained,
                          filter_names = NULL, align_scales = FALSE,
                          transform = TRUE, verbose = FALSE,
                          slot_in = "clean", exclude_n_cells = 0,
                          dens_x = FALSE, dens_y = FALSE,
                          geomrug = FALSE, progressbar = FALSE,
                          print_plots = TRUE) {
  . <- "Prevent R CMD CHECK note"
  # Resolve Samples
  chan_x_orig <- chan_x
  if (!chan_x %in% rownames(lookup_matrix)) {
    chan_x_orig <- chan_x
    chan_x <- lookup_chan(chan_x, tubepos = tube_pos_stained)
  }
  chan_y_orig <- chan_y
  if (!chan_y %in% rownames(lookup_matrix)) {
    chan_y_orig <- chan_y
    chan_y <- lookup_chan(chan_y, tubepos = tube_pos_stained)
  }

  if (length(filter_names) == 0) filter_names <- NULL

  filter_channels <- sapply(filter_names, lookup_chan,
                            tubepos = tube_pos_stained
  )

  filtobjs <- lapply(
    seq_along(flowCore::sampleNames(fcs[[slot_in]][[tube_pos_stained]])),
    function(elemno) {
      lapply(
        fcs$filt$obj$tubes[[tube_pos_stained]],
        function(filtlis) filtlis[[elemno]]
      )
    }
  )
  names(filtobjs) <- flowCore::sampleNames(fcs[[slot_in]][[tube_pos_stained]])

  if(!is.null(tube_pos_unstained)){
    unstainedtubes <- fcs[[slot_in]][[tube_pos_unstained]]}
  stainedtubes <- fcs[[slot_in]][[tube_pos_stained]]

  # Transform Data if not transformed and gate based on transrformed data
  if (length(slot_in) == 1 & slot_in[[1]] == "data" & # Check 1a: Data not transformed
      # Check 1b: Gates based on transformed data
      grepl("_transf_",
            strsplit(fcs$id$preprocess, "/",
                     fixed = TRUE)[[1]][[1]])) {
    # Check 2: Which gates
    # TODO check channels of filter objects instead of hard-coding filter names
    if ("Debris" %in% filter_names) {
      fun_scatter <- regexpr(pattern = "(?<=transf\\.fun\\.scatter_)[^_]*",
                             fcs$id$preprocess, perl = TRUE) %>%
        regmatches(fcs$id$preprocess, .)
      if (!grepl("mclMultiv", fun_scatter)){
        if(verbose) message("Transforming channels ",
                            paste(c(chan_x, chan_y)[c(chan_x, chan_y) %in%
                                                      c("FSC.A", "FSC.H", "SSC.A")],
                                  sep = ", "),
                            " using ", fun_scatter, " to match the gate ",
                            filter_names)
        stainedtubes <- flowCore::transform(
          stainedtubes,
          flowCore::transformList(
            from = c(chan_x, chan_y)[c(chan_x, chan_y) %in%
                                       c("FSC.A", "FSC.H", "SSC.A")],
            to =  c(chan_x, chan_y)[c(chan_x, chan_y) %in%
                                      c("FSC.A", "FSC.H", "SSC.A")],
            tfun = do.call(fun_scatter, list()),
            transformationId = fun_scatter
          ))
        if(!is.null(tube_pos_unstained)){
          unstainedtubes <- flowCore::transform(
            unstainedtubes,
            flowCore::transformList(
              from = c(chan_x, chan_y)[c(chan_x, chan_y) %in%
                                         c("FSC.A", "FSC.H", "SSC.A")],
              to =  c(chan_x, chan_y)[c(chan_x, chan_y) %in%
                                        c("FSC.A", "FSC.H", "SSC.A")],
              tfun = do.call(fun_scatter, list()),
              transformationId = fun_scatter
            ))}
      } else {
        if(verbose) message("mclMultiv* transformations are quite cost-intensive",
                            "and thus not automatially applied here.\n",
                            "Gates might be plotted wrongly.")
      }
    } else {
      fun_fluor <- regexpr(pattern = "(?<=transf\\.fun\\.fluor_)([^_]*)",
                           fcs$id$preprocess, perl = TRUE) %>%
        regmatches(fcs$id$preprocess, .)
      if (!grepl("mclMultiv", fun_fluor)){
        if(verbose) message("Transforming channels ",
                            paste(c(chan_x, chan_y)[!c(chan_x, chan_y) %in%
                                                      c("FSC.A", "FSC.H", "SSC.A")],
                                  sep = ", "),
                            " using ", fun_fluor, " to match the gate ",
                            filter_names)
        warning("Automatic transformation of fluorescence channels",
                "isn't officially supported yet, use with caution.")
        stainedtubes <- flowCore::transform(
          stainedtubes,
          flowCore::transformList(
            from = c(chan_x, chan_y)[!c(chan_x, chan_y) %in%
                                       c("FSC.A", "FSC.H", "SSC.A")],
            to =  c(chan_x, chan_y)[!c(chan_x, chan_y) %in%
                                      c("FSC.A", "FSC.H", "SSC.A")],
            tfun = do.call(fun_fluor, list()),
            transformationId = fun_fluor
          ))
        if(!is.null(tube_pos_unstained)){
          unstainedtubes <- flowCore::transform(
            unstainedtubes,
            flowCore::transformList(
              from = c(chan_x, chan_y)[!c(chan_x, chan_y) %in%
                                         c("FSC.A", "FSC.H", "SSC.A")],
              to =  c(chan_x, chan_y)[!c(chan_x, chan_y) %in%
                                        c("FSC.A", "FSC.H", "SSC.A")],
              tfun = do.call(fun_fluor, list()),
              transformationId = fun_fluor
            ))}
      } else {
        if(verbose) message("mclMultiv* transformations are quite cost-intensive",
                            "and thus not automatially applied here.\n",
                            "Gates might be plotted wrongly.")
      }
    }
  }

  if (verbose) {
    message(
      "Plotting QC plots for ", chan_y_orig, " vs. ",
      chan_x_orig, " in ",
      names(fcs[[slot_in]])[[tube_pos_stained]]
    )
  }
  pb <- NA
  if (is.null(tube_pos_unstained)) {
    # Progress Bar
    if (progressbar) {
      pb <- utils::txtProgressBar(
        min = 0,
        max = length(fcs[[slot_in]][[tube_pos_stained]]),
        style = 3
      )
    }
    plotlist <- future.apply::future_mapply(
      create_QCbiplot,
      sample_names = flowCore::sampleNames(fcs[[slot_in]][[tube_pos_stained]]),
      ff = stainedtubes,
      filtobj = filtobjs,
      MoreArgs = list(
        exclude_n_cells = exclude_n_cells,
        chan_x = chan_x, chan_y = chan_y,
        filter_names = filter_names,
        filter_channels = filter_channels,
        transform = transform, verbose = verbose,
        dens_x = dens_x, dens_y = dens_y,
        geomrug = geomrug, progressbar = progressbar, pb = pb
      ),
      SIMPLIFY = FALSE, future.seed = TRUE
    )
  } else { # make two plots
    # Progress Bar
    if (progressbar) {
      pb <- utils::txtProgressBar(
        min = 0,
        max = 2 * length(fcs[[slot_in]][[tube_pos_stained]]),
        style = 3
      )
    }
    plotlist <- future.apply::future_mapply(
      create_QCbiplots,
      sample_names = flowCore::sampleNames(fcs[[slot_in]][[tube_pos_stained]]),
      unstained = unstainedtubes,
      stained = stainedtubes,
      filtobj = filtobjs,
      MoreArgs = list(
        exclude_n_cells = exclude_n_cells,
        chan_x = chan_x, chan_y = chan_y,
        filter_names = filter_names,
        filter_channels = filter_channels,
        transform = transform, verbose = verbose,
        align_scales = align_scales,
        dens_x = dens_x, dens_y = dens_y,
        geomrug = geomrug, progressbar = progressbar, pb = pb
      ),
      SIMPLIFY = FALSE, future.seed = TRUE
    )
  }

  # Close Progress Bar
  if (progressbar) close(pb)


  # Print plot
  if (print_plots) invisible(lapply(plotlist, print))

  # Return list of patched plots
  invisible(plotlist)
}

create_QCbiplot <- function(sample_names, ff, filtobj,
                            exclude_n_cells, chan_x, chan_y,
                            filter_names, filter_channels, transform,
                            dens_x = FALSE, dens_y = FALSE,
                            geomrug = FALSE, verbose = verbose,
                            pb, progressbar = FALSE) {
  if (exclude_n_cells > 0) {
    # Exclude top and bottom n cells in chan_x
    mat <- flowCore::exprs(ff)
    flowCore::exprs(ff) <- mat[order(mat[, chan_x]), ][
      (exclude_n_cells + 1):(nrow(mat) - exclude_n_cells),
    ]
    # Exclude top and bottom n cells in chan_y
    mat <- flowCore::exprs(ff)
    flowCore::exprs(ff) <- mat[order(mat[, chan_y]), ][
      (exclude_n_cells + 1):(nrow(mat) - exclude_n_cells),
    ]
  }

  # Create main plot
  plo <- ggcyto::ggcyto(ff, ggplot2::aes_string(x = chan_x, y = chan_y)) +
    ggplot2::geom_hex(bins = 128) +
    ggplot2::theme_minimal() +
    ggplot2::theme(legend.position = "none")

  # Plot gates
  for (filter_name in filter_names) {
    plo <- plo +
      ggcyto::geom_gate(filtobj[[filter_name]])

    # if (dens_x & filter_name == chan_x_orig) {
    #   plo_x <- plo_x +
    #     ggcyto::geom_gate(filtobjs[[filter_name]])
    # }
    # if (dens_y & filter_name == chan_y_orig) {
    #   plo_y <- plo_y +
    #     ggcyto::geom_gate(filtobjs[[filter_name]])
    # }
  }

  if (geomrug) plo <- plo + ggplot2::geom_rug(alpha = 1e2 / nrow(ff))

  if (dens_x) {
    plo_x <- ggcyto::ggcyto(ff, ggplot2::aes_string(x = chan_x)) +
      ggcyto::ggcyto_par_set(facet = ggplot2::facet_null()) +
      # Replicating the Kernel from openCyto::gate_mindesity / gate_mindesity2
      ggplot2::stat_density(geom = "line", adjust = 2) +
      ggplot2::theme_minimal() +
      ggplot2::theme(
        axis.text.y = ggplot2::element_blank(),
        axis.title.y = ggplot2::element_blank(),
        axis.ticks.y = ggplot2::element_blank(),
        panel.grid.major.y = ggplot2::element_blank(),
        panel.grid.minor.y = ggplot2::element_blank()
      )
  }
  if (dens_y) {
    plo_y <- ggcyto::ggcyto(ff, ggplot2::aes_string(y = chan_y)) +
      ggcyto::ggcyto_par_set(facet = ggplot2::facet_null()) +
      ggplot2::stat_density(geom = "line", adjust = 2) +
      ggplot2::theme_minimal() +
      ggplot2::theme(
        axis.text.x = ggplot2::element_blank(),
        axis.title.x = ggplot2::element_blank(),
        axis.ticks.x = ggplot2::element_blank(),
        panel.grid.major.x = ggplot2::element_blank(),
        panel.grid.minor.x = ggplot2::element_blank()
      )
  }



  # Transform
  if (transform) {
    plo <- plo +
      ggcyto::scale_x_flowjo_biexp() +
      ggcyto::scale_y_flowjo_biexp()

    if (dens_x) {
      plo_x <- plo_x +
        ggcyto::scale_x_flowjo_biexp()
    }
    if (dens_y) {
      plo_y <- plo_y +
        ggcyto::scale_y_flowjo_biexp()
    }
  }





  if (dens_x) {
    plo_x <- ggcyto::as.ggplot(plo_x)
    plo <- plo +
      ggplot2::theme(
        axis.text.x = ggplot2::element_blank(),
        axis.title.x = ggplot2::element_blank(),
        axis.ticks.x = ggplot2::element_blank()
      )
  }

  if (dens_y) {
    plo_y <- ggcyto::as.ggplot(plo_y)
    plo <- plo +
      ggplot2::theme(
        axis.text.y = ggplot2::element_blank(),
        axis.title.y = ggplot2::element_blank(),
        axis.ticks.y = ggplot2::element_blank()
      )
  }
  plo <- ggcyto::as.ggplot(plo)


  # Add Density plots to main plot
  if (dens_x & !dens_y) {
    plo <- patchwork::wrap_plots(plo, plo_x, ncol = 1)  +
      patchwork::plot_layout(
        nrow = 2, heights = c(10, 1),
        guides = "collect"
      )
  } else if (!dens_x & dens_y) {
    plo <- patchwork::wrap_plots(plo_y, plo, ncol = 2) +
      patchwork::plot_layout(
        ncol = 2, widths = c(1, 10),
        guides = "collect"
      )
  } else if (dens_x & dens_y) {
    plo <- patchwork::wrap_plots(plo_y, plo, patchwork::plot_spacer(),
                                 plo_x, ncol = 2) +
      patchwork::plot_layout(
        nrow = 2, heights = c(10, 1),
        ncol = 2, widths = c(1, 10),
        guides = "collect"
      )
  }

  # update progress bar
  if (progressbar) utils::setTxtProgressBar(pb, utils::getTxtProgressBar(pb) + 1)

  # Return plot
  invisible(plo)
}

create_QCbiplots <- function(sample_names, unstained, stained, filtobj,
                             exclude_n_cells, chan_x, chan_y,
                             filter_names, filter_channels,
                             transform, align_scales,
                             dens_x = FALSE, dens_y = FALSE,
                             geomrug = FALSE, verbose = TRUE,
                             pb, progressbar = FALSE) {
  plot1 <- create_QCbiplot(
    sample_names = sample_names,
    ff = unstained,
    filtobj = filtobj,
    exclude_n_cells = exclude_n_cells,
    chan_x = chan_x, chan_y = chan_y,
    filter_names = filter_names,
    filter_channels = filter_channels,
    transform = transform, verbose = verbose,
    dens_x = dens_x, dens_y = dens_y,
    geomrug = geomrug, progressbar = progressbar, pb
  )
  plot2 <- create_QCbiplot(
    sample_names = sample_names,
    ff = stained,
    filtobj = filtobj,
    exclude_n_cells = exclude_n_cells,
    chan_x = chan_x, chan_y = chan_y,
    filter_names = filter_names,
    filter_channels = filter_channels,
    transform = transform, verbose = verbose,
    dens_x = dens_x, dens_y = dens_y,
    geomrug = geomrug, progressbar = progressbar, pb
  )

  # Align scales
  if (align_scales) {
    plot1 <- plot1 + aplot::ylim2(plot2)
    plot2 <- plot2 + aplot::ylim2(plot2)
  }

  # Combine plot
  patched <- patchwork::wrap_plots(plot1, plot2, ncol = 1)

  # Return combined plot
  invisible(patched)
}

# TODO
# regate <- function(fcs){
#   fcs <- QC_comp(fcs, slot_in = "data", slot_out = "notrans", verbose = TRUE) |>
#     QC_outlier(lower_quantile_fluor = 1e-3,
#                upper_quantile_fluor = 1 - 1e-3,
#                slot_in = "notrans", slot_out = "notrans", verbose = TRUE) |>
#     QC_sat(cutoff = 262144 - 1e-5 * 262144,
#            slot_in = "notrans", slot_out = "notrans", verbose = TRUE)
# }

#' Create lookup matrix for antibodies used in each tube
#'
#' For convenience in the downstream workflow. Also serves as a quality control.
#'
#' @param data List of uniform flowSets constituting different sample aliquots
#'   ("tubes")
#' @param regex Regular Expression defining FCS header fields of interest
#' @details Use "^\\$P\\d+S$" to focus on antibodies or e.g. "^\\$P\\d+N$" for
#'   the used fluorophores.
#' @return Character Matrix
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
#' @param data List of uniform flowSets constituting different sample aliquots
#'   ("tubes")
#'
#' @details Internally calls upon the function create_antibody_matrix twice with
#'   the parameters regex = "^\\$P\\dS$" and regex = "^\\$P\\dN$" respectively,
#'   then creates a lookup matrix combining the two outputs
#' @return A Character Matrix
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
#' @param tubename Tube Number if tubes have names tube`number`
#' @param tubepos Tube Position as a more reasonable alternative
#'
#' @return Character Vector
lookup_chan <- function(antibody, tubename = NULL, tubepos = NULL) {
  stopifnot(is.character(antibody))
  stopifnot(!is.null(tubename) | !is.null(tubepos))
  if (!is.null(tubename)) {
    stopifnot(is.numeric(tubename))
    lookup <- rownames(lookup_matrix)[
      which(lookup_matrix[, paste0("tube", tubename)] == antibody)
    ]
  } else {
    lookup <- rownames(lookup_matrix)[
      which(lookup_matrix[, tubepos] == antibody)
    ]
  }
  if (length(lookup) != 1) {
    return(NA)
  }
  return(lookup)
}

#' Create a threshold from an unstained tube
#'
#' To implement: Use basic clustering here.
#'
#' @param marker Antibody
#' @param quantiles Quantiles for gate_method = "quantile"
#' @param rawdata Unstained flowFrame
#' @param gate_method Used gating Method
#' @param data Stained flowFrame, not necessary for gate_method = "quantile"
#' @param gaterange Range in channel where the gate may be placed for
#'   gate_method = "mindens"
#' @param tubepos positon of tube, passed to [lookup_chan()]
#' @param ... Passed to the called gating method
#'
#' @return rectangleGate for gate_method = "quantile"
thresh <- function(marker, tubepos, ...,
                   rawdata, gate_method = "quantile",
                   data = NULL, gaterange = NULL,
                   quantiles = NULL) {
  # Look up fluorophore for antibody
  chan <- lookup_chan(antibody = marker, tubepos = tubepos)

  # Calculate threshold from raw data
  if (gate_method == "quantile") {
    if (nrow(rawdata) == 0) {
      filt_thresh <- 0
    } else {
      filt_thresh <-
        flowCore::exprs(rawdata)[, chan] %>%
        stats::quantile(probs = quantiles, type = 7, ...) %>%
        mean()
    }

    # Return FilterObject
    # Using rlang::exec to use quasi-quotation of channel name
    rlang::exec(flowCore::rectangleGate,
                filterId = marker,
                !!chan := c(filt_thresh, Inf)
    )
  } else if (gate_method == "norm2") {
    flowStats::norm2Filter(chan, "FSC.A", filterId = marker)
  } else if (gate_method == "tail") {
    stop("Not supported in current openCyto version")
    # openCyto::gate_tail(
    #   fr = rawdata,
    #   tol = 0.01,
    #   gate_range = gaterange,
    #   filterId = marker,
    #   channel = chan,
    #   ...
    # )
  } else if (gate_method == "mindens2") {
    # flowStats::rangeGate(data, chan, filterId = marker, sd = 0) %>% return()
    tryCatch(
      {
        openCyto::gate_mindensity2(data, chan,
                                   filterId = marker,
                                   gate_range = gaterange,
                                   positive = TRUE,
                                   pivot = TRUE,
                                   ...
        )
      },
      error = function(e) {
        warning(
          "openCyto::gate_mindensity2 failed with error: ", e,
          "falling back to quantile gating."
        )
        thresh(
          marker = marker, tubepos = tubepos,
          rawdata = rawdata, gate_method = "quantile",
          data = data, quantiles = quantiles
        )
      }
    )
  } else if (gate_method == "tailstained") {
    # flowStats::rangeGate(data, chan, filterId = marker, sd = 0) %>% return()
    tryCatch(
      {
        stop("Not supported in current openCyto version")
        # openCyto::gate_tail(data, chan,
        #                     filterId = marker, strict = FALSE,
        #                     side = "left", auto_tol = TRUE,
        #                     positive = TRUE,
        #                     ...
        # )
      },
      error = function(e) {
        warning(
          "openCyto::gate_tail failed with error: ", e,
          "\nFalling back to quantile gating."
        )
        thresh(
          marker = marker, tubepos = tubepos,
          rawdata = rawdata, gate_method = "quantile",
          data = data, gaterange = gaterange, quantiles = quantiles
        )
      }
    )
  } else if (gate_method == "flowclust1d") {
    # flowStats::rangeGate(data, chan, filterId = marker, sd = 0) %>% return()
    tryCatch(
      {
        openCyto::gate_flowclust_1d(data, chan,
                                    filterId = marker,
                                    K = 2,
                                    cutpoint_method = "min_density",
                                    ...
        ) %>% suppressMessages()
      },
      error = function(e) {
        warning(
          "openCyto::gate_flowclust_1d failed with error: ", e,
          "\nFalling back to quantile gating."
        )
        thresh(
          marker = marker, tubepos = tubepos,
          rawdata = rawdata, gate_method = "quantile",
          data = data, quantiles = quantiles
        )
      }
    )
  } else if (gate_method == "rangeGate") {
    # flowStats::rangeGate(data, chan, filterId = marker, sd = 0) %>% return()
    tryCatch(
      {
        flowStats::rangeGate(data, chan,
                             filterId = marker,
                             ...
        ) %>% suppressMessages()
      },
      error = function(e) {
        warning(
          "openCyto::gate_flowclust_1d failed with error: ", e,
          "\nFalling back to quantile gating."
        )
        thresh(
          marker = marker, tubepos = tubepos,
          rawdata = rawdata, gate_method = "quantile",
          data = data, quantiles = quantiles
        )
      }
    )
  } else if (gate_method == "mindens") {
    # flowStats::rangeGate(data, chan, filterId = marker, sd = 0) %>% return()
    tryCatch(
      {
        openCyto::gate_mindensity(data, chan,
                                  filterId = marker,
                                  positive = TRUE,
                                  ...
        )
      },
      error = function(e) {
        warning(
          "openCyto::gate_mindensity failed with error: ", e,
          "\nFalling back to quantile gating."
        )
        thresh(
          marker = marker, tubepos = tubepos,
          rawdata = rawdata, gate_method = "quantile",
          data = data, gaterange = gaterange, quantiles = quantiles
        )
      }
    )
  }
}
