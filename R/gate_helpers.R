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
  if (!chan_x %in% colnames(fcs$lookup_matrix)) {
    chan_x_orig <- chan_x
    chan_x <- lookup_chan(chan_x,
                          lookup_matrix = lookup_matrix,
                          tube_position = tube_pos_stained)
  }
  chan_y_orig <- chan_y
  if (!chan_y %in% colnames(fcs$lookup_matrix)) {
    chan_y_orig <- chan_y
    chan_y <- lookup_chan(chan_y,
                          lookup_matrix = lookup_matrix,
                          tube_position = tube_pos_stained)
  }

  if (length(filter_names) == 0) filter_names <- NULL

  filter_channels <- sapply(filter_names, lookup_chan,
                            lookup_matrix = lookup_matrix,
                            tube_position = tube_pos_stained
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


#' Create an antibody-to-channel lookup table
#'
#' @param fcs a `diagnFCS` object with slot `data` conatining a list of uniform flowSets constituting different sample aliquots
#'   ("tubes")
#'
#' @details Internally calls upon flowCore::markernames
#' @return a `diagnFCS` object with a tibble in slot `lookup_matrix`
create_lookup_matrix <- function(fcs) {
  fcs$lookup_matrix <- mapply(function(fs, tubs) {
    nams <- flowCore::markernames(fs)
    if (typeof(nams) == "list"){
      # lapply flowCore::markernames over fs
      marker_list <- mapply(flowCore::markernames, fs)
      if(typeof(marker_list) == "list"){
        marker_list <- dplyr::bind_rows(marker_list) %>%
          dplyr::mutate(
            dplyr::across(
              dplyr::everything(),
              function(val) ifelse(is.na(val), "NA", val)))
      } else {
        marker_list <- t(marker_list)
      }

      nam_matrix <- marker_list %>%
        vctrs::vec_count()
      # Interpretation is clear, see ?flowCore::markernames
      different_logic <- apply(
        as.data.frame(nam_matrix$key)[2:nrow(nam_matrix$key),], 1,
        function(ro) ro != nam_matrix$key[1,]) %>%
        apply(1, any)
      different_char <- as.data.frame(nam_matrix$key)[,different_logic] %>%
        as.data.frame() %>%
        apply(2, paste, collapse = " vs. ")
      warning(
        "Inconsistent marker names for tube ", tubs,
        "\nConflicting Values: ", paste(different_char, collapse = " / "),
        "\nCount: ", paste0(nam_matrix$count, collapse = " vs. "))
      nam_matrix$key[1,]
    } else nams
  },
  fcs$data, seq_along(fcs$data), SIMPLIFY = FALSE) %>%
    dplyr::bind_rows()%>%
    dplyr::mutate(
      dplyr::across(
        dplyr::everything(),
        dplyr::na_if, "NA"
        ))
  return(fcs)
  # TODO Check for homgeneity of fluorophore names
  # TODO Better handling for inconsistent marker names for tubes
}

#' Look up fluorophore
#'
#' Quickly look up a fluorophore for a specified antibody using a flowSet-level
#' lookup matrix. This complements the flowFrame-level function `flowCore::getChannelMarker()`
#'
#' @param antibody `character` Vector of length one
#' @param lookup_matrix `tibble::tibble` Lookup Matrix as generated by
#'   `create_lookup_matrix()`
#' @param tube_position `numeric` Tube Position as in `fcs$data` / `fcs$lookup_matrix`
#'
#' @return Character Vector
lookup_chan <- function(antibody,
                        lookup_matrix,
                        tube_position
                        # TODO stained_tube_position
                        ) {
  stopifnot(is.character(antibody))
  stopifnot(tibble::is_tibble(lookup_matrix))
  stopifnot(is.numeric(tube_position))

  lookup <- colnames(lookup_matrix)[
      which(lookup_matrix[tube_position,] == antibody)
    ]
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
#' @param tube_position positon of tube, passed to [lookup_chan()]
#' @param ... Passed to the called gating method
#' @param lookup_matrix Lookup matrix for tube as generated by [create_lookup_matrix()]
#'
#' @return rectangleGate for gate_method = "quantile"
thresh <- function(marker, lookup_matrix, tube_position, ...,
                   rawdata, gate_method = "quantile",
                   data = NULL, gaterange = NULL,
                   quantiles = NULL) {
  # Look up fluorophore for antibody
  chan <- lookup_chan(antibody = marker,
                      lookup_matrix = lookup_matrix,
                      tube_position = tube_position)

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
          marker = marker, tube_position = tube_position,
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
          marker = marker, tube_position = tube_position,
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
          marker = marker, tube_position = tube_position,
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
          marker = marker, tube_position = tube_position,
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
          marker = marker, tube_position = tube_position,
          rawdata = rawdata, gate_method = "quantile",
          data = data, gaterange = gaterange, quantiles = quantiles
        )
      }
    )
  }
}
