#' Wrapper for various flow cytometry gating functions
#'
#' @param fcs diagnFCS object with non-empty slot "clean"
#' @param directory character(1), path to save output to, checked for existence
#' @param id Folder name of output folder, folder generated if not existent
#' @param verbose Print error messages?
#' @param gating_method Gating Function, TODO
#' @param quantiles Quantiles used for quantile gating
#' @param gaterange Passed to methods such as ggcyto::gate_mindensity2
#' @param alpha Gating parameters as a named list; overwrites quantiles and gaterange
#' @param QC_plots Visualize every performed gating step
#' @param ... Parameters for used gating function, TODO
#'
#' @details
#' Gated subpopulations are saved in slot "filt".
#'
#' The folder specified in id can be identical to the one specified in
#' [preprocess()], which might be a good idea to keep a clear folder
#' structure. The wrapper [evaluate_grid()] implements this.
#'
#' @return diagnFCS object
#' @export
#' @import patchwork
gate <- function(fcs, directory = NULL, id = NULL, verbose = TRUE,
                 gating_method = NULL, quantiles = c(0.7, 0.8, 0.9),
                 gaterange = c(0, 1e3), alpha = NULL,
                 QC_plots = FALSE, align_scales = FALSE,
                 y_transform = ggcyto::scale_y_flowjo_biexp,
                 x_transform = ggcyto::scale_x_flowjo_biexp,
                 ...) {

  # Checking the output folder
  # Bare minimum of bad value handling
  # Directory
  if(!is.null(directory)){
    stopifnot(length(directory) == 1)
    stopifnot(dir.exists(directory))
    fcs$dir$gate <- path.expand(directory)
  } else {
    stopifnot(!is.null(fcs$dir$preprocess))
    fcs$dir$gate <- fcs$dir$preprocess
    directory <- fcs$dir$preprocess
  }

  # ID
  if(!is.null(id)){
    if (is.numeric(id)) id <- as.character(id)
    stopifnot(is.character(id) && length(id) == 1)
    fcs$id$gate <- id
  } else {
    stopifnot(!is.null(fcs$id$preprocess))
    fcs$id$gate <- fcs$id$preprocess
    id <- fcs$id$preprocess
  }

  # Create directory for downstream output
  output_dir <- file.path(directory, id)
  if (!dir.exists(file.path(output_dir, "filt", "QC_plots"))) {
    dir.create(file.path(output_dir, "filt", "QC_plots"), recursive = TRUE)
  }

  # Gating modality
  if (length(gating_method) != 1 |
      !gating_method[1] %in% c("quantile", "norm2", "mindens")) {
    stop(paste0(
      "'",
      paste0(gating_method, collapse = "', '"),
      "'", " is not a valid gating method."
    ))
  }


  # Gating
  # ----loop-choose-quantile---------------------------------------------------
  if(!is.null(alpha$gate)){
    warning("Please use alpha$quantiles instead of alpha$gate.")
    message("Replacing parameter quantiles", quantiles, "with alpha$gate")
    quantiles <- alpha$gate
  } else if(!is.null(alpha$quantiles)){
    message("Replacing parameter quantiles", quantiles,
            "with alpha$quantiles")
    quantiles <- alpha$quantiles
  }
  if(!is.null(alpha$gaterange)){
    message("Replacing parameter gaterange", gaterange,
            "with alpha$gaterange")
    gaterange <- alpha$gaterange
  }

  if(verbose){
    message("Quantiles used for Quantile Gating: ",
            paste(sort(quantiles), collapse = ", "))
    message("Gate Range used for other gating: ",
            paste(sort(gaterange), collapse = ", "))}



  ## Threshold CD19-positive cells in tube 1
  if (verbose) message("Gating for CD19 in tube 1")

  ### ----loop-threshold-CD19--------------------------------------------------
  thresh_warnings <- NULL
  warn_handler <- function(w) {
    thresh_warnings <<- c(thresh_warnings, list(w))
    invokeRestart("muffleWarning")
  }
  fcs$filt$obj$cd19 <- withCallingHandlers({
    mapply(function(sample_names, rawdata, data) {
      thresh(
        marker = "CD19",
        tube = 1,
        quantiles = quantiles,
        gaterange = gaterange,
        gating_method = gating_method,
        rawdata = rawdata,
        data = data
      )
    },
    flowCore::sampleNames(fcs$clean[[2]]),
    rawdata = fcs$clean[[1]],
    data = fcs$clean[[2]], SIMPLIFY = FALSE)
  }, warning = warn_handler)

  ### ----loop-use-threshold-CD19----------------------------------------------
  fcs$filt$amount$cd19 <- mapply(function(data, filt) {
    filter(data, filt) %>%
      summary()
  },
  fcs$clean[[2]],
  fcs$filt$obj$cd19)

  fcs$filt$tubes <- lapply(rep("list", length(fcs$clean)), new)

  fcs$filt$tubes[[1]] <- fcs$clean[[1]]
  fcs$filt$tubes[[2]] <- mapply(function(data, filt) {
    Subset(data, filt)
  },
  fcs$clean[[2]],
  fcs$filt$obj$cd19) %>%
    as("flowSet")

  if(QC_plots){
    pdf(file.path(output_dir, "filt", "QC_plots", paste0(
      names(fcs[["clean"]])[[2]],
      "_", "FSC.A", "_", "CD19", ".pdf")),
      onefile = TRUE, paper = "a4r", width = 11, height = 8)
    create_QCplot(fcs = fcs, chan_x = "FSC.A", chan_y = "CD19",
                  tube_pos_unstained = 1,
                  tube_pos_stained = 2,
                  filter_names = "cd19", align_scales = align_scales,
                  slot_in = "clean", verbose = verbose,
                  y_transform = y_transform,
                  x_transform = x_transform)
    dev.off()
  }


  #### Define Quantile for Lambda/Kappa and CD4/CD8

  ## ----loop-quantile-kappa/lambda-------------------------------------------
  # quantiles2 <- c(
  # 1-10^(-2),
  # 1-5*10^(-2),
  # 1-10^(-1)
  # )

  # Keeo same alpha for Kappa/Lambda
  quantiles2 <- quantiles
  quantiles2



  #### fcs$filter CD19-positive Lambda-negative

  ## ----loop-build-threshold-lambda-------------------------------------------------------------------------
  if (verbose) message("Gating for LC")
  fcs$filt$obj$lambda <- withCallingHandlers({
    mapply(function(sample_names, rawdata, data) {
      thresh(
        marker = "Lambda",
        tube = 1,
        quantiles = quantiles2,
        gaterange = gaterange,
        gating_method = gating_method,
        rawdata = rawdata,
        data = data
      )
    },
    flowCore::sampleNames(fcs$filt$tubes[[2]]),
    rawdata = fcs$clean[[1]],
    data = fcs$filt$tubes[[2]], SIMPLIFY = FALSE)},
    warning = warn_handler)



  #### fcs$filter CD19-positive Kappa-negative

  ## ----loop-build-threshold-kappa--------------------------------------------------------------------------
  fcs$filt$obj$kappa <- withCallingHandlers({
    mapply(function(sample_names, rawdata, data) {
      thresh(
        marker = "Kappa",
        tube = 1,
        quantiles = quantiles2,
        gaterange = gaterange,
        gating_method = gating_method,
        rawdata = rawdata,
        data = data
      )
    },
    flowCore::sampleNames(fcs$filt$tubes[[2]]),
    rawdata = fcs$clean[[1]],
    data = fcs$filt$tubes[[2]], SIMPLIFY = FALSE)}, warning = warn_handler)



  #### fcs$filter CD19+/Kappa-/Lambda+

  ## ----loop-use-threshold-Lambda---------------------------------------------------------------------------
  fcs$filt$amount$lambda <- mapply(function(data, filt, filt2) {
    filter(
      data,
      filt & !filt2
    ) %>%
      summary()
  },
  fcs$filt$tubes[[2]],
  fcs$filt$obj$lambda,
  fcs$filt$obj$kappa)

  fcs$filt$pos$lambda <- mapply(function(data, filt, filt2) {
    Subset(
      data,
      filt & !filt2
    )
  },
  fcs$filt$tubes[[2]],
  fcs$filt$obj$lambda,
  fcs$filt$obj$kappa)

  #### fcs$filter CD19+/Lambda-/Kappa+

  ## ----loop-use-threshold-Kappa----------------------------------------------------------------------------
  fcs$filt$amount$kappa <- mapply(function(data, filt, filt2) {
    filter(
      data,
      !filt & filt2
    ) %>%
      summary()
  },
  fcs$filt$tubes[[2]],
  fcs$filt$obj$lambda,
  fcs$filt$obj$kappa)

  fcs$filt$pos$kappa <- mapply(function(data, filt, filt2) {
    Subset(
      data,
      !filt & filt2
    )
  },
  fcs$filt$tubes[[2]],
  fcs$filt$obj$lambda,
  fcs$filt$obj$kappa)


  ### CD3 in tube 2
  if (verbose) message("Gating for CD3 in tube 2")

  ## ----loop-build-threshold-CD3----------------------------------------------------------------------------
  fcs$filt$obj$cd3 <- withCallingHandlers({
    mapply(function(sample_names, rawdata, data) {
      thresh(
        marker = "CD3",
        tube = 2,
        quantiles = quantiles,
        gaterange = gaterange,
        gating_method = gating_method,
        rawdata = rawdata,
        data = data
      )
    },
    flowCore::sampleNames(fcs$filt$tubes[[2]]),
    rawdata = fcs$clean[[1]],
    data = fcs$clean[[3]], SIMPLIFY = FALSE)}, warning = warn_handler)


  #### fcs$filter Cells

  ## ----loop-use-threshold-CD3------------------------------------------------------------------------------
  fcs$filt$amount$cd3 <- mapply(function(data, filt) {
    filter(data, filt) %>%
      summary()
  }, fcs$clean[[3]], fcs$filt$obj$cd3)

  fcs$filt$tubes[[3]] <- mapply(function(data, filt) {
    Subset(data, filt)
  }, fcs$clean[[3]], fcs$filt$obj$cd3) %>%
    as("flowSet")

  if(QC_plots){
    pdf(file.path(output_dir, "filt", "QC_plots", paste0(
      names(fcs[["clean"]])[[3]],
      "_", "FSC.A", "_", "CD3", ".pdf")),
      onefile = TRUE, paper = "a4r", width = 11, height = 8)
    create_QCplot(fcs = fcs, chan_x = "FSC.A", chan_y = "CD3",
                  tube_pos_unstained = 1,
                  tube_pos_stained = 3,
                  filter_names = "cd3", align_scales = align_scales,
                  slot_in = "clean", verbose = verbose,
                  y_transform = y_transform,
                  x_transform = x_transform)
    dev.off()
  }


  if(QC_plots){
    # pdf(file.path(output_dir, "filt", "QC_plots", paste0(
    #   names(fcs[["clean"]])[[3]],
    #   "_", "CD19", "_", "CD3", ".pdf")),
    #   onefile = TRUE, paper = "a4r", width = 11, height = 8)
    # create_QCplot(fcs = fcs, chan_x = "CD19", chan_y = "CD3",
    #               tube_pos_unstained = 1,
    #               tube_pos_stained = 3,
    #               filter_names = c("cd19", "cd3"), align_scales = align_scales,
    #               slot_in = "clean", verbose = verbose,
    #               y_transform = y_transform,
    #               x_transform = x_transform)
    # dev.off()
    if (verbose) message("Plotting CD19/CD3 biplots for tube 2")
    # Progress Bar
    pb <- utils::txtProgressBar(min = 0,
                                max = length(fcs$clean[[3]]),
                                style = 3)
    # Write to pdf
    pdf(file.path(output_dir, "filt", "QC_plots", "tube2_cd3cd19.pdf"),
        onefile = TRUE, paper = "a4r", width = 11, height = 8)
    # Loop over samples
    plotlist <- mapply(
      function(ff, ffname, filtobjcd19, filtobjcd3, filt,
               channelcd19, channelcd3){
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
        plot2 <- (ggplot(filt[clutterfilt,], aes_string(x = channelcd19,
                                                        y = channelcd3)) +
                    geom_hex(bins = 128) +
                    # scale_fill_gradientn(colours = gray.colors(9)) +
                    y_transform() +
                    x_transform() +
                    geom_vline(xintercept = filtobjcd19@min) +
                    geom_hline(yintercept = filtobjcd3@min) +
                    theme_minimal() +
                    xlab(paste("CD19", channelcd19)) +
                    ylab(paste("CD3", channelcd3)) +
                    theme(legend.position = "bottom") +
                    ggtitle(paste(
                      ffname, "Stained"
                    ))) %>%
          suppressMessages()
        plot1 <- (ggplot(ff[clutterfilt,], aes_string(x = channelcd19,
                                                      y = channelcd3)) +
                    geom_hex(bins = 128) +
                    # scale_fill_gradientn(colours = gray.colors(9)) +
                    y_transform() +
                    x_transform() +
                    geom_vline(xintercept = filtobjcd19@min) +
                    geom_hline(yintercept = filtobjcd3@min) +
                    theme_minimal() +
                    xlab(paste("CD19", channelcd19)) +
                    ylab(paste("CD3", channelcd3)) +
                    theme(legend.position = "bottom") +
                    ggtitle(paste(
                      ffname, "Unstained"
                    ))) %>%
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
          suppressWarnings() %>%
          suppressMessages()
      },
      as(fcs$clean[[1]], "list"),
      sampleNames(fcs$clean[[3]]),
      fcs$filt$obj$cd19,
      fcs$filt$obj$cd3,
      as(fcs$clean[[3]], "list"),
      lookup_chan("CD19", 2),
      lookup_chan("CD3", 2),
      SIMPLIFY = FALSE) %>% purrr::flatten()
    dev.off()
    # Close Progress Bar
    close(pb)
  }


  #### fcs$filter CD4-positive

  ## ----loop-build-threshold-CD4----------------------------------------------------------------------------
  if (verbose) message("Gating for CD4/CD8")
  fcs$filt$obj$cd4 <- withCallingHandlers({
    mapply(function(sample_names, rawdata, data) {
      thresh(
        marker = "CD4",
        tube = 2,
        quantiles = quantiles,
        gaterange = gaterange,
        gating_method = gating_method,
        rawdata = rawdata,
        data = data
      )
    },
    flowCore::sampleNames(fcs$filt$tubes[[2]]),
    rawdata = fcs$clean[[1]],
    data = fcs$filt$tubes[[3]], SIMPLIFY = FALSE)},
    warning = warn_handler)



  #### fcs$filter CD8-positive

  ## ----loop-build-threshold-CD8----------------------------------------------------------------------------
  fcs$filt$obj$cd8 <- withCallingHandlers({
    mapply(function(sample_names, rawdata, data) {
      thresh(
        marker = "CD8",
        tube = 2,
        quantiles = quantiles,
        gaterange = gaterange,
        gating_method = gating_method,
        rawdata = rawdata,
        data = data
      )
    },
    flowCore::sampleNames(fcs$filt$tubes[[2]]),
    rawdata = fcs$clean[[1]],
    data = fcs$filt$tubes[[3]], SIMPLIFY = FALSE)}, warning = warn_handler)



  #### fcs$filter CD3+/CD8-/CD4+

  ## ----loop-use-threshold-CD4------------------------------------------------------------------------------
  fcs$filt$amount$cd4 <- mapply(function(data, filt, filt2) {
    filter(data, filt & !filt2) %>%
      summary()
  }, fcs$filt$tubes[[3]], fcs$filt$obj$cd4, fcs$filt$obj$cd8)

  fcs$filt$pos$cd4 <- mapply(function(data, filt, filt2) {
    Subset(data, filt & !filt2)
  }, fcs$filt$tubes[[3]], fcs$filt$obj$cd4, fcs$filt$obj$cd8)


  #### fcs$filter CD19+/CD4-/CD8+

  ## ----loop-use-threshold-CD8------------------------------------------------------------------------------
  fcs$filt$amount$cd8 <- mapply(function(data, filt, filt2) {
    filter(data, !filt & filt2) %>%
      summary()
  }, fcs$filt$tubes[[3]], fcs$filt$obj$cd4, fcs$filt$obj$cd8)

  fcs$filt$pos$cd8 <- mapply(function(data, filt, filt2) {
    Subset(data, !filt & filt2)
  }, fcs$filt$tubes[[3]], fcs$filt$obj$cd4, fcs$filt$obj$cd8)



  if(QC_plots){
    if (verbose) message("Plotting CD19/CD8 biplots for tube 2")
    # Progress Bar
    pb <- utils::txtProgressBar(min = 0,
                                max = length(fcs$clean[[3]]),
                                style = 3)
    # Write to pdf
    pdf(file.path(output_dir, "filt", "QC_plots", "tube2_cd8cd19.pdf"),
        onefile = TRUE, paper = "a4r", width = 11, height = 8)
    # Loop over samples
    plotlist <- mapply(
      function(ff, ffname, filtobjcd19, filtobjcd8, filt,
               channelcd19, channelcd8){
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
        plot2 <- (ggplot(filt[clutterfilt,], aes_string(x = channelcd19,
                                                        y = channelcd8)) +
                    geom_hex(bins = 128) +
                    # scale_fill_gradientn(colours = gray.colors(9)) +
                    y_transform() +
                    x_transform() +
                    geom_vline(xintercept = filtobjcd19@min) +
                    geom_hline(yintercept = filtobjcd8@min) +
                    theme_minimal() +
                    xlab(paste("CD19", channelcd19)) +
                    ylab(paste("CD8", channelcd8)) +
                    theme(legend.position = "bottom") +
                    ggtitle(paste(
                      ffname, "Stained"
                    ))) %>%
          suppressMessages()
        plot1 <- (ggplot(ff[clutterfilt,], aes_string(x = channelcd19,
                                                      y = channelcd8)) +
                    geom_hex(bins = 128) +
                    # scale_fill_gradientn(colours = gray.colors(9)) +
                    y_transform() +
                    x_transform() +
                    geom_vline(xintercept = filtobjcd19@min) +
                    geom_hline(yintercept = filtobjcd8@min) +
                    theme_minimal() +
                    xlab(paste("CD19", channelcd19)) +
                    ylab(paste("CD8", channelcd8)) +
                    theme(legend.position = "bottom") +
                    ggtitle(paste(
                      ffname, "Unstained"
                    ))) %>%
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
          suppressWarnings() %>%
          suppressMessages()
      },
      as(fcs$clean[[1]], "list"),
      sampleNames(fcs$clean[[3]]),
      fcs$filt$obj$cd19,
      fcs$filt$obj$cd8,
      as(fcs$clean[[3]], "list"),
      lookup_chan("CD19", 2),
      lookup_chan("CD8", 2),
      SIMPLIFY = FALSE) %>% purrr::flatten()
    dev.off()
    # Close Progress Bar
    close(pb)
  }


  if(length(fcs$clean) == 8){
    ## Threshold CD19-positive cells in tube 3-6
    if (verbose) message("Gating for CD19 in tube 3-6")



    ### ----loop-use-threshold-CD19----------------------------------------------
    # fcs$filt$amount$cd19_2 <- future_lapply(1:length(fcs$filt$obj$cd19), function(i) {
    #   filter(fcs$clean[[2]][[i]], fcs$filt$obj$cd19_2[[i]]) %>%
    #     summary()
    # })

    fcs$filt$tubes[[4]] <- fcs$clean[[4]]

    for(j in (3:6 + 2)){
      ### ----loop-threshold-CD19--------------------------------------------------
      fcs$filt$obj$cd19_2 <- withCallingHandlers({
        mapply(function(sample_names, rawdata, data) {
          thresh(
            marker = "CD19",
            tube = j - 2,
            quantiles = quantiles,
            gaterange = gaterange,
            gating_method = gating_method,
            rawdata = rawdata,
            data = data
          )
        },
        flowCore::sampleNames(fcs$filt$tubes[[2]]),
        rawdata = fcs$clean[[4]],
        data = fcs$clean[[j]], SIMPLIFY = FALSE)}, warning = warn_handler)

      fcs$filt$tubes[[j]] <- mapply(function(data, filt) {
        Subset(data, filt)
      }, fcs$clean[[j]], fcs$filt$obj$cd19_2) %>%
        as("flowSet")

      if(QC_plots){
        if (verbose) message("Plotting QC plots for CD19 in tube ", j - 2)
        # Progress Bar
        pb <- utils::txtProgressBar(min = 0,
                                    max = length(fcs$clean[[2]]),
                                    style = 3)
        # Write to pdf
        pdf(file.path(output_dir, "filt", "QC_plots",
                      paste0("tube", j - 2, ".pdf")),
            onefile = TRUE, paper = "a4r", width = 11, height = 8)
        # Loop over samples
        plotlist <- mapply(
          function(ff, ffname, filtobj, filt, channel){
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
            plot2 <- (ggplot(filt[clutterfilt,], aes_string(x = "FSC.A", y = channel)) +
                        geom_hex(bins = 128) +
                        # scale_fill_gradientn(colours = gray.colors(9)) +
                        y_transform() +
                        geom_hline(yintercept = filtobj@min) +
                        theme_minimal() +
                        theme(legend.position = "bottom") +
                        ggtitle(paste(
                          ffname, "CD19", "Filtered"
                        ))) %>%
              suppressMessages()
            plot1 <- (ggplot(ff[clutterfilt,], aes_string(x = "FSC.A", y = channel)) +
                        geom_hex(bins = 128) +
                        # scale_fill_gradientn(colours = gray.colors(9)) +
                        y_transform() +
                        geom_hline(yintercept = filtobj@min) +
                        theme_minimal() +
                        theme(legend.position = "bottom") +
                        ggtitle(paste(
                          ffname, "CD19"
                        ))) %>%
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
              suppressWarnings() %>%
              suppressMessages()
          },
          as(fcs$clean[[4]], "list"),
          sampleNames(fcs$clean[[4]]),
          fcs$filt$obj$cd19_2,
          as(fcs$clean[[j]], "list"),
          lookup_chan("CD19", j - 2),
          SIMPLIFY = FALSE) %>% purrr::flatten()
        dev.off()
        # Close Progress Bar
        close(pb)
      }
    }
  }

  # Naming
  names(fcs$filt$tubes) <- colnames(lookup_matrix)[1:length(fcs$filt$tubes)]

  for(i in 1:length(fcs$filt$tubes)){
    sampleNames(fcs$filt$tubes[[i]]) <-  sampleNames(fcs$clean[[i]])
  }

  # Summarise warnings
  if(!is.null(thresh_warnings)) {
    thesh_warning_messages <-
      sapply(thresh_warnings, function(wn) wn$message) %>%
      vctrs::vec_count()
    message("! ", length(thresh_warnings),
            " calls to diagnFlow::thresh() produced warnings !\n",
            apply(
              thesh_warning_messages, 1,
              function(ro){
                paste0(ro[["count"]], " with message: ", "\"", ro[["key"]], "\"")
              }), "\n",
            "Please refer to fcs$warnings$thresh for all original messages.")
    fcs$warnings$thresh <- c(fcs$warnings$thresh, thresh_warnings)
  }

  # QC
  ## Check that there are no NULL tubes
  nulltubes_no <- sapply(fcs$filt$tubes, function(tube) {
    fsApply(tube, nrow) %>% is.null() %>% sum()
  }) %>% sum()
  if(nulltubes_no != 0){
    warning(ifelse(nulltubes_no == 1, "One tube is NULL",
                   paste(nulltubes_no, "tubes are NULL")))
  }

  ## Check that there are no empty tubes
  emptytubes_no <- sapply(fcs$filt$tubes, function(tube) {
    (fsApply(tube, nrow) == 0) %>% sum()}) %>% sum()
  if(emptytubes_no != 0){
    warning(ifelse(emptytubes_no == 1, "One flowFrame has no cells left.",
                   paste(emptytubes_no, "flowFrames have no cells left.")))
  }

  return(fcs)
}
