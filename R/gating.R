#' Wrapper for various flow cytometry gating functions
#'
#' @param fcs diagnFCS object with non-empty slot "clean"
#' @param directory character(1), path to save output to, checked for existence
#' @param id Folder name of output folder, folder generated if not existent
#' @param verbose Print error messages?
#' @param gating_method Gating Function
#' @param alpha Gating parameters as a named list, e.g. gate = 0.95
#' @param ... Parameters for used gating function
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
#'
gate <- function(fcs, directory, id, verbose = TRUE,
                 gating_method = NULL, alpha = NULL,
                 ...) {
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
  fcs$filt <- list()
  fcs$filt$obj$cd45 <- fsApply(
    fcs$clean[[1]][[1]],
    function(rawd) {
      thresh(
        marker = "CD45",
        tube = 1, alpha_thresh = fcs$opt$alpha,
        rawdata = rawd
      )
    }
  )


  #### fcs$filter Cells

  ## ----loop-use-threshold-CD45-----------------------------------------------------------------------------
  fcs$filt$amount$cd45 <- lapply(1:length(fcs$filt$obj$cd45), function(i) {
    fcs$filter(fcs$clean[[1]][[2]][[i]], fcs$filt$obj$cd45[[i]]) %>%
      summary()
  })

  fcs$filt$pos$cd45 <- lapply(1:length(fcs$filt$obj$cd45), function(i) {
    Subset(fcs$clean[[1]][[2]][[i]], fcs$filt$obj$cd45[[i]])
  })



  ### CD19
  #### Threshold CD19-positive cells

  ## ----loop-threshold-CD19---------------------------------------------------------------------------------
  if (verbose) message("Gating for CD19")
  fcs$filt$obj$cd19 <- fsApply(fcs$clean[[1]][[1]], function(rawd) {
    thresh(
      marker = "CD19",
      tube = 1,
      alpha_thresh = fcs$opt$alpha,
      rawdata = rawd
    )
  })


  #### fcs$filter Cells

  ## ----loop-use-threshold-CD19-----------------------------------------------------------------------------
  fcs$filt$amount$cd19 <- lapply(1:length(fcs$filt$obj$cd19), function(i) {
    fcs$filter(fcs$clean[[1]][[2]][[i]], fcs$filt$obj$cd19[[i]]) %>%
      summary()
  })

  fcs$filt$tubes$all <- lapply(rep("list", 2), new)
  fcs$filt$tubes$all[[1]] <- lapply(1:length(fcs$filt$obj$cd19), function(i) {
    Subset(fcs$clean[[1]][[2]][[i]], fcs$filt$obj$cd19[[i]])
  })


  ## ----loop-use-threshold-CD45posCD19----------------------------------------------------------------------
  fcs$filt$amount$cd45_cd19 <- lapply(1:length(fcs$filt$obj$cd19), function(i) {
    fcs$filter(fcs$filt$pos$cd45[[i]], fcs$filt$obj$cd19[[i]]) %>%
      summary()
  })

  fcs$filt$tubes$cd45pos <- lapply(rep("list", 2), new)
  fcs$filt$tubes$cd45pos[[1]] <- lapply(1:length(fcs$filt$obj$cd19), function(i) {
    Subset(fcs$filt$pos$cd45[[i]], fcs$filt$obj$cd19[[i]])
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



  #### fcs$filter CD19-positive Lambda-negative

  ## ----loop-build-threshold-lambda-------------------------------------------------------------------------
  if (verbose) message("Gating for LC")
  fcs$filt$obj$lambda <- fsApply(fcs$clean[[1]][[1]], function(rawd) {
    thresh(
      marker = "Lambda",
      tube = 1,
      alpha_thresh = fcs$opt$alpha2,
      rawdata = rawd
    )
  })



  #### fcs$filter CD19-positive Kappa-negative

  ## ----loop-build-threshold-kappa--------------------------------------------------------------------------
  fcs$filt$obj$kappa <- fsApply(fcs$clean[[1]][[1]], function(rawd) {
    thresh(
      marker = "Kappa",
      tube = 1,
      alpha_thresh = fcs$opt$alpha2,
      rawdata = rawd
    )
  })



  #### fcs$filter CD19+/Kappa-/Lambda+

  ## ----loop-use-threshold-Lambda---------------------------------------------------------------------------
  fcs$filt$amount$lambda <- lapply(1:length(fcs$filt$tubes$all[[1]]), function(i) {
    fcs$filter(
      fcs$filt$tubes$all[[1]][[i]],
      fcs$filt$obj$lambda[[i]] & !fcs$filt$obj$kappa[[i]]
    ) %>%
      summary()
  })

  fcs$filt$pos$lambda <- lapply(1:length(fcs$filt$tubes$all[[1]]), function(i) {
    Subset(
      fcs$filt$tubes$all[[1]][[i]],
      fcs$filt$obj$lambda[[i]] & !fcs$filt$obj$kappa[[i]]
    )
  })


  ## ----loop-use-threshold-CD45pos-Lambda-------------------------------------------------------------------
  fcs$filt$amount$cd45_lambda <- lapply(1:length(fcs$filt$tubes$all[[1]]), function(i) {
    fcs$filter(
      fcs$filt$tubes$cd45pos[[1]][[i]],
      fcs$filt$obj$lambda[[i]] & !fcs$filt$obj$kappa[[i]]
    ) %>%
      summary()
  })

  fcs$filt$pos$cd45_lambda <- lapply(1:length(fcs$filt$tubes$all[[1]]), function(i) {
    Subset(
      fcs$filt$tubes$cd45pos[[1]][[i]],
      fcs$filt$obj$lambda[[i]] & !fcs$filt$obj$kappa[[i]]
    )
  })


  #### fcs$filter CD19+/Lambda-/Kappa+

  ## ----loop-use-threshold-Kappa----------------------------------------------------------------------------
  fcs$filt$amount$kappa <- lapply(1:length(fcs$filt$tubes$all[[1]]), function(i) {
    fcs$filter(
      fcs$filt$tubes$all[[1]][[i]],
      fcs$filt$obj$kappa[[i]] & !fcs$filt$obj$lambda[[i]]
    ) %>%
      summary()
  })

  fcs$filt$pos$kappa <- lapply(1:length(fcs$filt$tubes$all[[1]]), function(i) {
    Subset(
      fcs$filt$tubes$all[[1]][[i]],
      fcs$filt$obj$kappa[[i]] & !fcs$filt$obj$lambda[[i]]
    )
  })


  ## ----loop-use-threshold-CD45pos-Kappa--------------------------------------------------------------------
  fcs$filt$amount$cd45_kappa <- lapply(1:length(fcs$filt$tubes$all[[1]]), function(i) {
    fcs$filter(
      fcs$filt$tubes$cd45pos[[1]][[i]],
      fcs$filt$obj$kappa[[i]] & !fcs$filt$obj$lambda[[i]]
    ) %>%
      summary()
  })

  fcs$filt$pos$cd45_kappa <- lapply(1:length(fcs$filt$tubes$all[[1]]), function(i) {
    Subset(
      fcs$filt$tubes$cd45pos[[1]][[i]],
      fcs$filt$obj$kappa[[i]] & !fcs$filt$obj$lambda[[i]]
    )
  })


  ### CD3
  #### Build Thresholds

  ## ----loop-build-threshold-CD3----------------------------------------------------------------------------
  if (verbose) message("Gating for CD3")
  fcs$filt$obj$cd3 <- fsApply(fcs$clean[[1]][[1]], function(rawd) {
    thresh(
      marker = "CD3",
      tube = 2,
      alpha_thresh = fcs$opt$alpha,
      rawdata = rawd
    )
  })


  #### fcs$filter Cells

  ## ----loop-use-threshold-CD3------------------------------------------------------------------------------
  fcs$filt$amount$cd3 <- lapply(1:length(fcs$filt$obj$cd3), function(i) {
    fcs$filter(fcs$clean[[1]][[3]][[i]], fcs$filt$obj$cd3[[i]]) %>%
      summary()
  })

  fcs$filt$tubes$all[[2]] <- lapply(1:length(fcs$filt$obj$cd3), function(i) {
    Subset(fcs$clean[[1]][[3]][[i]], fcs$filt$obj$cd3[[i]])
  })


  #### fcs$filter CD4-positive

  ## ----loop-build-threshold-CD4----------------------------------------------------------------------------
  if (verbose) message("Gating for CD4/CD8")
  fcs$filt$obj$cd4 <- fsApply(fcs$clean[[1]][[1]], function(rawd) {
    thresh(
      marker = "CD4",
      tube = 2,
      alpha_thresh = fcs$opt$alpha,
      rawdata = rawd
    )
  })



  #### fcs$filter CD8-positive

  ## ----loop-build-threshold-CD8----------------------------------------------------------------------------
  fcs$filt$obj$cd8 <- fsApply(fcs$clean[[1]][[1]], function(rawd) {
    thresh(
      marker = "CD8",
      tube = 2,
      alpha_thresh = fcs$opt$alpha,
      rawdata = rawd
    )
  })



  #### fcs$filter CD3+/CD8-/CD4+

  ## ----loop-use-threshold-CD4------------------------------------------------------------------------------
  fcs$filt$amount$cd4 <- lapply(1:length(fcs$filt$tubes$all[[2]]), function(i) {
    fcs$filter(fcs$filt$tubes$all[[2]][[i]], fcs$filt$obj$cd4[[i]] & !fcs$filt$obj$cd8[[i]]) %>%
      summary()
  })

  fcs$filt$pos$cd4 <- lapply(1:length(fcs$filt$tubes$all[[2]]), function(i) {
    Subset(fcs$filt$tubes$all[[2]][[i]], fcs$filt$obj$cd4[[i]] & !fcs$filt$obj$cd8[[i]])
  })


  #### fcs$filter CD19+/CD4-/CD8+

  ## ----loop-use-threshold-CD8------------------------------------------------------------------------------
  fcs$filt$amount$cd8 <- lapply(1:length(fcs$filt$tubes$all[[2]]), function(i) {
    fcs$filter(fcs$filt$tubes$all[[2]][[i]], fcs$filt$obj$cd8[[i]] & !fcs$filt$obj$cd4[[i]]) %>%
      summary()
  })

  fcs$filt$pos$cd8 <- lapply(1:length(fcs$filt$tubes$all[[2]]), function(i) {
    Subset(fcs$filt$tubes$all[[2]][[i]], fcs$filt$obj$cd8[[i]] & !fcs$filt$obj$cd4[[i]])
  })


  ## QC
  ### How many cells are CD19- and CD3-positive?

  ## ----loop-CD19-pos/CD3-pos-------------------------------------------------------------------------------
  sapply(1:length(fcs$clean[[1]][[3]]), function(i) {
    (fcs$filter(fcs$clean[[1]][[3]][[i]], fcs$filt$obj$cd3[[i]] * fcs$filt$obj$cd19[[i]]) %>%
       summary())$p
  }) %>% summary()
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
#' @param antibody Character Vector of length one
#' @param tube Tube Number
#' @param lookup_matrix Character Matrix as created by create_lookup_matrix
#'
#' @return Character Vector
#' @export
#'
lookup_chan <- function(antibody, tube, lookup_matrix) {
  stopifnot(is.character(antibody))
  lookup <- lookup_matrix[lookup_matrix$tube == "fluorophore", ][
    lookup_matrix[tube, ] == antibody
  ]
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
#' @param alpha_thresh Quantiles used
#' @param rawdata Unstained flowFrame
#'
#' @return rectangleGate
#' @export
#'
thresh <- function(marker, tube,
                   alpha_thresh = c(
                     1 - 10^(-3),
                     1 - 5 * 10^(-3),
                     1 - 10^(-2)
                   ),
                   rawdata) {
  # Look up fluorophore for antibody
  chan <- lookup_chan(marker, tube)

  # Calculate threshold from raw data
  filt_thresh <-
    flowCore::exprs(rawdata)[, chan] %>%
    stats::quantile(probs = alpha_thresh, type = 7) %>%
    mean()

  # Return FilterObject
  # Using rlang::exec to use quasi-quotation of channel name
  rlang::exec("rectangleGate",
    filterId = marker,
    !!chan := c(filt_thresh, Inf)
  ) %>%
    return()
}
