#' Create lookup matrix for antibodies used in each tube
#' For convenience in the downstream workflow. Also serves as a quality control.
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
                                               quiet = TRUE)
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
