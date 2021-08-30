#' Create lookup matrix for fluorophores measured in each tube
#' For convenience in the downstream workflow. Also serves as a quality control.
#' @param data List of uniform flowSets constituting different sample aliquots ("tubes")
#'
#' @return Character Matrix
#' @export
#'
create_fluorophore_matrix <- function(data){
  fluorophores <- lapply(data, function(data){
    tubeantib <- flowCore::fsApply(data, function(elem){
      elem@description[
        # ToDo: Use base R here
        stringr::str_detect(names(elem@description), "^\\$P\\dN$")
      ] %>%
        unlist()
    }) %>%
      unique() %>%
      unlist()
    # nrow(tubeantib) is NULL if all values are NA
    if(!is.null(nrow(tubeantib))){
      if(nrow(tubeantib) != 1){
        rlang::abort(paste("Heterogenous dataset:", nrow(tubeantib),
                           "different antibody combinations"))
      }else{
        tubeantib <- tibble::as_tibble(tubeantib)
      }
    }
    return(tubeantib)
  })
  maxantiblength <- max(sapply(fluorophores, length))
  lapply(fluorophores, function(ro){
    ro <- c(ro, rep(NA, maxantiblength - length(ro)))
  }) %>%
    dplyr::bind_rows() %>%
    return()
}

#' Create lookup matrix for antibodies used in each tube
#' For convenience in the downstream workflow. Also serves as a quality control.
#' @param data List of uniform flowSets constituting different sample aliquots ("tubes")
#'
#' @return Character Matrix
#' @export
#'
create_antibody_matrix <- function(data){
  antibodies <- lapply(data, function(data){
    # tubeantib is a named character or NULL
    # NULL if all values are NA
    tubeantib <- flowCore::fsApply(data, function(elem){
      newnames <- stringr::str_detect(names(elem@description), "^\\$P\\dS$")
      antib <- elem@description[newnames] %>%
        unlist()
      if(!is.null(antib)){
        # Removes the row names
        antib <- antib %>%
          tibble::as_tibble_row()
        names(antib) <- names(elem@description)[newnames]}
      return(antib)
    })
    nonull <- sum(sapply(tubeantib, is.null))
    if(nonull != length(tubeantib) & nonull != 0){
      rlang::warn(paste("Heterogenous dataset:",
                        "In one presumed control tube antibodies noted for",
                        length(tubeantib) - nonull, "of",
                        length(tubeantib), "samples.",
                        "All antibody names for this tube are set to NA."))
      tubeantib <- NULL
    }
    tubeantib <- tubeantib %>%
      unique() %>%
      unlist()
    if(!is.null(nrow(tubeantib))){
      if(nrow(tubeantib) != 1){
        rlang::abort(paste("Heterogenous dataset:", nrow(tubeantib),
                           "different antibody combinations"))
      }else{
        # tubeantib <- tibble::as_tibble_row(tubeantib)
      }
    }
    return(tubeantib)
  })
  maxantiblength <- max(sapply(antibodies, length))
  mapply(function(ro, roname){
    if(is.null(ro)){
      ro <- c("tube" = roname, rep(NA, maxantiblength))
    }else{
      ro <- c("tube" = roname, ro,
              rep(NA, maxantiblength - length(ro)))
    }
    message(roname, ": ", ro, ", ", names(ro))
  }, antibodies, names(antibodies)) %>%
    # dplyr::bind_rows() %>%
    return()
}


#' Look up fluorophore
#'
#' Quickly look up a fluorophore for a specified antibody
#' @param antibody Character Vector of length one
#' @param tube Tube Number
#' @param lookup_matrix Character Matrix as created by create_lookup_matrix
#'
#' @return Character
#' @export
#'
lookup_chan <- function(antibody, tube, lookup_matrix){
  #

  # if (!(chan %in% fcs$lookup_matrix[[dataset]]$tube1 |
  #       chan %in% fcs$lookup_matrix[[dataset]]$tube2)){
  #   stop(paste("Unknown Antibody", chan))
  # } else if (!(tube %in% c(1,2))){
  #   stop(paste("Parameter tube has to be 1 or 2, not", tube))
  # } else {
  #   return(
  #     fcs$lookup_matrix[[dataset]][
  #       which(fcs$lookup_matrix[[dataset]][, tube + 1] == chan), 1] %>%
  #       as.character()
  #   )
  # }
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
#' @importFrom rlang ":="
#' @export
#'
thresh <- function(marker, tube,
                   alpha_thresh = c(1-10^(-3),
                                    1-5*10^(-3),
                                    1-10^(-2)),
                   rawdata){
  # Look up fluorophore for antibody
  chan <- lookup_chan(marker, tube)

  # Calculate threshold from raw data
  filt_thresh <-
    flowCore::exprs(rawdata)[, chan] %>%
    stats::quantile(probs = alpha_thresh, type = 7) %>%
    mean()

  # Return FilterObject
  # Using rlang::exec to use quasi-quotation of channel name
  rlang::exec("rectangleGate", filterId = marker,
              !!chan := c(filt_thresh, Inf)) %>%
    return()
}
