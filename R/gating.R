#' Create fluorophore lookup matrix
#'
#' @param data List of uniform flowSets as specified in the vignette
#'
#' @return Character Matrix
#' @export
#'
create_lookup_matrix <- function(data){
  matrix()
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
