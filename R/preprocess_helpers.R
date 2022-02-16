#' Bin a flow frame
#'
#' @param ff Input [flowCore::flowFrame]
#' @param bins Number of bins
#' @param dims Do simple or n-dimenionsal binning
#' @param cut_edges Discard part of the lowest and highest values to handle
#'   outliers using [stats::quantile()]
#' @param quantile Passed to [stats::quantile()] if cut_edges = TRUE
#'
#' @return A numeric tibble row
#' @export
use_binning <- function(ff,
                        dims = 1,
                        bins = 10,
                        cut_edges = FALSE,
                        quantile = c(0.05, 0.95)) {
  # Value Handling
  stopifnot(class(ff) == "flowFrame")
  stopifnot(is.numeric(dims))
  dims <- as.integer(dims)
  stopifnot(dims > 0)
  stopifnot(is.numeric(bins))
  stopifnot(is.logical(cut_edges))
  stopifnot(is.numeric(quantile))
  stopifnot(length(quantile) == 2)
  stopifnot(quantile[[1]] < quantile[[2]])

  # Expression Values
  outp <- exprs(ff) %>%
    tibble::as_tibble(.name_repair = "minimal")

  # Discard outliers
  if (cut_edges == TRUE) {
    rlang::abort("cut_edges = TRUE not implemented as of yet")
  }

  # Binning
  outp_factors <- outp %>%
    dplyr::mutate(dplyr::across(.fns = ~ cut(.x, bins,
                                             ordered_result = TRUE,
                                             labels = 1:10)))

  # 1d: Tally columns, 2d: Tally all combinations of two columns
  if (dims == 1) {
    mapply(function(x, y){tapply(x,y,length) %>% list()},
           outp, outp_factors) %>% unlist() %>%
      tibble::as_tibble_row(.name_repair = "minimal")
  } else {
    multidim_bin(outp_factors, dims) %>%
      tibble::as_tibble_row(.name_repair = "minimal")
  }
}

#' Tally all combinations of two columns
#'
#' @param outp_factors Bins as a tibble with factor columns
#' @param dims Numeric > 1, number of columns to combine at once
#' @details
#' Run time
#' @return A character vector
multidim_bin <- function(outp_factors, dims = 2) {
  # -------------------------------------------
  # Runtime of this piece scales heavily with higher dims
  # 1) 0.056s, 2) 0.069s, 3) 0.14s, 4) 1.1s, 5) 29.22s 6) >>120s
  # Important as we'll loop this quite heavily,
  # dims = 4 probably the sweet spot
  do.call(expand.grid, rep(list(colnames(outp_factors)), dims)) %>%
    t() %>% tibble::as_tibble(.name_repair = "unique") %>%
    dplyr::mutate(dplyr::across(.fns = sort)) %>%
    t() %>% tibble::as_tibble(.name_repair = "unique") %>%
    dplyr::distinct() %>%
    dplyr::filter(.,
                  apply(., 1, function(ro) length(unique(ro))) == ncol(.)) %>%
    # ------------------------------------------
  apply(1, function(coln){
    tmp <- outp_factors[,coln]
    fullbins <- tmp %>%
      # apply faster than rowwise mutate: 36.091s -> 0.094s
      apply(1, toString) %>%
      tibble::as_tibble_col(column_name = "bin") %>%
      dplyr::group_by(bin) %>%
      dplyr::tally()
    emptybins <- tmp %>%
      lapply(levels) %>%
      rlang::exec(expand.grid, .) %>%
      apply(1, toString) %>%
      tibble::as_tibble_col(column_name = "bin") %>%
      dplyr::filter(!bin %in% fullbins$bin) %>%
      dplyr::mutate(n = 0)
    bins <- dplyr::bind_rows(fullbins, emptybins)
    stopifnot(length(bins$bin) == length(unique(bins$bin)))
    output <- bins$n
    names(output) <- toString(coln) %>%
      paste(bins$bin, sep = ".")
    return(output)
  }) %>%
    c()
}

#' Title
#'
#' @param ff A flowframe
#'
#' @return A matrix
#' @export
use_flowBin <- function(ff) {}
