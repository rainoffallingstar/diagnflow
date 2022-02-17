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
  stopifnot(is.numeric(bins))
  dims <- as.integer(dims)
  dims <- as.integer(bins)
  stopifnot(dims > 0)
  stopifnot(bins > 1)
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
                                             labels = 1:bins)))

  # 1d: Tally columns, 2d: Tally all combinations of two columns
  if (dims == 1) {
    mapply(function(x, y){tapply(x,y,length) %>% list()},
           outp, outp_factors) %>% unlist() %>%
      tidyr::replace_na(0) %>%
      tibble::as_tibble_row(
        .name_repair = ~ vctrs::vec_as_names(
          ..., repair = "minimal", quiet = TRUE))
  } else {
    # scales heavily with dims
    # 2) 2s 3) 4.5s 4) 13.5s 5)
    multidim_bin(outp_factors, dims)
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
  # 1 < dims < 5 probably the sweet spot
  . <- "Oh well"
  do.call(expand.grid, rep(list(colnames(outp_factors)), dims)) %>%
    t() %>% tibble::as_tibble(
      .name_repair = ~ vctrs::vec_as_names(
        ..., repair = "unique", quiet = TRUE)) %>%
    dplyr::mutate(dplyr::across(.fns = sort)) %>%
    t() %>% tibble::as_tibble(
      .name_repair = ~ vctrs::vec_as_names(
        ..., repair = "unique", quiet = TRUE)) %>%
    dplyr::distinct() %>%
    dplyr::filter(., apply(., 1,
                           function(ro) length(unique(ro))) == ncol(.)) %>%
    # ------------------------------------------
  apply(1, function(coln){
    tmp <- outp_factors[,coln]
    fullbins <- tmp %>%
      # apply faster than rowwise mutate: 36.091s -> 0.094s
      # paste faster than toString: 0.089s -> 0.055s
      apply(1, paste, collapse = "_") %>%
      # vctrs::vec_count faster than group_by / tally: 0.014s -> 0.001s
      vctrs::vec_count() %>%
      tibble::as_tibble()
    emptybins <- tmp %>%
      lapply(levels) %>%
      rlang::exec(expand.grid, .) %>%
      apply(1, paste, collapse = "_") %>%
      tibble::as_tibble_col(column_name = "key") %>%
      dplyr::filter(!(.data$key %in% fullbins$key)) %>%
      dplyr::mutate(count = 0)
    bins <- dplyr::bind_rows(fullbins, emptybins)
    stopifnot(length(bins$key) == length(unique(bins$key)))
    output <- bins$count
    names(output) <- paste(coln, collapse = "_") %>%
      paste(bins$key, sep = "_")
    output %>%
      tibble::as_tibble_row(
        .name_repair = ~ vctrs::vec_as_names(
          ..., repair = "minimal", quiet = TRUE)) %>%
      return()
  }) %>%
    dplyr::bind_cols() %>%
    return()
}
