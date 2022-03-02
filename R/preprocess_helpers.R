#' Functional to directly apply functions
#'
#' Directly apply a function to each flowframe of a diagnFCS object. In contrast
#' to [apply_QC2ff()] [apply2ff()] returns a matrix.
#'
#' @returns a numeric matrix
#'
#' @param fcs diagnFCS object
#' @param fu Function that receives a flowFrame and creates a numeric matrix
#' @param ... Parameters to function 'fu'
#' @param slot_in slot of fcs to use for
#' @param verbose logical(1), Should the function print progress messages
#'
apply2ff <- function(fcs, fu, ..., slot_in = "clean",
                     verbose = FALSE){
  # funname <- as.character(substitute(fu))
  # # # Use that bit of purrr magic (esp. anonymous functions)
  # # fu <- purrr::as_mapper(fu)
  # if(verbose) message("Applying ", funname)

  args <- rlang::list2(...)
  if(verbose) {
    message("Passing parameters ")
    utils::capture.output(utils::str(args))}

  # Choose channels of interest and identify control tubes redundant with
  # create_antibody_matrix() in gating.R
  # TODO Refactor gate() / create_antibody_matrix() to allow central implemt.
  descs <- sapply(fcs[[slot_in]], function(tube) {

    # Get descriptions and count unique combinations
    desc <- fsApply(tube, function(elem){
      pData(elem@parameters)$desc}) %>%
      vctrs::vec_count()

    # Handle heterogeneous channel descriptions
    if(nrow(desc) > 1) {
      if(verbose) message("Channel descriptions not homogeneous, ",
                          "the descriptions of ",
                          length(tube) - desc[[2]][[1]],
                          " sample(s) will be adjusted")
    }
    desc[1,1] %>%
      as.character() %>%
      return()}) %>%
    as.data.frame()


  # Make sure the channel names align over all tubes and samples
  # TODO Too rough a prerequisite?
  stopifnot(all(1 ==
                  sapply(fcs[[slot_in]], function(tube) {
                    nrow(
                      fsApply(tube, function(elem){
                        pData(elem@parameters)$name
                      }) %>%
                        vctrs::vec_count()
                    )
                  })))
  rownames(descs) <- pData(fcs[[slot_in]][[1]][[1]]@parameters)$name

  unstained_stained <- apply(descs, 2,
                             function(co) sum(is.na(co)) == nrow(descs)) %>%
    tibble::as_tibble_col(column_name = "unstained") %>%
    dplyr::mutate(tubename = names(descs), .before = "unstained",
                  control = ifelse(.data$unstained, .data$tubename, NA)) %>%
    tidyr::fill(.data$control)

  # use_ function is not found when using future_lapply
  # May be related to https://github.com/HenrikBengtsson/future/issues/139
  mat <- mapply(
    function(tube, contr, desc, namdescs) {
      tibs <- mapply(function(elem, elem2) {
        # Choose channels of interest: FSC.A, SSC.A and
        # channels with a non-NA description
        # TODO replace hard-coded choice of FSC.A, SSC.A by parameter in
        # apply2ff
        elem <- elem[,namdescs %in% c("FSC.A", "SSC.A") |
                       !is.na(desc)]
        elem2 <- elem2[,namdescs %in% c("FSC.A", "SSC.A") |
                         !is.na(desc)]

        # Rename channels with non-NA description
        for(i in seq_along(colnames(elem))){
          if(!colnames(elem)[[i]] %in% c("FSC.A", "SSC.A")){
            colnames(elem)[[i]] <-
              desc[namdescs == colnames(elem)[[i]]]
          }
        }

        # Run function fu
        outp <- rlang::exec(.fn = fu, elem, elem2,
                            !!!args, verbose = verbose)
      },
      flowSet_to_list(tube),
      flowSet_to_list(contr),
      # list output
      SIMPLIFY = FALSE) %>%
        dplyr::bind_rows()

      return(tibs)
    },
    # stained tubes
    fcs[[slot_in]][!unstained_stained$unstained],
    # respective control tubes
    fcs[[slot_in]][unstained_stained[!unstained_stained$unstained,]$control],
    # Channel descriptions
    as.list(descs)[!unstained_stained$unstained],
    # Constants
    MoreArgs = list(
      namdescs = rownames(descs)
    ),
    # list output
    SIMPLIFY = FALSE
  )

  # Average redundant columns
  outp <- sapply(mat, colnames) %>%
    unlist() %>%
    as.character() %>%
    unique() %>%
    lapply(function(colnam){
      lapply(mat, function(ma) ma[, colnames(ma) == colnam]) %>%
        dplyr::bind_cols(
          .name_repair = ~ vctrs::vec_as_names(
            ..., repair = "minimal", quiet = TRUE)) %>%
        rowMeans() %>%
        tibble::as_tibble() %>%
        dplyr::rename(!!colnam := .data$value)
    }) %>%
    dplyr::bind_cols()

  return(outp)
}

#' Bin a flow frame
#'
#' It may be worthwhile to change the input from a flowFrame to a matrix and use
#' it in conjunction with `fsApply(use.exprs = TRUE)`
#'
#' @param ff Stained [flowCore::flowFrame]
#' @param ff2 Unstained [flowCore::flowFrame]
#' @param bins Number of bins
#' @param dims Dimensions of binning, results concatenated if `length(dims) > 1`
#' @param cut_edges Discard part of the lowest and highest values to handle
#'   outliers using [stats::quantile()]
#' @param quantile Passed to [stats::quantile()] if cut_edges = TRUE
#' @param verbose logical(1), Should the function print progress messages
#'
#' @return A numeric tibble row
#' @export
use_binning <- function(ff, ff2,
                        dims = 1,
                        bins = 10,
                        cut_edges = FALSE,
                        quantile = c(0.05, 0.95),
                        verbose = FALSE) {
  # Value Handling
  stopifnot(class(ff) == "flowFrame")
  stopifnot(is.numeric(dims))
  stopifnot(is.numeric(bins))
  dims <- as.integer(dims)
  bins <- as.integer(bins)
  stopifnot(all(dims > 0))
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
  lapply(dims, function(dims){
    if (dims == 1L) {
      mapply(function(x, y){tapply(x,y,length) %>% list()},
             outp, outp_factors) %>% unlist() %>%
        tidyr::replace_na(0) %>%
        tibble::as_tibble_row(
          .name_repair = ~ vctrs::vec_as_names(
            ..., repair = "minimal", quiet = TRUE))
    } else {
      # scales heavily with dims
      # 2) 2s 3) 4.5s 4) 13.5s 5)
      if(verbose) {message("Calling multidim_bin with: ")
        message("outp_factors: ",
                utils::capture.output(utils::str(outp_factors)))
        message("Columns of outp_factors: ",
                (colnames(outp_factors)))
        message("dims: ",
                utils::capture.output(utils::str(dims)))
        message("verbose: ",
                utils::capture.output(utils::str(verbose)))}
      if(ncol(outp_factors) < dims) return(NULL)
      multidim_bin(outp_factors, dims, verbose = verbose)
    }
  }) %>%
    dplyr::bind_cols()
}

#' Tally all combinations of two columns
#'
#' @param outp_factors Bins as a tibble with factor columns
#' @param dims Numeric > 1, number of columns to combine at once
#' @param verbose logical(1), Should the function print progress messages
#'
#' @details
#' Run time
#' @return A character vector
#' @export
multidim_bin <- function(outp_factors, dims = 2, verbose = FALSE) {
  # -------------------------------------------
  # Runtime of this piece scales heavily with higher dims
  # 1) 0.056s, 2) 0.069s, 3) 0.14s, 4) 1.1s, 5) 29.22s 6) >>120s
  # Important as we'll loop this quite heavily,
  # 1 < dims < 5 probably the sweet spot
  . <- "To prevent R CMD CHECK note"
  combos <- do.call(expand.grid, rep(list(colnames(outp_factors)), dims)) %>%
    t() %>% tibble::as_tibble(
      .name_repair = ~ vctrs::vec_as_names(
        ..., repair = "unique", quiet = TRUE)) %>%
    dplyr::mutate(dplyr::across(.fns = sort)) %>%
    t() %>% tibble::as_tibble(
      .name_repair = ~ vctrs::vec_as_names(
        ..., repair = "unique", quiet = TRUE)) %>%
    dplyr::distinct() %>%
    dplyr::filter(., apply(., 1,
                           function(ro) length(unique(ro))) == ncol(.))
  if(verbose) message("combos: ",
                      utils::capture.output(utils::str(combos)))
  # ------------------------------------------
  apply(combos, 1, function(coln){
    if(verbose) message("coln: ", utils::capture.output(utils::str(coln)))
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


#' Generate Test Statistics for a flowFrame
#'
#' The function calls upon ecdf_test
#'
#' @param fcs [diagnFCS] object
#' @param methods Choice of kolmsmir, wasserstein, cramervmises
#' @param verbose Defaults to true
#'
#' @return A character vector
#' @export
use_metrics <- function(fcs, methods = c("kolmsmir", "wasserstein",
                                           "cramervmises"),
                          verbose = FALSE){
  # TODO Change input from diagnFCS object to flowframe and
  # output from matrix to vector and call through apply2ff


  ## Create test statistics
  ### Test over all Cells

  ## ----test-bnhl-bin---------------------------------------------------------------------------------------
  if (verbose) message("Generating Test Statistics for all cells")

  methods <- match.arg(methods, several.ok = TRUE)
  fcs$test$all <-
    matrix(
      nrow = length(fcs$data[[1]]),
      ncol = (ncol(
        fcs$data[[1]][[1]]
      ) * (length(fcs$data) -
             sum(stringr::str_detect(
               names(fcs$data), "contr"
             ))) *
        length(methods))
    )

  newcolnames <- list()
  tubenames <- stringr::str_subset(names(fcs$data), "contr",
                                   negate = TRUE
  )

  for (method in seq_along(methods)) {
    for (tube in seq_along(tubenames)) {
      for (sample in seq_along(fcs$data[[1]])) {
        channelnames <- fcs$data[names(fcs$data) %in%
                                   tubenames[[tube]]][[1]][[sample]] %>%
          parameters() %>%
          dplyr::pull("desc") %>%
          purrr::discard(is.na)
        for (channel in seq_along(channelnames)) {
          fcs$test$all[
            sample,
            channel + ((tube - 2) *
                         length(fcs$bin[[1]][[sample]])) +
              (method - 1) *
              (length(fcs$bin[[1]][[sample]]) +
                 (length(fcs$bin) - 2) *
                 (length(fcs$bin[[1]][[sample]])))
          ] <-
            ifelse(!is.na(fcs$lookup_matrix[channel, tube]),
                   ecdf_test(fcs$bin[[1]][[sample]][[channel]],
                             fcs$bin[[tube]][[sample]][[channel]],
                             method = methods[[method]]
                   ),
                   NA
            )
        }
      }
    }

    # Discard NA
    fcs$test$all[[dataset]] <-
      fcs$test$all[[dataset]][, !is.na(fcs$test$all[[dataset]][1, ])]

    # Generate new colnames
    newcolnames[[dataset]] <- fcs$lookup_matrix[[dataset]] %>%
      dplyr::select(-dplyr::one_of("channel")) %>%
      purrr::flatten() %>%
      stringr::str_replace("$", ".ks") # %>%
    # c(fcs$lookup_matrix[[dataset]] %>%
    # dplyr::select(-dplyr::one_of("channel"))%>%
    # purrr::flatten() %>%
    #   stringr::str_replace("$", ".ws"))

    colnames(fcs$test$all[[dataset]]) <- newcolnames[[dataset]][
      !is.na(newcolnames[[dataset]])
    ] %>%
      make.names() %>%
      stringr::str_replace("$", ".all") %>%
      stringr::str_replace("CD45.APC.H7", "CD45")

    fcs$test$all[[dataset]] <- fcs$test$all[[dataset]][, colnames(
      fcs$test$all[[dataset]]
    ) %>% unique()]
  }

  rm(methods, newcolnames, dataset, tube, sample, channel, tubenames)

  fcs$test$all[[1]] <- cbind(
    fcs$test$all[[1]],
    abs(fcs$test$all[[1]][, "Lambda.ks.all"] -
          fcs$test$all[[1]][, "Kappa.ks.all"])
  )
  colnames(fcs$test$all[[1]])[dim(fcs$test$all[[1]])[2]] <- "Lambda.Kappa.ks.all"

  # saveRDS(fcs$test$all, file.path(output_dir, "fcs", "test", "all.RDS"))
  #
  # fcs$test$all <- readRDS(file.path(output_dir, "fcs", "test", "all.RDS"))

  colnames(fcs$test$all[[1]])



  ### Test gated Cells (CD19+/CD3+)

  ## ----loop-test-subpopulations----------------------------------------------------------------------------
  if (verbose) message("Generating Test Statistics for gated populations")
  methods <- c("kolmsmir")
  fcs$test$tubes <- matrix(
    nrow = length(fcs$bin[[1]][[2]]),
    ncol = (sum(!is.na(fcs$lookup_matrix[[1]][, 2])) * 2 +
              sum(!is.na(fcs$lookup_matrix[[1]][, 3])) * 2) *
      length(methods)
  )

  for (method in seq_along(methods)) {
    for (dataset in seq_along(fcs$filt$bin_tubes)) {
      for (panel in seq_along(fcs$filt$bin_tubes[[dataset]])) {
        for (sample in seq_along(fcs$filt$bin_tubes[[dataset]][[panel]])) {
          for (channel in which(!is.na(fcs$lookup_matrix[[1]][, -1][, panel]))) {
            fcs$test$tubes[
              sample,
              which(
                which(
                  !is.na(fcs$lookup_matrix[[1]][, -1][, panel])
                ) %in%
                  channel
              ) +
                (panel - 1) *
                sum(
                  !is.na(fcs$lookup_matrix[[1]][, -1][, panel - 1])
                )
              +
                (dataset - 1) *
                (sum(!is.na(fcs$lookup_matrix[[1]][, 2])) +
                   sum(!is.na(fcs$lookup_matrix[[1]][, 3]))) +
                (method - 1) *
                (sum(!is.na(fcs$lookup_matrix[[1]][, 2])) * 2 +
                   sum(!is.na(fcs$lookup_matrix[[1]][, 3])) * 2)
            ] <-
              ecdf_test(fcs$bin[[1]][[1]][[sample]][[channel]],
                        fcs$filt$bin_tubes[[dataset]][[panel]][[sample]][[channel]],
                        method = methods[[method]]
              ) %>%
              tidyr::replace_na(0)
          }
        }
      }
    }
  }

  newcolnames <- fcs$lookup_matrix[[1]] %>%
    dplyr::select(-dplyr::one_of("channel")) %>%
    dplyr::mutate(tube1 = stringr::str_replace(.data$tube1, "$", "_CD19")) %>%
    dplyr::mutate(tube2 = stringr::str_replace(.data$tube2, "$", "_CD3")) %>%
    purrr::flatten()

  colnames(fcs$test$tubes) <-
    newcolnames[!is.na(newcolnames)] %>%
    c(newcolnames[!is.na(newcolnames)] %>%
        stringr::str_replace("$", "_CD45")) %>%
    stringr::str_replace("$", ".ks") %>%
    # c(
    #   newcolnames[!is.na(newcolnames)] %>%
    #     c(newcolnames[!is.na(newcolnames)] %>%
    #         stringr::str_replace("$", "_CD45")) %>%
    #     stringr::str_replace("$", ".ws")
    #   ) %>%
    make.names()

  fcs$test$tubes <-
    fcs$test$tubes[, !stringr::str_detect(
      colnames(fcs$test$tubes),
      ".*(CD3_CD3)|(CD19_CD19)|(CD45_).*"
    )]

  rm(newcolnames, dataset, panel, sample, channel)

  head(fcs$test$tubes)



  ## Lab Results
  ### Explore Available Parameters

  ## ----load-matrix-lab-------------------------------------------------------------------------------------
  # ...


  ## ----NA-management-lab-----------------------------------------------------------------------------------
  # ...



  ## Conjoin Parameters to mod$training Matrix

  ## ----conjoin-results-from-looped-workflow----------------------------------------------------------------
  # Generate Lambda-Kappa-Ratio
  if (verbose) message("Generate dummy variables")
  lambda_kappa_diff <- function(x, y) {
    (x$true - y$true)
  }

  lambda_kappa_rat <- function(x, y) {
    log(x$true + 1) - log(y$true + 1)
  }

  # Create mod$training matrix
  mod <- list()
  mod$train$raw <-
    # metrics for CD19-/Cd3-pos. cells
    fcs$test$tubes %>%
    # Count of gated cells
    cbind(
      tibble::tibble(
        CD19.perc = sapply(fcs$filt$amount$cd19, function(x) x$p),
        CD19_CD45.perc = sapply(fcs$filt$amount$cd45_cd19, function(x) x$p),
        CD3.perc = sapply(fcs$filt$amount$cd3, function(x) x$p),
        CD4.perc = sapply(fcs$filt$amount$cd4, function(x) x$p),
        CD8.perc = sapply(fcs$filt$amount$cd8, function(x) x$p),
        Kappa.perc = sapply(fcs$filt$amount$kappa, function(x) x$p),
        Kappa_CD45.perc = sapply(fcs$filt$amount$cd45_kappa, function(x) x$p),
        Lambda.perc = sapply(fcs$filt$amount$lambda, function(x) x$p),
        Lambda_CD45.perc = sapply(fcs$filt$amount$cd45_lambda, function(x) x$p),
        CD45.perc = sapply(fcs$filt$amount$cd45, function(x) x$p),
        # Dummy Variables
        # CD4-CD8-Ratio
        CD4.CD8 = sapply(
          1:length(fcs$filt$amount$cd4),
          function(x) {
            (fcs$filt$amount$cd4[[x]]$true + 1) /
              (fcs$filt$amount$cd8[[x]]$true + 1)
          }
        ),
        # CD4-CD8-Ratio
        CD4.CD8.log = sapply(
          1:length(fcs$filt$amount$cd4),
          function(x) {
            log(fcs$filt$amount$cd4[[x]]$true + 1) -
              log(fcs$filt$amount$cd8[[x]]$true + 1)
          }
        ),
        # Lambda*Kappa (Light Chain Expression)
        LambdaXKappa = mapply(
          function(x, y) {
            x$true * y$true
          },
          fcs$filt$amount$kappa,
          fcs$filt$amount$lambda
        ),
        # Log Lambda*Kappa (Light Chain Expression)
        LambdaXKappa.log = mapply(
          function(x, y) {
            log(x$true * y$true + 1)
          },
          fcs$filt$amount$kappa,
          fcs$filt$amount$lambda
        ),
        # Lambda+Kappa (Light Chain Expression)
        LambdaPKappa = mapply(
          function(x, y) {
            x$true + y$true
          },
          fcs$filt$amount$kappa,
          fcs$filt$amount$lambda
        ),
        # Log Lambda+Kappa (Light Chain Expression)
        LambdaPKappa.log = mapply(
          function(x, y) {
            log(x$true + y$true + 1)
          },
          fcs$filt$amount$kappa,
          fcs$filt$amount$lambda
        ),
        # Lambda-Kappa-Diff. (Light Chain Restriction)
        Lambda.Kappa.abs = mapply(
          lambda_kappa_diff,
          fcs$filt$amount$kappa,
          fcs$filt$amount$lambda
        ) %>%
          abs(),
        # Lambda-Kappa-Diff. (Light Chain Restriction)
        Lambda.Kappa.squ = mapply(
          lambda_kappa_diff,
          fcs$filt$amount$kappa,
          fcs$filt$amount$lambda
        ) %>%
          raise_to_power(2),
        # Lambda-Kappa-Diff. (Light Chain Restriction)
        Lambda.Kappa.log = mapply(
          lambda_kappa_diff,
          fcs$filt$amount$kappa,
          fcs$filt$amount$lambda
        ) %>%
          raise_to_power(2) %>%
          add(1) %>%
          log(),
        # Lambda-Kappa-Rat. (Light Chain Restriction)
        Lambda.Kappa.rat.abs = mapply(
          lambda_kappa_rat,
          fcs$filt$amount$kappa,
          fcs$filt$amount$lambda
        ) %>%
          abs(),
        # Lambda-Kappa-Rat. (Light Chain Restriction)
        Lambda.Kappa.rat.squ = mapply(
          lambda_kappa_rat,
          fcs$filt$amount$kappa,
          fcs$filt$amount$lambda
        ) %>%
          raise_to_power(2),
        # Lambda-Kappa-Ratio
        Lambda.Kappa_CD45.abs = mapply(
          lambda_kappa_diff,
          fcs$filt$amount$cd45_kappa,
          fcs$filt$amount$cd45_lambda
        ) %>%
          abs(),
        # Lambda-Kappa-Ratio
        Lambda.Kappa_CD45.squ = mapply(
          lambda_kappa_diff,
          fcs$filt$amount$cd45_kappa,
          fcs$filt$amount$cd45_lambda
        ) %>%
          raise_to_power(2),
        # Lambda-Kappa-Ratio
        Lambda.Kappa_CD45.log = mapply(
          lambda_kappa_diff,
          fcs$filt$amount$cd45_kappa,
          fcs$filt$amount$cd45_lambda
        ) %>%
          raise_to_power(2) %>%
          add(1) %>%
          log(),
        # Lambda-Kappa-Rat. (Light Chain Restriction)
        Lambda.Kappa_CD45.rat.abs = mapply(
          lambda_kappa_rat,
          fcs$filt$amount$cd45_kappa,
          fcs$filt$amount$cd45_lambda
        ) %>%
          abs(),
        # Lambda-Kappa-Rat. (Light Chain Restriction)
        Lambda.Kappa_CD45.rat.squ = mapply(
          lambda_kappa_rat,
          fcs$filt$amount$cd45_kappa,
          fcs$filt$amount$cd45_lambda
        ) %>%
          raise_to_power(2)
      )
    ) %>%
    as.matrix() %>%
    # metrics over all cells
    cbind(fcs$test$all[[1]][])
}
