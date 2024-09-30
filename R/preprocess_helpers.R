#' Functional to directly apply functions
#'
#' Directly apply a function to each flowframe of a diagnFCS object. In contrast
#' to [apply_QC2ff()] [apply2ff()] returns a matrix.
#'
#' @returns a numeric matrix
#'
#' @param fcs diagnFCS object
#' @param fu Function that receives 1 a flowFrame 2 a second flowFrame or ... and creates a numeric matrix
#' @param ... Parameters to function 'fu'
#' @param slot_in slot of fcs to use for
#' @param verbose logical(1), Should the function print progress messages
#' @param output_dir Where to load / save intermediate steps
#' @param scatter_channels Scatter channels, defaults to regex "FSC|SSC"
#' @param load Load data if available Y/N
#' @param save Save data if `output_dir` is not `NULL` Y/N
#' @param progressbar logical(1), Display progressbar Y/N
#' @param ignore_antibods Backbone antibodies to ignore
#'
#' @name apply2ff
apply2ff <- function(fcs, fu,
                     output_dir = NULL,
                     ..., scatter_channels = NULL,
                     slot_in = "clean",
                     verbose = TRUE, progressbar = TRUE,
                     load = FALSE, save = FALSE,
                     ignore_antibods = c("CD19", "CD3")) {
  # End-User has to for example call progressr::handlers(global = TRUE)
  # for the progressbar to be displayed
  if (as.character(fu) == "use_metrics") {
    apply2ff_metrics(
      fcs = fcs, fu = fu,
      ...,
      slot_in = slot_in,
      verbose = verbose,
      progressbar = progressbar
    )
  } else if (as.character(fu) == "use_gating") {
    args <- rlang::list2(...)
    if (verbose) {
      message(
        "Passing parameters ",
        utils::capture.output(utils::str(args))
      )
    }
    rlang::exec(
      apply2ff_gating,
      fcs = fcs, fu = fu,
      output_dir = output_dir,
      !!!args,
      slot_in = slot_in,
      verbose = verbose, progressbar = progressbar,
      load = load, save = save,
      ignore_antibods = ignore_antibods
    )
  } else {
    args <- rlang::list2(...)
    if (verbose) {
      message(
        "Passing parameters ",
        utils::capture.output(utils::str(args))
      )
    }
    outp <- mapply(function(fs, antibods, fu, args, chans){
      tib <- mapply(function(ff, fu, args, chans, antibods){
        if(!any(scatter_channels %in% colnames(ff))){
          warning(paste(scatter_channels, collapse = " / "),
                  " not found in data, ",
                  "defaulting to grep(\"(SSC|FSC)\".")
          scatter_channels <- NULL
        }
        if(is.null(scatter_channels)){
          scatter_channels_pos <- grep("(SSC|FSC)", colnames(ff))
        } else {
          scatter_channels_pos <- colnames(ff) %in% scatter_channels
            }
        ff <- ff[, c(colnames(ff)[scatter_channels_pos],
                     chans[!is.na(antibods)])]
        colnames(ff) <- c(colnames(ff)[scatter_channels_pos],
                          antibods[!is.na(antibods)])
        rlang::exec(fu, ff, !!!args)
      }, fs, MoreArgs = list(fu = fu, args = args,
                             chans = chans,
                             antibods = antibods), SIMPLIFY = TRUE) %>%
        t() %>% tibble::as_tibble()
    }, fcs[[slot_in]][fcs$lookup_matrix %>% is.na() %>% apply(1, all)],
    antibods = as.list(as.data.frame(t(fcs$lookup_matrix[
      !fcs$lookup_matrix %>% is.na() %>% apply(1, all),]))),
    MoreArgs = list(fu = fu,
                    args = args,
                    chans = colnames(fcs$lookup_matrix)),
    SIMPLIFY = FALSE)
    return(outp)
  }
}
#' @describeIn apply2ff apply2ff_gating
apply2ff_gating <- function(fcs, fu,
                            output_dir = NULL,
                            gatmethod = "flowclust1d",
                            slot_in = "clean",
                            verbose = TRUE, progressbar = TRUE,
                            load = FALSE, save = FALSE,
                            ignore_antibods = c("CD19", "CD3")) {
  stopifnot(!is.null(fcs$filt$tubes))
  alreadyrun <- !is.null(output_dir)
  if (alreadyrun) {
    alreadyrun <- file.exists(file.path(
      output_dir,
      "apply2ff_gating.RDS"
    ))
  }
  if (load & alreadyrun) {
    fcs$filt$obj$gate_all <- readRDS(file.path(output_dir,
                                               "apply2ff_gating.RDS"))
  } else {
    if (verbose) message("Applying Gating")
    if (progressbar) {
      pb <- progressr::progressor(
        steps = sum(!is.na(fcs$lookup_matrix)) *
          length(fcs$filt$tubes) * length(fcs$filt$tubes$tube1)
      )
    }

    # Prepare vectors to differentiate unstained and stained tubes
    stained_tube_position <- which(
      sapply(fcs$lookup_matrix %>% t(), function(co) !all(is.na(co)))
    )
    unstained_tube_position <- which(
      sapply(fcs$lookup_matrix %>% t(), function(co) all(is.na(co)))
    )
    # Recycle the unstained tubes for the nearest stained tubes
    unstained_ind <- NULL
    for (i in seq_along(unstained_tube_position)) {
      unstained_ind <- c(
        unstained_ind,
        rep(
          unstained_tube_position[[i]],
          sum(c(-Inf, unstained_tube_position, Inf)[[i + 2]] >
                stained_tube_position &
                unstained_tube_position[[i]] <=
                stained_tube_position)
        )
      )
    }

    fcs$filt$obj$gate_all <-
      mapply(function(tube, control, prevfilts,
                      antibods, ignore_antibods, gatmethod) {
        newfilts <- mapply(
          function(antibod, chan, tube, control, gatmethod) {
            future.apply::future_mapply(function(nam, elem, contr_elem,
                                                 chan, antibod, gatmethod) {
              if (progressbar) pb()
              if (length(gatmethod) == 1 &
                  gatmethod[[1]] == "flowclust1d") {
                return(suppressMessages(
                  openCyto::gate_flowclust_1d(elem,
                                              params = chan,
                                              filterId = antibod,
                                              K = 2)
                ))
              } else if (length(gatmethod) == 1 &
                         gatmethod[[1]] == "quantile") {
                # Ungloriously copied from thresh()
                if (nrow(contr_elem) == 0) {
                  filt_thresh <- 0
                } else {
                  filt_thresh <-
                    flowCore::exprs(contr_elem)[, chan] %>%
                    stats::quantile(probs = 0.99, type = 7) %>%
                    mean()
                }

                # Return FilterObject
                # Using rlang::exec to use quasi-quotation of channel name
                return(rlang::exec(flowCore::rectangleGate,
                                   filterId = antibod,
                                   !!chan := c(filt_thresh, Inf))
                )
              }
            },
            nam = flowCore::sampleNames(tube),
            elem = tube, contr_elem = control,
            MoreArgs = list(
              chan = chan,
              antibod = antibod,
              gatmethod = gatmethod
            ), SIMPLIFY = FALSE, future.seed = TRUE
            )
          },
          antibods[!is.na(antibods) &
                     !antibods %in% ignore_antibods &
                     !antibods %in% names(prevfilts)],
          colnames(fcs$lookup_matrix)[!is.na(antibods) &
                                        !antibods %in% ignore_antibods &
                                        !antibods %in% names(prevfilts)],
          MoreArgs = list(
            tube = tube,
            control = control,
            gatmethod = gatmethod
          ), SIMPLIFY = FALSE
        )
        return(c(prevfilts, newfilts))
      },
      tube = fcs$filt$tubes[stained_tube_position],
      control = fcs$filt$tubes[unstained_ind],
      prevfilts = fcs$filt$obj$tubes[stained_tube_position],
      antibods = (fcs$lookup_matrix %>% t() %>% as.data.frame() %>% as.list())[stained_tube_position],
      MoreArgs = list(ignore_antibods = ignore_antibods,
                      gatmethod = gatmethod),
      SIMPLIFY = FALSE
      )
    if (save & !is.null(output_dir)) {
      saveRDS(fcs$filt$obj$tubes, file.path(
        output_dir,
        "apply2ff_gating.RDS"
      ))
    }
  }
  # Apply filters with flowCore::filter and save relative amount
  outp <-
    mapply(function(tube, filtobj_lis) {
      if (is.null(filtobj_lis)) {
        return(NULL)
      } else {
        mapply(function(filtobjs, tube) {
          mapply(function(elem, filtobj) {
            # TODO Value handling: Is the filter really an antibody?
            # Current naive way problematic if e.g. !is.null(quadgate_fun)
            filtres <- flowCore::filter(elem, filtobj)
            return(sum(filtres@subSet) / length(filtres@subSet))
          }, elem = tube, filtobj = filtobjs)
        }, filtobjs = filtobj_lis, MoreArgs = list(tube = tube)) %>%
          tibble::as_tibble() %>%
          dplyr::select(-dplyr::any_of(ignore_antibods))
      }
    }, tube = fcs$filt$tubes[stained_tube_position],
    filtobj_lis = fcs$filt$obj$gate_all) %>%
    dplyr::bind_cols()
  return(outp)
}
#' @describeIn apply2ff apply2ff_metrics
apply2ff_metrics <- function(fcs, fu, ..., slot_in = "clean",
                             scatter_channels = c("FSC.A", "SSC.A"),
                             verbose = FALSE, progressbar = FALSE) {
  . <- "Prevent R CMD CHECK Note"

  # funname <- as.character(substitute(fu))
  # # # Use that bit of purrr magic (esp. anonymous functions)
  # # fu <- purrr::as_mapper(fu)
  # if(verbose) message("Applying ", funname)

  args <- rlang::list2(...)
  if (verbose) {
    message(
      "Passing parameters ",
      utils::capture.output(utils::str(args))
    )
  }

  # Choose channels of interest and identify control tubes redundant with
  # create_antibody_matrix() in gating.R
  descs <- sapply(fcs[[slot_in]], function(tube) {

    # Get descriptions and count unique combinations
    desc <- flowCore::fsApply(tube, function(elem) {
      flowCore::pData(elem@parameters)$desc
    }) %>%
      vctrs::vec_count()

    # Handle heterogeneous channel descriptions
    if (nrow(desc) > 1) {
      if (verbose) {
        message(
          "Channel descriptions not homogeneous, ",
          "the descriptions of ",
          length(tube) - desc[[2]][[1]],
          " sample(s) will be adjusted"
        )
      }
    }
    desc[1, 1] %>%
      as.character() %>%
      return()
  }) %>%
    as.data.frame()


  # Make sure the channel names align over all tubes and samples
  stopifnot(all(1 ==
                  sapply(fcs[[slot_in]], function(tube) {
                    nrow(
                      flowCore::fsApply(tube, function(elem) {
                        flowCore::pData(elem@parameters)$name
                      }) %>%
                        vctrs::vec_count()
                    )
                  })))
  rownames(descs) <- flowCore::pData(fcs[[slot_in]][[1]][[1]]@parameters)$name

  unstained_stained <- apply(
    descs, 2,
    function(co) sum(is.na(co)) == nrow(descs)
  ) %>%
    tibble::as_tibble_col(column_name = "unstained") %>%
    dplyr::mutate(
      tubename = names(descs), .before = "unstained",
      control = ifelse(.data$unstained, .data$tubename, NA)
    ) %>%
    tidyr::fill(.data$control)

  # Progress Bar
  if (progressbar) {
    pb <- utils::txtProgressBar(
      min = 0,
      max = sum(!unstained_stained$unstained) + 1,
      style = 3
    )
  }

  # use_ function is not found when using future_lapply
  # May be related to https://github.com/HenrikBengtsson/future/issues/139
  fu_warnings <- NULL
  warn_handler <- function(w) {
    fu_warnings <<- c(fu_warnings, list(w))
    invokeRestart("muffleWarning")
  }
  mat <- withCallingHandlers(
    {
      mapply(
        function(tube, contr, desc, namdescs, verbose) {

          # update progress bar
          if (progressbar) utils::setTxtProgressBar(pb, utils::getTxtProgressBar(pb) + 1)

          tibs <- future.apply::future_mapply(function(elem, elem2,
                                                       desc, namdescs,
                                                       verbose) {
            # Choose channels of interest: scatter channels and
            # channels with a non-NA description (= stained)
            elem <- elem[, namdescs %in% scatter_channels |
                           !is.na(desc)]
            elem2 <- elem2[, namdescs %in% scatter_channels |
                             !is.na(desc)]

            # Rename channels with non-NA description
            for (i in seq_along(flowCore::colnames(elem))) {
              if (!flowCore::colnames(elem)[[i]] %in% scatter_channels) {
                flowCore::colnames(elem)[[i]] <-
                  desc[namdescs == flowCore::colnames(elem)[[i]]]
              }
            }

            # Run function fu
            rlang::exec(
              .fn = fu, elem, elem2,
              !!!args, verbose = verbose
            )
          },
          flowCore::flowSet_to_list(tube),
          flowCore::flowSet_to_list(contr),
          MoreArgs = list(
            desc = desc,
            namdescs = namdescs,
            verbose = verbose
          ),
          # list output
          SIMPLIFY = FALSE
          ) %>%
            dplyr::bind_rows()

          return(tibs)
        },
        # stained tubes
        fcs[[slot_in]][!unstained_stained$unstained],
        # respective control tubes
        fcs[[slot_in]][unstained_stained[!unstained_stained$unstained, ]$control],
        # Channel descriptions
        as.list(descs)[!unstained_stained$unstained],
        # Constants
        MoreArgs = list(
          namdescs = rownames(descs),
          verbose = verbose
        ),
        # list output
        SIMPLIFY = FALSE
      )
    },
    warning = warn_handler
  )

  # update progress bar
  if (progressbar) utils::setTxtProgressBar(pb, utils::getTxtProgressBar(pb) + 1)

  # Average redundant columns
  outp <- sapply(mat, colnames) %>%
    unlist() %>%
    as.character() %>%
    unique() %>%
    lapply(function(colnam, matr) {
      lapply(matr, function(ma) ma[, colnames(ma) == colnam]) %>%
        dplyr::bind_cols(
          .name_repair = ~ vctrs::vec_as_names(
            ...,
            repair = "minimal", quiet = TRUE
          )
        ) %>%
        rowMeans() %>%
        tibble::as_tibble() %>%
        dplyr::rename(!!colnam := .data$value)
    }, matr = mat) %>%
    dplyr::bind_cols()

  # Close Progress Bar
  if (progressbar) close(pb)

  if (!is.null(fu_warnings)) {
    fu_warning_messages <-
      sapply(fu_warnings, function(wn) wn$message) %>%
      vctrs::vec_count()
    message(
      "! ", length(fu_warnings),
      " calls to ", fu, " produced warnings !\n",
      apply(
        fu_warning_messages, 1,
        function(ro) {
          paste0(ro[["count"]], " with message: ", "\"", ro[["key"]], "\"\n")
        }
      ), "\n",
      "Please refer to fcs$warnings$", fu, " for all original messages."
    )
    fcs$warnings[[fu]] <- c(fcs$warnings[[fu]], fu_warnings)
  }

  return(outp)
}

#' Bin a flow frame
#'
#' It may be worthwhile to change the input from a flowFrame to a matrix and use
#' it in conjunction with `fsApply(use.exprs = TRUE)`
#'
#' @param ff Stained [flowCore::flowFrame]
#' @param ff2 For legacy purposes
#' @param bins Number of bins
#' @param dims Dimensions of binning, results concatenated if `length(dims) > 1`
#' @param cut_edges Discard part of the lowest and highest values to handle
#'   outliers using [stats::quantile()]
#' @param quantile Passed to [stats::quantile()] if cut_edges = TRUE
#' @param verbose logical(1), Should the function print progress messages
#'
#' @return A numeric tibble row
use_binning <- function(ff, ff2 = NULL,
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
  outp <- flowCore::exprs(ff) %>%
    tibble::as_tibble(.name_repair = "minimal")

  # Discard outliers
  if (cut_edges == TRUE) {
    rlang::abort("cut_edges = TRUE not implemented as of yet")
  }

  # Binning
  outp_factors <- outp %>%
    dplyr::mutate(dplyr::across(.cols = dplyr::everything(),
                                .fns = ~ cut(.x, bins,
                                             ordered_result = TRUE,
                                             labels = 1:bins
                                )))

  # 1d: Tally columns, 2d: Tally all combinations of two columns
  lapply(dims, function(dims) {
    if (dims == 1L) {
      mapply(
        function(x, y) {
          tapply(x, y, length) %>% list()
        },
        outp, outp_factors
      ) %>%
        unlist() %>%
        tidyr::replace_na(0) %>%
        tibble::as_tibble_row(
          .name_repair = ~ vctrs::vec_as_names(
            ...,
            repair = "minimal", quiet = TRUE
          )
        )
    } else {
      # scales heavily with dims
      # 2) 2s 3) 4.5s 4) 13.5s 5)
      if (ncol(outp_factors) < dims) {
        return(NULL)
      }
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
#' Run time heavily scales with the `dims`
#' @return A character vector
multidim_bin <- function(outp_factors, dims = 2, verbose = FALSE) {
  # -------------------------------------------
  # Runtime of this piece scales heavily with higher dims
  # 1) 0.056s, 2) 0.069s, 3) 0.14s, 4) 1.1s, 5) 29.22s 6) >>120s
  # Important as we'll loop this quite heavily,
  # 1 < dims < 5 probably the sweet spot
  . <- "To prevent R CMD CHECK note"
  combos <- do.call(expand.grid, rep(list(colnames(outp_factors)), dims)) %>%
    t() %>%
    tibble::as_tibble(
      .name_repair = ~ vctrs::vec_as_names(
        ...,
        repair = "unique", quiet = TRUE
      )
    ) %>%
    dplyr::mutate(dplyr::across(.cols = dplyr::everything(),
                                .fns = sort)) %>%
    t() %>%
    tibble::as_tibble(
      .name_repair = ~ vctrs::vec_as_names(
        ...,
        repair = "unique", quiet = TRUE
      )
    ) %>%
    dplyr::distinct() %>%
    dplyr::filter(., apply(
      ., 1,
      function(ro) length(unique(ro))
    ) == ncol(.))
  # ------------------------------------------
  apply(combos, 1, function(coln) {
    tmp <- outp_factors[, coln]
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
          ...,
          repair = "minimal", quiet = TRUE
        )
      ) %>%
      return()
  }) %>%
    dplyr::bind_cols() %>%
    return()
}


#' Generate Test Statistics for a flowFrame
#'
#' The function calls upon ecdf_test
#'
#' @param ff Stained [flowCore::flowFrame]
#' @param ff2 Unstained [flowCore::flowFrame]
#' @param methods Choice of kolmsmir, wasserstein and cramervmises
#' @param verbose Defaults to FALSE
#'
#' @return A numeric vector
use_metrics <- function(ff, ff2,
                        methods = c("ks", "ws", "cm"),
                        verbose = FALSE) {
  methods <- match.arg(methods, several.ok = TRUE)

  lapply(methods, function(method) {
    future.apply::future_mapply(
      function(stained, unstained) {
        ecdf_test(unstained, stained, method)
      },
      flowCore::exprs(ff) %>% as.data.frame() %>% as.list(),
      flowCore::exprs(ff2) %>% as.data.frame() %>% as.list()
    ) %>%
      tibble::as_tibble_row() %>%
      dplyr::rename_with(~ paste0(method, "_", .x))
  }) %>%
    dplyr::bind_cols()
}
