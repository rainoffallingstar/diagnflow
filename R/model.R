#' Wrapper function running [model_()] functions in a cross-validation step
#'
#' @param fcs A diagnFCS object
#' @param directory character(1), path to save output to, checked for existence
#' @param id folder name of output folder, generated if not existent
#' @param model_methods character vector of function names that receive and
#'   output a matrix, may be a formula
#' @param ... Passed to called methods, will be -in contrast to [preprocess()]
#'   and [generate_mat]- directly passed to the model_ function
#' @param cv_repeats Number of cross-validation repeats
#' @param own_functions logical(1), Does the user also provide their own
#'   functions in use_methods
#' @param verbose logical(1), Should the function output progress messages
#' @param save Save result of CV as *.RDS
#'
#' @return A diagnFCS object
#' @export
model <- function(fcs, directory, id, model_methods, ...,
                  cv_repeats = 100,
                  own_functions = FALSE,
                  verbose = FALSE,
                  save = TRUE) {
  # TODO Which columns of the tibble in the slot metadat constitute what?
  # -> Either implement parameters for this or impose specific column names in
  # [diagnFCS()]

  # Create directory for downstream output
  output_dir <- file.path(directory, id)
  if (!dir.exists(output_dir)) dir.create(output_dir)

  if (!dir.exists(file.path(output_dir, "mod", "train"))) {
    if(verbose) message(paste(
      "Creating folder",
      file.path(output_dir, "mod", "train")
    ))
    dir.create(file.path(output_dir, "mod", "train"), recursive = TRUE)
  }

  # model function should exist
  if (!own_functions) {
    if (verbose) message("Only using functions defined in diagnFlow")
    model_methods <- match.arg(
      model_methods, c(
        "glmnet",
        "e1071",
        "nnet",
        "caret"
      ),
      # In difference to generate_mat multiple methods make no sense here
      # Ensembles will be evaluated in tune()
      # after all hyperparameters are tuned
      several.ok = FALSE
    )
  } else {
    if (verbose) message("Using user-defined function")
    # Checking that these function at least exist
    stopifnot((exists(paste0("use_", model_methods),
                      mode = "function"
    )))
  }
  if (verbose) {
    message(
      "Chosen model: ", '"',
      (model_methods), '"'
    )
  }

  # Passed parameters
  # Evaluate and store ... arguments
  model_parameters <- rlang::list2(...)
  if (verbose & length(model_parameters) != 0) {
    message(
      "Passing parameters to ", model_methods, ': "',
      utils::capture.output(utils::str(model_parameters)), '"'
    )
  }

  # Check missiness in NA
  tmp_NA <- sapply(fcs$mod$train$clean, function(co) {
    co %>%
      is.na() %>%
      sum()
  }) != 0
  if(verbose){
    message('Columns with NA values: "',
            paste0(colnames(fcs$mod$train$clean)[which(tmp_NA)],
                   collapse = '", "'), '"')
  }
  stopifnot(all(!tmp_NA))
  rm(tmp_NA)

  fcs$mod$cv$pred <-
    future_sapply(1:cv_repeats, future.seed=453,
                  function(seed){
                    if(verbose) message("Construct k-folds")
                    set.seed(seed)
                    foldno <- sample(rep(seq(10),
                                         length = nrow(fcs$mod$train$clean)))

                    if(verbose) message("Create models")
                    set.seed(seed)
                    cv_model <- lapply(seq(10), function(i){
                      if(length(model_parameters) == 0){
                        rlang::exec(paste0("model_", model_methods),
                                    X = fcs$mod$train$clean[foldno != i,],
                                    y = fcs$metadata$dlbclYN[foldno != i],
                                    verbose = verbose)
                      }else{
                        rlang::exec(paste0("model_", model_methods),
                                    X = fcs$mod$train$clean[foldno != i,],
                                    y = fcs$metadata$dlbclYN[foldno != i],
                                    !!!model_parameters,
                                    verbose = verbose)
                      }
                    })

                    if(verbose) message("Apply generated models")
                    cv_predict <- lapply(seq(10), function(i){
                      rlang::exec(
                        function(model_output, newX) {
                          cv_model[[i]]$model(model_output, newX,
                                              verbose = verbose)
                        },
                        model_output = cv_model[[i]],
                        newX = fcs$mod$train$clean[foldno == i,]
                      )
                    })

                    pred <- numeric()
                    for(i in seq(10)){
                      pred[which(foldno == i)] <- cv_predict[[i]]
                    }

                    return(pred)
                  })

  if(!dir.exists(file.path(output_dir, "mod", "cv"))){
    if(verbose) message(paste("Creating folder",
                              file.path(output_dir, "mod", "cv")))
    dir.create(file.path(output_dir, "mod", "cv"), recursive = TRUE)
  }
  if(save){
    if(verbose) message("Saving output from CV")
    saveRDS(fcs$mod$cv$pred, file.path(output_dir, "mod", "cv",
                                       "pred.RDS"))
  }

  return(fcs)
}

#' Generate test metrics for the model tested in the CV step implemented in
#' [model()]
#'
#' @param fcs A diagnFCS object
#'
#' @return A tibble with the columns auc, aucpr, sens and spec and one row for
#'   every CV repeat
#' @export
score_cv <- function(fcs){
  pred <- ROCR::prediction(
    fcs$mod$cv$pred,
    matrix(rep(fcs$metadata$dlbclYN, ncol(fcs$mod$cv$pred)),
           nrow = nrow(fcs$metadata)))
  perf <- tibble::tibble(
    auc = ROCR::performance(pred, measure = "auc")@y.values %>%
      unlist(),
    aucpr = ROCR::performance(pred, measure = "aucpr")@y.values %>%
      unlist(),
    sens = ROCR::performance(pred, measure = "sens")@y.values %>%
      sapply(function(x) x[[2]]),
    spec = ROCR::performance(pred, measure = "spec")@y.values %>%
      sapply(function(x) x[[2]]))
  return(perf)
}

#' Generate a figure for the model tested in the CV step implemented in
#' [model()]
#'
#' @param fcs A diagnFCS object
#' @param directory character(1), path to save output to, checked for existence
#' @param id folder name of output folder, generated if not existent
#' @param cv_repeats Numer of repeats in CV
#'
#' @return A ggplot that is also printed to pdf
#' @export
visualize_cv <- function(fcs, directory, id, cv_repeats = 100){
  tricky <- fcs$mod$cv$pred %>%
    rowSums() %>%
    tibble::as_tibble() %>%
    dplyr::mutate(ground_truth = fcs$metadata$dlbclYN) %>%
    as.matrix() %>%
    vctrs::vec_count() %>%
    as.matrix() %>%
    tibble::as_tibble()
  plot_tricky <- tricky %>%
    ggplot2::ggplot() +
    ggplot2::theme_minimal() +
    ggplot2::geom_col(ggplot2::aes(x = .data$key.value /
                                     cv_repeats * 100,
                                   y = .data$count,
                                   fill = ifelse(.data$key.ground_truth == 1,
                                                  "DLBCL", "Non-DLBCL"))) +
    ggplot2::theme(legend.position = "top",
                   legend.title = ggplot2::element_blank()) +
    ggplot2::xlab("misclassified in % of all CV runs")

  # TODO more plot from diagnFACS
  # TODO print to pdf

  return(plot_tricky)

  # # Putting all together
  # outp <- ggpubr:: ggarrange(plotlist = list(
  #   ggpubr:: ggarrange(
  #     plotlist = list(figure$glmnet$zoomed,
  #                     ggpubr:: ggarrange(plotlist = list(figure$cv_results,
  #                                                        figure$misclass_diagn),
  #                                        ncol = 1,
  #                                        labels = c("b", "c"))),
  #     nrow = 1,
  #     labels = c("a", NULL),
  #     widths = c(3, 1)),
  #   ggpubr:: ggarrange(plotlist = list(figure$scatterplot_cv_probabs),
  #                      nrow = 1,
  #                      labels = c("d"),
  #                      widths = c(2, 1, 1))),
  #   ncol = 1,
  #   heights = c(2, 1))
  # outp
}
