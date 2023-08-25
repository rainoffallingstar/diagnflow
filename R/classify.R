#' Wrapper function running [model_()] functions in a cross-validation step
#'
#' @param fcs A diagnFCS object
#' @param directory character(1), path to save output to, checked for existence
#' @param id folder name of output folder, generated if not existent
#' @param classify_method character vector of function names that receive and
#'   output a matrix, may be a formula
#' @param ... Passed to called methods, will be -in contrast to [preprocess()]
#'   and [generate_mat]- directly passed to the model_ function
#' @param cv_repeats Number of cross-validation repeats
#' @param folds Number of folds in Cross-Validation
#' @param own_functions logical(1), Does the user also provide their own
#'   functions in use_methods
#' @param verbose logical(1), Should the function output progress messages
#' @param save Save result of CV as *.RDS
#' @param load Load result of CV from directory
#' @param progressbar TODO Display progress bar using progressr Y/N
#'
#' @return A diagnFCS object
#' @export
classify <- function(fcs, classify_method, ...,
                     id = NULL, directory = NULL,
                     cv_repeats = 100,
                     folds = 10,
                     own_functions = FALSE,
                     verbose = FALSE, progressbar = FALSE,
                     load = TRUE, save = TRUE) {
  # TODO Which columns of the tibble in the slot metadat constitute what?
  # -> Either implement parameters for this or impose specific column names in
  # [diagnFCS()]

  if (!is.null(directory)) {
    stopifnot(length(directory) == 1)
    stopifnot(dir.exists(directory))
    directory <- path.expand(directory)
  } else {
    stopifnot(
      !is.null(fcs$dir),
      !is.null(fcs$id$preprocess),
      !is.null(fcs$id$gate),
      !is.null(fcs$id$generate_mat)
    )
    directory <- file.path(
      fcs$dir, fcs$id$preprocess,
      fcs$id$gate, fcs$id$generate_mat
    )
  }

  # Passed parameters
  # Evaluate and store ... arguments
  model_parameters <- rlang::list2(...)
  if (verbose & length(model_parameters) != 0) {
    message(
      "Passing parameters to ", classify_method, ': "',
      utils::capture.output(utils::str(model_parameters)), '"'
    )
  }


  id_param_col <- params2string(model_parameters)

  if (!is.null(id)) {
    if (is.numeric(id)) id <- as.character(id)
    stopifnot(is.character(id) && length(id) == 1)
    fcs$id$classify <- file.path(id, id_param_col)
  } else {
    fcs$id$classify <- file.path(classify_method, id_param_col)

    if(load | save) {
      fcs$id$classify <- create_id(id_string = fcs$id$classify,
                                   directory = directory,
                                   category = "classify",
                                   verbose = verbose)
    }
  }

  # Create directory for downstream output
  output_dir <- file.path(directory, fcs$id$classify)

  if(load & file.exists(file.path(output_dir, "mod", "model.RDS")) &
     file.exists(file.path(output_dir, "mod", "cv", "pred.RDS"))){
    if(verbose) message("Loading previously generated CV results")
    fcs$mod$cv$pred <- readRDS(file.path(
      output_dir, "mod", "cv", "pred.RDS"
    ))
    fcs$mod$model <- readRDS(file.path(output_dir, "mod", "model.RDS"))
  } else {

    if (save & !dir.exists(file.path(output_dir, "mod", "cv"))) {
      if (verbose) {
        message(paste(
          "Creating folder",
          file.path(output_dir, "mod", "cv")
        ))
      }
      dir.create(file.path(output_dir, "mod", "cv"), recursive = TRUE)
    }

    # model function should exist
    if (!own_functions) {
      if (verbose) message("Only using functions defined in diagnFlow")
      classify_method <- match.arg(
        classify_method, c(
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
      stopifnot((exists(paste0("use_", classify_method),
                        mode = "function"
      )))
    }
    if (verbose) {
      message(
        "Chosen model: ", '"',
        (classify_method), '"'
      )
    }

    # Check missiness in NA
    tmp_NA <- sapply(fcs$mod$train$clean, function(co) {
      co %>%
        is.na() %>%
        sum()
    }) != 0
    if (verbose) {
      message(
        'Columns with NA values: "',
        paste0(colnames(fcs$mod$train$clean)[which(tmp_NA)],
               collapse = '", "'
        ), '"'
      )
    }
    stopifnot(all(!tmp_NA))
    rm(tmp_NA)

    fu_warnings <- NULL
    warn_handler <- function(w) {
      fu_warnings <<- c(fu_warnings, list(w))
      invokeRestart("muffleWarning")
    }

    fcs$mod$cv$pred <-
      withCallingHandlers(
        {
          future.apply::future_mapply(function(seed, fold_no, ...) {
            # if (verbose) message("Construct k-folds")
            set.seed(seed)
            foldno <- sample(rep(seq(fold_no),
                                 length = nrow(fcs$mod$train$clean)
            ))

            # if (verbose) message("Create models")
            set.seed(seed)
            cv_model <- lapply(seq(fold_no), function(i) {
              rlang::exec(paste0("model_", classify_method),
                          X = fcs$mod$train$clean[foldno != i, ],
                          y = fcs$metadata$Condition[foldno != i],
                          verbose = verbose, ...
              )
            })

            # if (verbose) message("Apply generated models")
            cv_predict <- lapply(seq(fold_no), function(i) {
              rlang::exec(
                function(model_output, newX) {
                  cv_model[[i]]$model(model_output, newX,
                                      verbose = verbose
                  )[foldno == i]
                },
                model_output = cv_model[[i]],
                newX = fcs$mod$train$clean
              )
            })

            pred <- character()
            for (i in seq(fold_no)) {
              pred[which(foldno == i)] <- cv_predict[[i]]
            }

            return(pred)
          },
          seed = 1:cv_repeats,
          fold_no = folds,
          MoreArgs = list(
            ...
          ),
          future.seed = 453
          )
        },
        warning = warn_handler
      )

    if (save) {
      if (verbose) message("Saving output from CV")
      saveRDS(fcs$mod$cv$pred, file.path(
        output_dir, "mod", "cv",
        "pred.RDS"
      ))
    }

    # Fit same classifier over all samples

    if (length(model_parameters) == 0) {
      fcs$mod$model <- rlang::exec(paste0("model_", classify_method),
                                   X = fcs$mod$train$clean,
                                   y = fcs$metadata$Condition,
                                   verbose = verbose
      )
    } else {
      fcs$mod$model <- rlang::exec(paste0("model_", classify_method),
                                   X = fcs$mod$train$clean,
                                   y = fcs$metadata$Condition,
                                   !!!model_parameters,
                                   verbose = verbose
      )
    }
    if (save) {
      if (verbose) message("Saving classifier learned over all samples")
      saveRDS(fcs$mod$model, file.path(output_dir, "mod", "model.RDS"))
    }

    if (!is.null(fu_warnings)) {
      fu_warning_messages <-
        sapply(fu_warnings, function(wn) wn$message) %>%
        vctrs::vec_count()
      message(
        "! ", length(fu_warnings),
        " calls to ", paste0("model_", classify_method), " produced warnings !\n",
        apply(
          fu_warning_messages, 1,
          function(ro) {
            paste0(ro[["count"]], " with message: ", "\"", ro[["key"]], "\"\n")
          }
        ), "\n",
        "Please refer to fcs$warnings$", paste0("model_", classify_method), " for all original messages."
      )
      fcs$warnings[[paste0("model_", classify_method)]] <-
        c(fcs$warnings[[paste0("model_", classify_method)]], fu_warnings)
    }}

  return(fcs)
}

#' Generate test metrics for the model tested in the CV step implemented in
#' [classify()]
#'
#' @param fcs A diagnFCS object
#'
#' @return A tibble with the columns auc, aucpr, sens and spec and one row for
#'   every CV repeat
#' @export
score_cv <- function(fcs) {

  # Workaround for bug in ROCR "Number of classes is not equal to 2."
  predictions <- fcs$mod$cv$pred %>%
    as.data.frame() %>%
    as.list() %>%
    lapply(function(elem){
      ifelse(as.character(elem) == levels(fcs$metadata$Condition)[[1]], 1, 0)
    })

  labels_co <- ifelse(
    as.character(fcs$metadata$Condition) ==
      levels(fcs$metadata$Condition)[[1]], 1, 0)
  labels <- lapply(as.list(1:ncol(fcs$mod$cv$pred)),
                   function(unused) labels_co)

  # Workaround for bug in ROCR "ROCR currently supports only evaluation of
  # binary classification tasks."

  pred <- ROCR::prediction(predictions, labels)
  perf <- tibble::tibble(
    auc = ROCR::performance(pred, measure = "auc")@y.values %>%
      unlist(),
    aucpr = ROCR::performance(pred, measure = "aucpr")@y.values %>%
      unlist(),
    sens = ROCR::performance(pred, measure = "sens")@y.values %>%
      sapply(function(x) x[[2]]),
    spec = ROCR::performance(pred, measure = "spec")@y.values %>%
      sapply(function(x) x[[2]])
  )
  return(perf)
}

#' Generate a figure for the model tested in the CV step implemented in
#' [classify()]
#'
#' @param fcs A diagnFCS object
#' @param directory character(1), path to save output to, checked for existence
#' @param id folder name of output folder, generated if not existent
#'
#' @return A ggplot that is also printed to pdf
#' @export
visualize_cv <- function(fcs,
                         directory = NULL,
                         id = NULL) {
  tricky <- fcs$mod$cv$pred %>%
    apply(2, function(co) {
      ifelse(co == levels(fcs$metadata$Condition)[[2]],
           1, 0)}) %>%
    rowSums() %>%
    tibble::as_tibble() %>%
    dplyr::mutate(ground_truth = ifelse(
      fcs$metadata$Condition == levels(fcs$metadata$Condition)[[2]],
      1, 0)) %>%
    as.matrix() %>%
    vctrs::vec_count() %>%
    as.matrix() %>%
    tibble::as_tibble()
  plot_tricky <- tricky %>%
    ggplot2::ggplot() +
    ggplot2::theme_minimal() +
    ggplot2::geom_col(
      ggplot2::aes(
        x = .data$key.value /
          ncol(fcs$mod$cv$pred) * 100,
        y = .data$count,
        fill = ifelse(.data$key.ground_truth == 1,
                      levels(fcs$metadata$Condition)[[2]],
                      levels(fcs$metadata$Condition)[[1]]
        )
      )
    ) +
    ggplot2::theme(
      legend.position = "top",
      legend.title = ggplot2::element_blank()
    ) +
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

#' Visualize glmnet model
#'
#' Plot the logistic regression coefficients against the Lasso penalty
#'
#' @param fcs diagnFlow file with generated model in slot mod
#' @param restrictto restrict legend to x values, defaults to NULL
#' @param standardized Return standarized coefficients? Defaults to TRUE
#'
#' @return ggplot
#' @export
visualize_glmnet <- function(fcs, restrictto = NULL,
                             standardized = TRUE) {
  . <- "Prevent R CMD CHECK note"
  coefs <- glmnet::coef.glmnet(fcs$mod$model$object$glmnet.fit,
                               s = fcs$mod$model$object$lambda.min
  ) %>%
    as.matrix() %>%
    tibble::as_tibble(rownames = "antibody") %>%
    dplyr::filter(.data$s1 != 0, .data$antibody != "(Intercept)") %>%
    dplyr::arrange(dplyr::desc(.data$s1))

  # Subtract column-wise means from matrix
  centered <- apply(
    fcs$mod$train$clean, 1,
    function(x) x - colMeans(fcs$mod$train$clean)
  ) %>%
    t()

  # Calculate standard deviation using centered matrix
  mat_sd <- sqrt(colSums(centered^2) / dim(centered)[1])


  if (!standardized) {
    fcs$mod$plot$mat <- as.matrix(fcs$mod$model$object$glmnet.fit$beta) %>%
      apply(2, function(x) {
        x * mat_sd
      }) %>%
      as.data.frame()
    coefs <- coefs %>%
      dplyr::mutate(s1 = .data$s1 * mat_sd[.data$antibody]) %>%
      dplyr::arrange(dplyr::desc(.data$s1))
  } else {
    fcs$mod$plot$mat <- as.matrix(fcs$mod$model$object$glmnet.fit$beta) %>%
      as.data.frame()
  }


  fcs$mod$plot$mat$coef <- fcs$mod$model$object$glmnet.fit$beta@Dimnames[[1]]
  fcs$mod$plot$mat <- tidyr::pivot_longer(fcs$mod$plot$mat, -c("coef"))

  fcs$mod$plot$mat <- tibble::tibble(
    "name" = fcs$mod$plot$mat$name %>% unique(),
    "lambda" = fcs$mod$model$object$glmnet.fit$lambda
  ) %>%
    # rename() %>%
    dplyr::left_join(fcs$mod$plot$mat, ., by = "name", copy = TRUE)

  fcs$mod$plot$mat$lambda <- sapply(fcs$mod$plot$mat$lambda, as.numeric)

  ## ----color-linetype--------------------------------------------------------------------------------------

  fcs$mod$plot$colors <- colorspace::qualitative_hcl(
    n = length(unique(fcs$mod$plot$mat$coef)), palette = "Dark 2"
  )

  names(fcs$mod$plot$colors) <- unique(fcs$mod$plot$mat$coef)

  fcs$mod$plot$ltypes <- rep(1:9, 100)[seq_along(fcs$mod$plot$mat$coef)]

  names(fcs$mod$plot$ltypes) <- unique(fcs$mod$plot$mat$coef)

  #'
  ## ----ggplot2-glmnet, fig.width=15, fig.height=10---------------------------------------------------------
  figure <- list()

  if (!is.null(restrictto)) {
    coefs <-
      dplyr::slice_max(coefs, abs(.data$s1), n = restrictto) %>%
      dplyr::arrange(dplyr::desc(.data$s1))
  }

  figure$glmnet$wide <- ggplot2::ggplot(
    fcs$mod$plot$mat,
    ggplot2::aes(
      x = .data$lambda,
      y = .data$value,
      linetype = .data$coef,
      group = .data$coef,
      color = .data$coef
    )
  ) +
    ggplot2::geom_line() +
    ggplot2::geom_vline(xintercept = fcs$mod$model$object$lambda.min) +
    ggplot2::scale_x_log10() +
    ggplot2::xlab("Lambda (log)") +
    ggplot2::ylab("Coefficients") +
    ggplot2::theme_minimal() +
    ggplot2::scale_color_manual(
      values = fcs$mod$plot$colors,
      breaks = coefs %>% dplyr::pull(.data$antibody)
    ) +
    ggplot2::scale_linetype_manual(
      values = fcs$mod$plot$ltypes,
      breaks = coefs %>% dplyr::pull(.data$antibody)
    ) +
    ggplot2::theme(
      legend.title = ggplot2::element_blank(),
      legend.direction = "vertical",
      legend.position = "right"
    )
  figure$glmnet$wide
}
