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
#'
#' @return A diagnFCS object
#' @export
model <- function(fcs, directory, id, model_methods, ...,
                  cv_repeats = 100,
                  own_functions = FALSE,
                  verbose = FALSE) {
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
        "nnet"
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

  fcs$mod$cv$output <-
    future_lapply(1:cv_repeats, future.seed=453,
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
                          cv_model[[i]]$model(model_output, newX)
                        },
                        model_output = cv_model[[i]],
                        newX = fcs$mod$train$clean[foldno == i,]
                      ) # %>%
                      # as.factor()
                    })

                    if(verbose) message("Compare to ground truth")
                    cv_test <-
                      lapply(seq(10),
                             function(i){
                               if(verbose) {
                                 message("------------------")
                                 message(
                                   "cv_predict: ",
                                   utils::capture.output(utils::str(cv_predict[[i]])))
                                 message(
                                   "Ground Truth: ",
                                   utils::capture.output(
                                     utils::str(fcs$metadata$dlbclYN[foldno == i])))
                                 message("------------------")
                               }
                               cv_predict[[i]] ==
                                 fcs$metadata$dlbclYN[foldno == i]})

                    if(verbose) message("Subset misidentified samples")
                    cv_ident_false <- lapply(seq(10), function(i){
                      index <- rep(FALSE, length(fcs$metadata$dlbclYN))
                      index[foldno == i] <- !cv_test[[i]]
                      fcs$metadata[[1]][index]}) %>% unlist()

                    return(
                      list(
                        "foldno" = foldno,
                        "model" = cv_model,
                        "predict" = cv_predict,
                        "test" = cv_test,
                        "ident_false" = cv_ident_false
                      ))
                  })

  if(!dir.exists(file.path(output_dir, "mod", "cv"))){
    if(verbose) message(paste("Creating folder",
                              file.path(output_dir, "mod", "cv")))
    dir.create(file.path(output_dir, "mod", "cv"), recursive = TRUE)
  }
  if(verbose) message("Saving output from CV")
  saveRDS(fcs$mod$cv$output, file.path(output_dir, "mod", "cv",
                                       "output.RDS"))

  return(fcs)
}

#' Generate test metrics for the models tested in the CV step implemented in
#' [model()]
#'
#' @param fcs A diagnFCS object
#'
#' @return A tibble with the columns auc, aucpr, sens and spec and one row for
#'   every CV repeat
#' @export
score_cv <- function(fcs){
  pred <- ROCR::prediction(
    sapply(fcs$mod$cv$output, function(rep) unlist(rep$predict)),
    matrix(rep(fcs$metadata$dlbclYN, 100), nrow = nrow(fcs$metadata)))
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
