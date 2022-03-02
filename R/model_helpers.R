#' Wrapper for modelling functions
#'
#' Wraps function like [glmnet::cv.glmnet()] to provide generic access in a
#' hyperparameter tuning setup
#'
#' @param X Matrix
#' @param y Numeric Vector, 0 or 1
#' @param ... Passed to wrapped function
#' @param verbose logical(1), Should the function output progress messages
#'
#' @return \describe{A named list:
#' \item{model}{predictive model that predicts y' from the output of the wrapped function and X'}
#' \item{object}{output of the wrapped function, e.g. object of class [cv.glmnet]}}
#'
#' @name model_
NULL
#> NULL
#' @describeIn model_ A wrapper for [glmnet::cv.glmnet()]
#'
#' @param family Passed to [glmnet::cv.glmnet()]
#' @param alpha Passed to [glmnet::cv.glmnet()]
#' @param standardize Passed to [glmnet::cv.glmnet()]
#' @param type.measure Passed to [glmnet::cv.glmnet()]
#' @param nfolds Passed to [glmnet::cv.glmnet()]
#'
#' @export
model_glmnet <- function(X, y,
                         family = "binomial", alpha = 1,
                         standardize = TRUE,
                         type.measure = "class", nfolds = 10,
                         ..., verbose = FALSE){
  if(verbose) message("Fit glmnet model")
  mod <- glmnet::cv.glmnet(as.matrix(X), as.factor(y),
                           family = family, alpha = alpha,
                           standardize = standardize,
                           type.measure = type.measure, nfolds = nfolds,
                           ...)
  cutoff <- predict(mod,
                    newx = as.matrix(X), s = "lambda.min",
                    type = "response") %>%
    as.numeric() %>%
    optimize_cutoff(as.factor(y))
  return(list(model =
                function(model_output, newX, s = "lambda.min"){
                  prob <- predict(model_output$object,
                                  newx = as.matrix(newX), s = s,
                                  type = "response") %>%
                    as.numeric()
                  ifelse(prob >= model_output$cutoff, 1, 0) %>%
                    return()
                },
              object = mod,
              cutoff = cutoff
  ))
}
#' @param scale Passed to [e1071::svm()]
#' @param type Passed to [e1071::svm()]
#' @param kernel Passed to [e1071::svm()]
#' @param cost Passed to [e1071::svm()], to be tuned
#' @param gamma Passed to [e1071::svm()], to be tuned
#'
#' @describeIn model_ A wrapper for [e1071::svm()]
#' @export
model_e1071 <- function(X, y, scale = TRUE,
                        type = "C-classification",
                        kernel = "radial", cost = 100,
                        gamma = 1, ...){
  mod <- e1071::svm(X, y, scale = scale,
                    type = type, kernel = kernel,
                    cost = cost, gamma = gamma,
                    ...)
  return(list(model =
                function(model_output, newX){
                  predict(model_output$object,
                          newdata = newX) %>%
                    as.character() %>%
                    as.numeric() %>%
                    unname()},
              object = mod))
}
#' @param size Passed to [nnet::nnet()], to be tuned
#' @param softmax Passed to [nnet::nnet()]
#' @param maxit Passed to [nnet::nnet()]
#'
#' @describeIn model_ A wrapper for [nnet::nnet()]
#' @export
model_nnet <- function(X, y, size = 100, softmax = TRUE, maxit = 10000, ...){
  # TODO: Instead use keras and model pre-trained with flow cytometry data
  # (e.g. https://doi.org/10.1073/pnas.2003026117)
  mod <- nnet::nnet(X, nnet::class.ind(y),
                    size = size,
                    softmax = softmax,
                    maxit = maxit, ...)
  return(list(model = function(model_output, newX){
    predict(model_output$object, newX, type = "class") %>%
      as.numeric() %>%
      unname()
  },
  object = mod))
  # if(net)
}


#'Find the optimal cutoff for a model with a continous output using an
#'equivalent of the Youden Index
#'
#'To be implemented, e.g. for model_glmnet, controlled by a parameter to
#'model_glmnet of the form optimize_cutoff = TRUE
#'
#'@param mod_output Output of model for training data
#'@param y Training Ground Truth
#'
#'@return A numeric vector of length 1 between 0 and 1
#'@export
optimize_cutoff <- function(mod_output, y){
  roc <- ROCR::performance(
    ROCR::prediction(mod_output, y),
    "sens", x.measure = "spec")

  cutoff <- roc@alpha.values[[1]][
    which.max(roc@x.values[[1]] +
                roc@y.values[[1]])]
  return(cutoff)
}
