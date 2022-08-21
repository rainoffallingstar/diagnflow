.onAttach <- function(libname, pkgname) {
  packageStartupMessage(
    "diagnFlow Version 1.0 \n",
    'Please cite as specified in citation("diagnFlow")\n',
    "Feel free to reach out: johannes.mammen@med.uni-heidelberg.de"
  )
}

#' diagnFlow
#'
#' Apply multi-tube flow cytometry data to classification tasks in a hyperparameter tuning setup
#'
#' @docType package
#' @name diagnFlow
#'
#' @importFrom data.table ".__T__[:base"
#' @importFrom ggcyto "%+%"
#' @import patchwork
#' @importFrom rlang ":="
#' @importFrom rlang ".data"
#' @importFrom magrittr %>%
#' @importFrom methods as new
NULL

#' Examplary hyperparameter grid evaluating the use of binning as the feature
#' extraction step
#'
#' @format A data frame with 24 rows and 18 variables containing the
#' parameters passed to [preprocess()], [generate_mat()] and [model()]
#' generated using [expand.grid()]
"binning_grid"

#' Lookup Table for markers and channels in our dataset
#'
#' @format A data frame
"lookup_matrix"
