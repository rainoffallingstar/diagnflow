.onAttach <- function(libname, pkgname) {
  packageStartupMessage(
    "diagnFlow Version 0.9, \n",
    'Please cite as specified in citation("diagnFlow")\n',
    "Contact: johannes.mammen@med.uni-heidelberg.de"
  )
}

#' diagnFlow
#'
#' Apply multi-tube flow cytometry data to classification tasks in a hyperparameter tuning setup
#'
#' @docType package
#' @name diagnFlow
#'
#' @import flowCore
#' @import methods
#' @import openCyto
#' @import ggplot2
#' @import ggcyto
#'
#' @importFrom rlang ":="
#' @importFrom rlang .data
#' @importFrom future %<-%
#' @importFrom future.apply future_apply
#' @importFrom future.apply future_lapply
#' @importFrom future.apply future_sapply
#' @importFrom future.apply future_mapply
#' @importFrom stats predict
NULL


#' Pipe operator
#'
#' See \code{magrittr::\link[magrittr:pipe]{\%>\%}} for details.
#'
#' @name %>%
#' @rdname pipe
#' @keywords internal
#' @export
#' @importFrom magrittr %>%
#' @usage lhs \%>\% rhs
#' @param lhs A value or the magrittr placeholder.
#' @param rhs A function call using the magrittr semantics.
#' @return The result of calling `rhs(lhs)`.
#'
#'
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
