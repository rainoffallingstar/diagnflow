.onAttach <- function(libname, pkgname) {
  packageStartupMessage(
    "Welcome to diagnFlow Version 1.0! Get started with ?diagnFlow\n",
    'Cite as specified in citation("diagnFlow") if possible\n',
    "Feel free to contact me if you encounter any issues"
  )
}

#' diagnFlow
#'
#' Train Machine Learning classifiers on clinical multi-tube flow cytometry data.
#'
#' @docType package
#' @name diagnFlow
#'
#' @details
#' The recommended approach is to use the provided wrapper function after constructing your object:
#' \enumerate{
#' \item Construct your `diagnFCS` object using the constructor [diagnFCS()]
#' \item Run the pipeline using [run_diagnFlow()]
#'}
#'
#' Alternatively you can directly use the also exposed wrapped functions:
#' \enumerate{
#' \item Construct your `diagnFCS` object using the constructor [diagnFCS()]
#' \item Run [preprocess()]
#' \item Run [gate()]
#' \item Run [generate_mat()]
#' \item Run [transform_mat()]
#' \item Run [classify()]
#' }
#'
#' Feel free to reach out: johannes.mammen at med.uni-heidelberg.de
#'
#' @importFrom ggcyto "%+%"
#' @import patchwork
#' @import flowCore
#' @importFrom rlang ":="
#' @importFrom rlang ".data"
#' @importFrom magrittr %>%
#' @importFrom methods as new
NULL

#' Lookup Table for markers and channels in our dataset
#'
#' @format A data frame
"lookup_matrix"
