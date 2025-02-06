.onAttach <- function(libname, pkgname) {
  packageStartupMessage(
    "Welcome to diagnFlow! Get started with ?diagnFlow\n",
    'Cite as specified in citation("diagnFlow") if possible\n',
    "Feel free to contact me if you encounter any issues\n",
    "Consider using library(future.apply)\n",
    "e.g. with plan('multicore', workers = length(fcs$data))"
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
#' \item Optional: Run [preprocess()]
#' \item Optional: Run [cluster()] or provide a custom gating function (for requirements see example function [gate_LNdata()])
#' \item Run [generate_mat()]
#' \item Run [transform_mat()]
#' \item Run [classify()]
#' }
#'
#' Feel free to reach out: johannes.mammen at med.uni-heidelberg.de
#'
#' @import flowCore
#' @importFrom rlang ":="
#' @importFrom ggcyto "%+%"
#' @importFrom rlang ".data"
#' @importFrom magrittr %>%
#' @importFrom methods as new
NULL

