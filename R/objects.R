#' Create diagnFCS object for downstream use
#' Low level constructor
#' @param data  List of uniform flowSets constituting different sample aliquots ("tubes")
#' @details
#' I'm unsure if the explicit inheritance of class `list` is really necessary,
#' as `list` should already be part of the implicit class (see result of
#' [base::typeof()]). But playing around with [sloop::s3_dispatch()] this didn't
#' seem to hold true, maybe because I tested it using internal generics.
#' @return S3 Object of Class diagnFCS
#'
new_diagnFCS <- function(data = list()) {
  stopifnot(is.list(data))
  structure(list("data" = data), class = "diagnFCS")
}

#' Exposed function to create diagnFCS objects
#'
#' @param data  List of uniform flowSets constituting different sample aliquots ("tubes")
#'
#' @return S3 Object of Class diagnFCS
#' @export
#'
diagnFCS <- function(data) {
  # ToDo: Better value handling and error messages here.
  new_diagnFCS(data) %>%
    validate_diagnFCS()
}

#' Validate diagnFCS objects
#'
#' @param objec  List of uniform flowSets constituting different sample aliquots ("tubes")
#'
#' @return S3 Object of Class diagnFlow
#'
validate_diagnFCS <- function(objec) {
  if (!all(class(objec) == "diagnFCS")) stop("Object not of class diagnFCS")
  if (!is.list(objec)) stop("Object is not a list")
  if (!"data" %in% names(objec)) stop('No slot called "data"')
  if (!all(sapply(objec$data, function(clas) class(clas) == "flowSet"))) {
    stop("Non-flowSet elements in data slot")
  }
  # Fails if tubes not homogenous:
  lookupmatrix <- create_lookup_matrix(objec$data)
  # ToDo: check if fluorphores in lookup_matrix correspond to names(ff)
  invisible(objec)
}

#' Print function for diagnFCS object
#'
#' @param fcs diagnFCS object
#'
#' @return Character Vector
#' @method print diagnFCS
#' @export
print.diagnFCS <- function(fcs, ...){
  attri <- attributes(fcs)
  message("diagnFCS object with ",
          ifelse(length(attri$name == 1), "slot ", "slots "),
          '"',
          paste0(attri$name, collapse = '", "'),
          '"')
  invisible(fcs)
}


