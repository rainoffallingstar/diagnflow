#' Wrapper function to run the diagnFlow pipeline
#'
#' @param fcs diagnFlow object
#' @param qc_method Preprocessing methods, passed to `preprocess()`
#' @param gating_method Gating method, passed to `gate()`
#' @param use_methods Feature Extraction method, passed to `generate_mat()`
#' @param classify_method Binary Classification Method, passed to `model()`
#'
#' @return A diagnFlow with all analysis steps saved in their respondent slots
#' @export
run_diagnFlow <- function(fcs, qc_method, gating_method, use_methods, classify_method){
  message("not implemented yet")
}
