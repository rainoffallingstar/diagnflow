#' Kolmogorov-Smirnov-Statistic
#'
#' @param unstained Unstained Vector
#' @param stained Stained Vector
#' @return Vector of Test Metrics
#'
kolmsmir <- function(unstained, stained){
  # We're not using stats::ks.test because we want to allow vectors of differing
  # lengths
  x <- stats::ecdf(unstained)
  y <- stats::ecdf(stained)
  knots.y <- stats::knots(y)
  return(
    max(abs(
      x(knots.y) - y(knots.y)
    ))
  )
}

#' Wasserstein Metric
#'
#' @param unstained Unstained Vector
#' @param stained Stained Vector
#' @return Vector of Test Metrics
#'
wasserstein <- function(unstained, stained){
  x <- stats::ecdf(unstained)
  y <- stats::ecdf(stained)
  knots.y <- stats::knots(y)
  return(sum(x(knots.y) - y(knots.y)))
}

#' Cramer-von-Mises-Statistic
#'
#' @param unstained Unstained Vector
#' @param stained Stained Vector
#' @return Vector of Test Metrics
#'
cramervmises <- function(unstained, stained){
  x <- stats::ecdf(unstained)
  y <- stats::ecdf(stained)
  knots.y <- stats::knots(y)
  return(sum(x(knots.y) - y(knots.y))^2)
}

#' Wrapper for the available test functions
#'
#' @param unstained Unstained Vector
#' @param stained Stained Vector
#' @param method Choice of Kolmogorov-Smirnov-Statistic, Wasserstein Metric, Cramer-von-Mises-Statistic
#'
#' @return Vector of Test Metrics
#' @export
#'
ecdf_test <- function(unstained, stained, method = "kolmsmir"){
  switch(method,
         "kolmsmir" = kolmsmir(unstained, stained),
         "wasserstein" = wasserstein(unstained, stained),
         "cramervmises" = cramervmises(unstained, stained),
         rlang::abort(paste("Method", method, "not known")))
}
