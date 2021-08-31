#' Kolmogorov-Smirnov-Statistic
#'
#' @param unstained Unstained Vector
#' @param stained Stained Vector
#' @return Vector of Test Metrics
#'
kolmsmir <- function(unstained, stained) {
  # z <- c(unstained, stained)
  # n.x <- length(unstained)
  # n.y <- length(stained)
  # return(
  #   max(
  #     abs(
  #       cumsum(
  #         ifelse(order(z) <= n.x,
  #                1/n.x,
  #                -1/n.y)
  #       )
  #     )
  #   )
  # )
  as.numeric(stats::ks.test(unstained, stained,
    alternative = "greater",
    exact = FALSE
  )$statistic)
}

#' Wasserstein Metric
#'
#' @param unstained Unstained Vector
#' @param stained Stained Vector
#' @return Vector of Test Metrics
#'
wasserstein <- function(unstained, stained) {
  x <- stats::ecdf(unstained)
  y <- stats::ecdf(stained)
  knots <- c(
    stats::knots(x),
    stats::knots(y)
  )
  return(sum(x(knots) - y(knots)))
}

#' Cramer-von-Mises-Statistic
#'
#' @param unstained Unstained Vector
#' @param stained Stained Vector
#' @return Vector of Test Metrics
#'
cramervmises <- function(unstained, stained) {
  x <- stats::ecdf(unstained)
  y <- stats::ecdf(stained)
  knots <- c(
    stats::knots(x),
    stats::knots(y)
  )
  return(sum(x(knots) - y(knots))^2)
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
ecdf_test <- function(unstained, stained, method = "kolmsmir") {
  stopifnot(is.numeric(unstained), is.numeric(stained))
  method <- match.arg(method, c("kolmsmir", "wasserstein", "cramervmises"))
  switch(method,
    "kolmsmir" = kolmsmir(unstained, stained),
    "wasserstein" = wasserstein(unstained, stained),
    "cramervmises" = cramervmises(unstained, stained)
  )
}
