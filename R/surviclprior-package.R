#' surviclprior: the synthetic survival-data prior of SurvICL
#'
#' An independent implementation of the data prior described in Alberge et
#' al. (arXiv:2610.22242); not affiliated with the SurvICL authors.
#' Main entry point: [SurvICLPrior]. Create a prior, call
#' `$sample_datasets()`, and use the `train` and `test` lists of data frames
#' of the returned [SurvICLDatasets] object.
#'
#' @keywords internal
#' @importFrom stats runif rnorm rt rexp sd quantile median approx predict
#' @importFrom utils head tail
#' @importFrom R6 R6Class
#' @importFrom graphics plot abline axis mtext lines segments text rect layout par plot.new plot.window
#' @importFrom grDevices colorRampPalette png pdf dev.off
"_PACKAGE"
