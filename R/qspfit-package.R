#' qspfit: Fit QSP Models with Gradient-Free Optimizers
#'
#' Load a model from SBML with [qsp_model()] (converted by 'r2sbml'),
#' simulate it with [qsp_simulate()] and estimate its parameters from
#' observed data with [qsp_fit()].
#'
#' @keywords internal
#' @useDynLib qspfit, .registration = TRUE
#' @importFrom Rcpp evalCpp
"_PACKAGE"
