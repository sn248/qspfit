# qsp_problem: the structured container that holds everything needed to fit.
#
# A problem bundles the model, the observed data (canonical long form), the
# per-experiment conditions, the observables, and the parameter spec (start,
# bounds, scale, and which quantities are estimated). It is the one in-memory
# format that hand-built problems, read_nonmem(), read_petab() and the website
# all converge on: build a validated qsp_problem once, then
# `qsp_fit(problem, method = ...)`.
#
# All the cross-consistency checks that used to run inside qsp_fit() --
# prepare_data(), resolve_observables(), prepare_conditions(), param_spec() --
# run here, in the constructor, so a problem is well-formed however it was
# built, and qsp_fit() does not re-validate.

#' A structured parameter-estimation problem
#'
#' `qsp_problem()` bundles a model, observed data, experimental conditions,
#' observables and the parameter spec (start values, bounds, scale) into one
#' validated object. It is the input `qsp_fit()` fits:
#'
#' ```r
#' prob <- qsp_problem(model, data, start = c(k = 1), observables = ...)
#' fit  <- qsp_fit(prob, method = "cmaes")
#' ```
#'
#' Building a problem runs every consistency check up front (the data names
#' resolve to model quantities or observables, observable parameters have
#' start values, conditions name real experiments and model quantities, bounds
#' bracket the starts), so an invalid problem cannot reach the optimizer. The
#' arguments mirror [qsp_fit()]'s model-building arguments.
#'
#' @param model A [qsp_model].
#' @param data Observed data, in long or wide form; see [qsp_fit()].
#' @param start A named numeric vector of start values, or a character vector
#'   of model parameter/state names to start from their model values.
#' @param lower,upper Optional bounds; see [qsp_fit()].
#' @param scale Per-parameter optimisation scale, `"log"` (default) or
#'   `"linear"`.
#' @param error The residual model when no observable carries a noise model,
#'   one of `"ls"`, `"log"`, `"relative"`, or a function; see [qsp_fit()].
#' @param observables A named list of [qsp_observable()]s, named by the `name`
#'   they predict in `data`.
#' @param conditions A list named by experiment; see [qsp_fit()].
#' @param t0 Time of the initial state.
#' @param sim Extra arguments for [qsp_simulate()].
#'
#' @return A `qsp_problem` object (an S7 object).
#'
#' @examples
#' sbml <- system.file("examples", "sbmlsimple.xml", package = "r2sbml")
#' model <- qsp_model(sbml)
#' truth <- c(veq_kon = 1e6, vcat_kcat = 0.1)
#' times <- seq(0, 50, by = 5)
#' obs <- data.frame(time = times, P = qsp_simulate(model, times, values = truth)$P)
#' prob <- qsp_problem(model, obs, start = c(veq_kon = 3e5, vcat_kcat = 0.3))
#' prob
#' @seealso [qsp_fit()], [qsp_observable()]
#' @export
qsp_problem <- S7::new_class(
  "qsp_problem",
  package = "qspfit",
  properties = list(
    model       = S7::class_any,
    data        = S7::class_data.frame,
    conditions  = S7::class_list,
    observables = S7::class_list,
    spec        = S7::class_data.frame,
    obs_pars    = S7::class_character,
    error       = S7::class_any,
    t0          = S7::class_numeric,
    sim         = S7::class_list
  ),
  constructor = function(model, data, start, lower = NULL, upper = NULL,
                         scale = "log", error = c("ls", "log", "relative"),
                         observables = list(), conditions = NULL, t0 = 0,
                         sim = list()) {
    check_model(model)
    if (!is.function(error)) error <- match.arg(error)
    data <- prepare_data(data, model, names(observables))
    observables <- resolve_observables(observables, data, model)
    obs_pars <- observable_param_names(observables, model)
    conditions <- prepare_conditions(conditions, data, model)
    if (any(data$time < t0)) {
      stop("Observations before `t0` = ", t0, ".", call. = FALSE)
    }
    spec <- param_spec(model, start, lower, upper, scale, extra = obs_pars)
    S7::new_object(S7::S7_object(), model = model, data = data,
                   conditions = conditions, observables = observables,
                   spec = spec, obs_pars = obs_pars, error = error,
                   t0 = as.numeric(t0), sim = sim)
  },
  validator = function(self) {
    req <- c("experiment", "time", "name", "value", "weight")
    if (!all(req %in% names(self@data))) {
      return(paste0("`data` must have columns ",
                    paste(req, collapse = ", "), "."))
    }
    data_names <- unique(self@data$name)
    if (!all(data_names %in% names(self@observables))) {
      return("every observed `name` must have an observable.")
    }
    if (!all(self@obs_pars %in% self@spec$name)) {
      return("every observable parameter must be in the parameter spec.")
    }
    if (!is.character(self@error) && !is.function(self@error)) {
      return("`error` must be a string or a function.")
    }
    NULL
  }
)

S7::method(print, qsp_problem) <- function(x, ...) {
  d <- x@data
  experiments <- unique(d$experiment)
  obs_names <- unique(d$name)
  est <- x@spec$name
  n_model <- length(setdiff(est, x@obs_pars))
  cat("<qsp_problem>\n")
  cat("  data:        ", nrow(d), " observations of ", length(obs_names),
      " quantity(ies) over ", length(experiments), " experiment(s)\n", sep = "")
  cat("  observables: ", paste(obs_names, collapse = ", "), "\n", sep = "")
  cat("  estimated:   ", n_model, " model + ", length(x@obs_pars),
      " observable parameter(s)\n", sep = "")
  cat("  parameters:  ", paste(est, collapse = ", "), "\n", sep = "")
  resid <- if (is.function(x@error)) "custom" else {
    if (any(vapply(x@observables, function(o) !is.null(o@noise), logical(1))))
      "-2 log-likelihood (noise models)" else x@error
  }
  cat("  residual:    ", resid, "\n", sep = "")
  invisible(x)
}
