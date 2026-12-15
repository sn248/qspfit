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
#' @param fixed Optional named numeric vector of parameters held fixed (not
#'   estimated) at the given values: model parameters/states or observable
#'   parameters. A name cannot be both in `start` and in `fixed`. Edit a built
#'   problem with [fix_parameters()] / [free_parameters()] / [set_bounds()].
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
    fixed       = S7::class_numeric,
    error       = S7::class_any,
    t0          = S7::class_numeric,
    sim         = S7::class_list
  ),
  constructor = function(model, data, start, lower = NULL, upper = NULL,
                         scale = "log", error = c("ls", "log", "relative"),
                         observables = list(), conditions = NULL, fixed = NULL,
                         t0 = 0, sim = list()) {
    check_model(model)
    if (!is.function(error)) error <- match.arg(error)
    data <- prepare_data(data, model, names(observables))
    observables <- resolve_observables(observables, data, model)
    obs_pars <- observable_param_names(observables, model)
    conditions <- prepare_conditions(conditions, data, model)
    if (any(data$time < t0)) {
      stop("Observations before `t0` = ", t0, ".", call. = FALSE)
    }
    fixed <- check_fixed(fixed, model, obs_pars)
    # Fixed observable parameters are not estimated, so they are not part of
    # the parameter spec; only the estimated observable parameters are.
    est_obs <- setdiff(obs_pars, names(fixed))
    spec <- param_spec(model, start, lower, upper, scale, extra = est_obs)
    both <- intersect(spec$name, names(fixed))
    if (length(both)) {
      stop("Parameter(s) cannot be both estimated and fixed: ",
           paste(both, collapse = ", "), call. = FALSE)
    }
    S7::new_object(S7::S7_object(), model = model, data = data,
                   conditions = conditions, observables = observables,
                   spec = spec, obs_pars = obs_pars, fixed = fixed,
                   error = error, t0 = as.numeric(t0), sim = sim)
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
    if (!all(self@obs_pars %in% c(self@spec$name, names(self@fixed)))) {
      return("every observable parameter must be estimated or fixed.")
    }
    both <- intersect(self@spec$name, names(self@fixed))
    if (length(both)) {
      return(paste0("parameter(s) both estimated and fixed: ",
                    paste(both, collapse = ", "), "."))
    }
    if (!is.character(self@error) && !is.function(self@error)) {
      return("`error` must be a string or a function.")
    }
    NULL
  }
)

# Validate a `fixed` argument: a named numeric vector whose names are model
# quantities or observable parameters. Returns the numeric(0) default for NULL.
check_fixed <- function(fixed, model, obs_pars) {
  if (is.null(fixed) || length(fixed) == 0L) return(numeric(0))
  if (!is.numeric(fixed) || is.null(names(fixed)) || any(names(fixed) == "")) {
    stop("`fixed` must be a named numeric vector.", call. = FALSE)
  }
  if (anyDuplicated(names(fixed))) {
    stop("`fixed` has duplicated names.", call. = FALSE)
  }
  if (any(!is.finite(fixed))) {
    stop("`fixed` values must be finite.", call. = FALSE)
  }
  # Observable-parameter names are valid by construction; model-quantity names
  # are validated (and rejected if unknown) by apply_values().
  model_fixed <- fixed[setdiff(names(fixed), obs_pars)]
  if (length(model_fixed)) apply_values(model, model_fixed)
  fixed
}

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
  n_obs_par <- length(intersect(est, x@obs_pars))
  cat("  estimated:   ", n_model, " model + ", n_obs_par,
      " observable parameter(s)\n", sep = "")
  cat("  parameters:  ", paste(est, collapse = ", "), "\n", sep = "")
  if (length(x@fixed)) {
    cat("  fixed:       ",
        paste(sprintf("%s = %s", names(x@fixed), format(x@fixed, digits = 4)),
              collapse = ", "), "\n", sep = "")
  }
  resid <- if (is.function(x@error)) "custom" else {
    if (any(vapply(x@observables, function(o) !is.null(o@noise), logical(1))))
      "-2 log-likelihood (noise models)" else x@error
  }
  cat("  residual:    ", resid, "\n", sep = "")
  invisible(x)
}

# ---------------------------------------------------------------------------
# Editing a problem: small helpers that revalidate, so an edited problem is
# still well-formed. Each returns a new qsp_problem (the input is unchanged).

# The parameter spec's start/bounds/scale as named numeric/character vectors.
spec_vectors <- function(spec) {
  list(start = stats::setNames(spec$start, spec$name),
       lower = stats::setNames(spec$lower, spec$name),
       upper = stats::setNames(spec$upper, spec$name),
       scale = stats::setNames(spec$scale, spec$name))
}

# Rebuild a problem with new named start/bounds/scale and a `fixed` vector.
# S7's new_object() may run only inside the constructor, so this goes through
# the public qsp_problem() constructor, which revalidates everything; the
# already-prepared data, conditions and observables pass through idempotently.
rebuild_problem <- function(problem, start, lower, upper, scale,
                            fixed = problem@fixed) {
  qsp_problem(model = problem@model, data = problem@data, start = start,
              lower = lower, upper = upper, scale = scale,
              error = problem@error, observables = problem@observables,
              conditions = problem@conditions, fixed = fixed,
              t0 = problem@t0, sim = problem@sim)
}

#' Edit a problem's parameter bounds
#'
#' @param problem A [qsp_problem()].
#' @param lower,upper Named numeric vectors of new bounds for a subset of the
#'   estimated parameters. The new bounds must still bracket the start values.
#' @return A new `qsp_problem` with the bounds replaced.
#' @seealso [fix_parameters()], [free_parameters()]
#' @examples
#' sbml <- system.file("examples", "sbmlsimple.xml", package = "r2sbml")
#' model <- qsp_model(sbml)
#' times <- seq(0, 50, by = 5)
#' truth <- c(veq_kon = 1e6, vcat_kcat = 0.1)
#' obs <- data.frame(time = times, P = qsp_simulate(model, times, values = truth)$P)
#' prob <- qsp_problem(model, obs, start = c(veq_kon = 3e5, vcat_kcat = 0.3))
#' set_bounds(prob, lower = c(veq_kon = 1e4), upper = c(veq_kon = 1e8))
#' @export
set_bounds <- function(problem, lower = NULL, upper = NULL) {
  stopifnot(S7::S7_inherits(problem, qsp_problem))
  v <- spec_vectors(problem@spec)
  for (b in list(list("lower", lower), list("upper", upper))) {
    val <- b[[2L]]
    if (is.null(val)) next
    if (is.null(names(val)) || any(names(val) == "")) {
      stop("`", b[[1L]], "` must be a named numeric vector.", call. = FALSE)
    }
    unknown <- setdiff(names(val), problem@spec$name)
    if (length(unknown)) {
      stop("Not an estimated parameter: ", paste(unknown, collapse = ", "),
           call. = FALSE)
    }
    v[[b[[1L]]]][names(val)] <- val
  }
  rebuild_problem(problem, v$start, v$lower, v$upper, v$scale)
}

#' Fix parameters at a value, removing them from estimation
#'
#' @param problem A [qsp_problem()].
#' @param values Either a named numeric vector giving the values to fix at, or
#'   a character vector of parameter names to fix at their current start
#'   values. Every name must currently be estimated.
#' @return A new `qsp_problem` with those parameters fixed. At least one
#'   parameter must remain estimated.
#' @seealso [free_parameters()], [set_bounds()]
#' @examples
#' sbml <- system.file("examples", "sbmlsimple.xml", package = "r2sbml")
#' model <- qsp_model(sbml)
#' times <- seq(0, 50, by = 5)
#' truth <- c(veq_kon = 1e6, vcat_kcat = 0.1)
#' obs <- data.frame(time = times, P = qsp_simulate(model, times, values = truth)$P)
#' prob <- qsp_problem(model, obs, start = c(veq_kon = 3e5, vcat_kcat = 0.3))
#' fix_parameters(prob, c(vcat_kcat = 0.1))
#' # or fix at the current start value
#' fix_parameters(prob, "vcat_kcat")
#' @export
fix_parameters <- function(problem, values) {
  stopifnot(S7::S7_inherits(problem, qsp_problem))
  spec <- problem@spec
  if (is.character(values)) {
    unknown <- setdiff(values, spec$name)
    if (length(unknown)) {
      stop("Not an estimated parameter: ", paste(unknown, collapse = ", "),
           call. = FALSE)
    }
    values <- stats::setNames(spec$start[match(values, spec$name)], values)
  }
  if (!is.numeric(values) || is.null(names(values)) || any(names(values) == "")) {
    stop("`values` must be a named numeric vector or a character vector of ",
         "parameter names.", call. = FALSE)
  }
  unknown <- setdiff(names(values), spec$name)
  if (length(unknown)) {
    stop("Not an estimated parameter: ", paste(unknown, collapse = ", "),
         call. = FALSE)
  }
  keep <- !spec$name %in% names(values)
  if (!any(keep)) {
    stop("Cannot fix every parameter; at least one must remain estimated.",
         call. = FALSE)
  }
  v <- spec_vectors(spec[keep, , drop = FALSE])
  new_fixed <- c(problem@fixed, values)
  rebuild_problem(problem, v$start, v$lower, v$upper, v$scale, fixed = new_fixed)
}

#' Free fixed parameters back into estimation
#'
#' @param problem A [qsp_problem()].
#' @param names Character vector of currently fixed parameters to estimate
#'   again, starting from their fixed values.
#' @param lower,upper,scale Optional named vectors of bounds and scale for the
#'   freed parameters; the usual defaults apply otherwise (see [qsp_fit()]).
#' @return A new `qsp_problem` with those parameters estimated.
#' @seealso [fix_parameters()], [set_bounds()]
#' @examples
#' sbml <- system.file("examples", "sbmlsimple.xml", package = "r2sbml")
#' model <- qsp_model(sbml)
#' times <- seq(0, 50, by = 5)
#' truth <- c(veq_kon = 1e6, vcat_kcat = 0.1)
#' obs <- data.frame(time = times, P = qsp_simulate(model, times, values = truth)$P)
#' prob <- qsp_problem(model, obs, start = c(veq_kon = 3e5, vcat_kcat = 0.3))
#' fixed <- fix_parameters(prob, c(vcat_kcat = 0.1))
#' free_parameters(fixed, "vcat_kcat")
#' @export
free_parameters <- function(problem, names, lower = NULL, upper = NULL,
                            scale = NULL) {
  stopifnot(S7::S7_inherits(problem, qsp_problem))
  fixed <- problem@fixed
  unknown <- setdiff(names, names(fixed))
  if (length(unknown)) {
    stop("Not a fixed parameter: ", paste(unknown, collapse = ", "),
         call. = FALSE)
  }
  v <- spec_vectors(problem@spec)
  add <- fixed[names]
  start <- c(v$start, add)
  lo <- c(v$lower, stats::setNames(rep(NA_real_, length(add)), names(add)))
  up <- c(v$upper, stats::setNames(rep(NA_real_, length(add)), names(add)))
  sc <- c(v$scale, stats::setNames(rep(NA_character_, length(add)), names(add)))
  if (!is.null(lower)) lo[names(lower)] <- lower
  if (!is.null(upper)) up[names(upper)] <- upper
  if (!is.null(scale)) sc[names(scale)] <- scale
  # param_spec() fills any remaining NA bounds/scale with its defaults.
  rebuild_problem(problem, start, lo, up, sc,
                  fixed = fixed[setdiff(names(fixed), names)])
}
