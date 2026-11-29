# Observables: the mapping from model output to an observed quantity.
#
# An observable is a one-sided formula over the model's states and outputs
# (and, optionally, extra "observable parameters" that are estimated like
# model parameters), a per-observable transform, and an optional noise
# model. It decouples a measurement's `name` from a model internal: the
# datum "total bound" can be fitted to `~ ES + EP`, or an assay with an
# unknown gain to `~ scale * P + offset`, without either name existing in
# the model. This is the structured output-to-observation layer that the
# fitting, sensitivity and website work all build on.

reserved_observable_names <- "pred" # the prediction, usable in noise models

#' Define an observable linking model output to observed data
#'
#' An observable maps the model's simulated states and outputs to a quantity
#' that was measured. It is passed to [qsp_fit()] as a named list, e.g.
#' `observables = list(total = qsp_observable(~ ES + P))`, where the name
#' (`total`) is the `name` used in the `data`.
#'
#' @param formula A one-sided formula over the model's states and outputs,
#'   and optionally extra observable parameters (e.g. `~ scale * P + offset`).
#'   Observable parameters not present in the model are estimated like model
#'   parameters. Arithmetic and the usual math functions (`exp`, `log`,
#'   `sqrt`, ...) are allowed.
#' @param transform Scale on which the residual is formed, one of `"lin"`
#'   (default), `"log"` or `"log10"`; applied to both the observation and the
#'   prediction. This generalises [qsp_fit()]'s global `error = "log"`.
#' @param noise Optional noise model giving the measurement standard
#'   deviation: a non-negative number (constant), or a one-sided formula in
#'   which `pred` is the prediction and any other name is a number or a
#'   parameter to estimate, e.g. `~ sigma` (constant), `~ sigma * pred`
#'   (proportional) or `~ sqrt(a^2 + (b * pred)^2)` (combined). `NULL`
#'   (default) means no explicit noise model, so the observation's `weight`
#'   is used, as in current [qsp_fit()] calls.
#'
#' @return A `qsp_observable` object (an S7 object).
#'
#' @examples
#' qsp_observable(~ ES + P)
#' qsp_observable(~ scale_P * P, transform = "log")
#' qsp_observable(~ P, noise = ~ sqrt(a^2 + (b * pred)^2))
#' @export
qsp_observable <- S7::new_class(
  "qsp_observable",
  package = "qspfit",
  properties = list(
    formula   = S7::class_any,
    transform = S7::new_property(S7::class_character, default = "lin"),
    noise     = S7::class_any
  ),
  validator = function(self) {
    if (!inherits(self@formula, "formula") || length(self@formula) != 2L) {
      return("`formula` must be a one-sided formula, e.g. ~ ES + P.")
    }
    if (length(self@transform) != 1L ||
        !self@transform %in% c("lin", "log", "log10")) {
      return('`transform` must be "lin", "log" or "log10".')
    }
    n <- self@noise
    ok_num <- is.numeric(n) && length(n) == 1L && is.finite(n) && n >= 0
    ok_formula <- inherits(n, "formula") && length(n) == 2L
    if (!is.null(n) && !ok_num && !ok_formula) {
      return(paste0("`noise` must be NULL, a single non-negative number, ",
                    "or a one-sided formula."))
    }
    NULL
  }
)

# A plain state or output observed directly: the default when a data `name`
# has no observable of its own, so existing qsp_fit() calls are unchanged.
identity_observable <- function(name) {
  qsp_observable(stats::reformulate(termlabels = name))
}

# All variable names appearing in the observable (formula and noise model),
# excluding the reserved `pred`.
observable_vars <- function(obs) {
  v <- all.vars(obs@formula)
  if (inherits(obs@noise, "formula")) v <- union(v, all.vars(obs@noise))
  setdiff(v, reserved_observable_names)
}

# The observable's own parameters: names it uses that are not model
# quantities (states, outputs, parameters, constants). These are estimated
# alongside the model parameters and removed before qsp_simulate().
observable_parameters <- function(obs, model_vars) {
  setdiff(observable_vars(obs), model_vars)
}

# Evaluate the observable's prediction. `data` is a named list or data frame
# supplying each model quantity used by the formula (scalar or length n);
# `pars` is a named numeric vector of observable-parameter values. Returns a
# numeric vector (the prediction, on the natural scale; the transform is
# applied by the residual, to both observation and prediction).
eval_observable <- function(obs, data, pars = numeric(0)) {
  env <- list2env(as.list(pars), parent = baseenv())
  as.numeric(eval(obs@formula[[2L]], envir = as.list(data), enclos = env))
}

# The measurement standard deviation under the observable's noise model, or
# NULL when there is none. `pred` is the prediction vector; `pars` supplies
# any noise parameters.
eval_noise <- function(obs, pred, pars = numeric(0)) {
  n <- obs@noise
  if (is.null(n)) return(NULL)
  if (is.numeric(n)) return(rep(as.numeric(n), length(pred)))
  env <- list2env(c(as.list(pars), list(pred = pred)), parent = baseenv())
  as.numeric(eval(n[[2L]], envir = env))
}

# Apply an observable transform to a numeric vector.
apply_transform <- function(x, transform) {
  switch(transform,
    lin = x,
    log = log(x),
    log10 = log10(x),
    stop("Unknown transform: ", transform, call. = FALSE))
}

# Resolve the user's `observables` into one observable per observed name:
# the supplied observable, or an identity observable for names without one.
# Validates the list and guards the not-yet-wired features.
resolve_observables <- function(observables, data, model) {
  if (is.null(observables)) observables <- list()
  if (!is.list(observables) ||
      (length(observables) && is.null(names(observables)))) {
    stop("`observables` must be a named list of qsp_observable objects.",
         call. = FALSE)
  }
  bad <- !vapply(observables, function(o) S7::S7_inherits(o, qsp_observable),
                 logical(1))
  if (any(bad)) {
    stop("`observables` must all be qsp_observable objects (see ",
         "qsp_observable()); not: ",
         paste(names(observables)[bad], collapse = ", "), call. = FALSE)
  }
  data_names <- unique(data$name)
  unknown <- setdiff(names(observables), data_names)
  if (length(unknown)) {
    stop("`observables` names quantities not in the data: ",
         paste(unknown, collapse = ", "), call. = FALSE)
  }
  out <- lapply(data_names, function(nm) {
    o <- observables[[nm]]
    if (is.null(o)) identity_observable(nm) else o
  })
  names(out) <- data_names

  # Transforms and noise models are defined on the object but not yet wired
  # into the objective; that is the next increment.
  not_lin <- vapply(out, function(o) !identical(o@transform, "lin"),
                    logical(1))
  with_noise <- vapply(out, function(o) !is.null(o@noise), logical(1))
  if (any(not_lin) || any(with_noise)) {
    stop("Per-observable `transform` and `noise` are not wired into the ",
         "objective yet; use qsp_fit(error = ...) for now. (Coming next.)",
         call. = FALSE)
  }
  out
}

# The observable parameters across all observables: names used in the
# formulae that are not model states or outputs, hence estimated.
observable_param_names <- function(observables, model) {
  model_vars <- c(names(model$init), model$outputs)
  x <- unique(unlist(lapply(observables, observable_parameters, model_vars)))
  if (is.null(x)) character(0) else x
}

S7::method(print, qsp_observable) <- function(x, ...) {
  f <- paste(deparse(x@formula), collapse = " ")
  tr <- if (x@transform == "lin") "" else paste0(", transform = ", x@transform)
  ns <- if (is.null(x@noise)) {
    ""
  } else if (inherits(x@noise, "formula")) {
    paste0(", noise = ", paste(deparse(x@noise), collapse = " "))
  } else {
    paste0(", noise = ", format(x@noise))
  }
  cat(sprintf("<qsp_observable> %s%s%s\n", f, tr, ns))
  invisible(x)
}
