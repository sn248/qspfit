# Plain-data result objects: turn a `qspfit` into a JSON-serialisable form and
# back. This is the output counterpart of qsp_problem (the serialisable input):
# a fit becomes the same structured thing whether built in R or returned by the
# website, and can be saved, downloaded and reloaded.
#
# A live `qspfit` holds things JSON cannot carry: the model's RHS closure and
# environment, the `objective` closure, and possibly a custom `error` function.
# fit_to_data() keeps only the *data* (estimates, uncertainty, the spec, the
# data frame, the observable / condition / error specs and a compact model
# descriptor); fit_from_data() rebuilds a working `qspfit`, re-deriving the
# `objective` closure from the model and estimates rather than storing it. When
# the model's source (its generated code, or its original file) is reachable it
# is rebuilt too, so predict() / plot() work again; otherwise the reloaded fit
# is data-only and those methods ask for a model via attach_model().

# ---------------------------------------------------------------------------
# Small JSON-safe converters. jsonlite turns a JSON object of scalars into a
# named vector and an array of objects into a data frame, so named vectors and
# data frames round-trip on their own; matrices lose their dimnames and are
# wrapped explicitly, and empty vectors become NULL to keep the JSON tidy.

# A named numeric vector as a JSON object (named list), or NULL when empty.
num_to_data <- function(x) {
  if (is.null(x) || length(x) == 0L) return(NULL)
  as.list(x)
}

num_from_data <- function(x) {
  if (is.null(x) || length(x) == 0L) return(numeric(0))
  # Elements may be NULL (a JSON null, e.g. an NA standard error); keep them as
  # NA so the names and length survive.
  vals <- vapply(x, function(v) {
    if (is.null(v) || length(v) == 0L) NA_real_ else as.numeric(v)
  }, numeric(1))
  stats::setNames(vals, names(x))
}

# A matrix as {data, rows, cols}, preserving its dimnames; NULL stays NULL.
mat_to_data <- function(m) {
  if (is.null(m)) return(NULL)
  dn <- dimnames(m)
  list(data = unname(m),
       rows = if (!is.null(dn)) dn[[1L]] else NULL,
       cols = if (!is.null(dn)) dn[[2L]] else NULL)
}

mat_from_data <- function(x) {
  if (is.null(x)) return(NULL)
  m <- x$data
  if (!is.matrix(m)) {
    # A one-row or one-column matrix can come back from JSON as a vector.
    nr <- length(x$rows); nc <- length(x$cols)
    m <- matrix(as.numeric(unlist(m)), nrow = max(nr, 1L), ncol = max(nc, 1L))
  }
  storage.mode(m) <- "double"
  if (!is.null(x$rows) || !is.null(x$cols)) {
    dimnames(m) <- list(x$rows, x$cols)
  }
  m
}

# ---------------------------------------------------------------------------
# Observables, conditions and the model become plain descriptors.

observable_to_data <- function(obs) {
  n <- obs@noise
  noise <- if (is.null(n)) {
    NULL
  } else if (is.numeric(n)) {
    list(kind = "number", value = as.numeric(n))
  } else {
    list(kind = "formula", value = paste(deparse(n[[2L]]), collapse = " "))
  }
  list(formula = paste(deparse(obs@formula[[2L]]), collapse = " "),
       transform = obs@transform, noise = noise)
}

observable_from_data <- function(x) {
  # `noise` may be absent, JSON null, or an empty object ({}) depending on how
  # NULL was encoded; all of these mean "no noise model".
  noise <- if (is.null(x$noise) || is.null(x$noise$kind)) {
    NULL
  } else if (identical(x$noise$kind, "number")) {
    as.numeric(x$noise$value)
  } else {
    stats::as.formula(paste("~", x$noise$value))
  }
  qsp_observable(stats::as.formula(paste("~", x$formula)),
                 transform = x$transform, noise = noise)
}

observables_to_data <- function(observables) {
  lapply(observables, observable_to_data)
}

observables_from_data <- function(x) {
  if (is.null(x) || !length(x)) return(list())
  out <- lapply(x, observable_from_data)
  names(out) <- names(x)
  out
}

# Conditions pass through as plain lists; only the numeric `values` override
# needs coercing back from the named list JSON produced. Other entries (such as
# `events`) round-trip as nested lists and are returned as-is.
conditions_from_data <- function(x) {
  if (is.null(x) || !length(x)) return(stats::setNames(list(), character()))
  out <- lapply(x, function(cond) {
    if (is.null(cond)) cond <- list()
    cond <- as.list(cond)
    if (!is.null(cond$values)) cond$values <- num_from_data(cond$values)
    cond
  })
  names(out) <- names(x)
  out
}

model_to_data <- function(model) {
  if (is.null(model)) return(NULL)
  list(file = model$file,
       dae = isTRUE(model$dae),
       states = names(model$init),
       parameters = names(model$parameters),
       outputs = model$outputs,
       code = model$code)
}

# Rebuild a model from its descriptor, best effort: from the generated code if
# it was kept, otherwise from the original source file if it is still there.
# Returns NULL (no error) when neither is available.
model_from_data <- function(desc) {
  if (is.null(desc)) return(NULL)
  if (!is.null(desc$code) && length(desc$code)) {
    f <- tempfile(fileext = ".R")
    on.exit(unlink(f), add = TRUE)
    writeLines(unlist(desc$code), f)
    m <- tryCatch(qsp_model(f), error = function(e) NULL)
    if (!is.null(m)) return(m)
  }
  if (!is.null(desc$file) && length(desc$file) == 1L && file.exists(desc$file)) {
    return(tryCatch(qsp_model(desc$file), error = function(e) NULL))
  }
  NULL
}

# ---------------------------------------------------------------------------
# A whole fit <-> plain data.

# Convert a `qspfit` to a plain list with no closures, S7 objects or language
# objects: ready for `jsonlite::toJSON()`. The inverse is fit_from_data().
fit_to_data <- function(fit) {
  if (!inherits(fit, "qspfit")) {
    stop("`fit` must be a qspfit object from qsp_fit().", call. = FALSE)
  }
  error <- if (is.function(fit$error)) {
    list(kind = "custom")
  } else {
    list(kind = "string", value = fit$error)
  }
  list(
    qspfit_schema = 1L,
    par = num_to_data(fit$par),
    start = unname(as.numeric(fit$start)),
    value = fit$value,
    objective_type = fit$objective_type,
    n_obs = fit$n_obs,
    df = fit$df,
    n_eval = fit$n_eval,
    method = as.character(fit$method),
    steps = fit$steps,
    spec = fit$spec,
    se = num_to_data(fit$se),
    vcov = mat_to_data(fit$vcov),
    ci = mat_to_data(fit$ci),
    data = fit$data,
    conditions = fit$conditions,
    observables = observables_to_data(fit$observables),
    obs_pars = as.character(fit$obs_pars),
    fixed = num_to_data(fit$fixed),
    error = error,
    t0 = as.numeric(fit$t0),
    sim = fit$sim,
    model = model_to_data(fit$model)
  )
}

# Rebuild a `qspfit` from the plain list fit_to_data() produced (or from the
# result of reading that list back through JSON). `model` optionally supplies a
# live qsp_model; otherwise one is rebuilt from the descriptor when possible.
fit_from_data <- function(d, model = NULL) {
  spec <- as.data.frame(d$spec, stringsAsFactors = FALSE)
  data <- as.data.frame(d$data, stringsAsFactors = FALSE)
  steps <- as.data.frame(d$steps, stringsAsFactors = FALSE)
  par <- num_from_data(d$par)
  observables <- observables_from_data(d$observables)
  conditions <- conditions_from_data(d$conditions)
  obs_pars <- as.character(d$obs_pars %||% character(0))
  fixed <- num_from_data(d$fixed)
  error <- if (identical(d$error$kind, "custom")) "custom" else d$error$value
  t0 <- as.numeric(d$t0)
  sim <- if (is.null(d$sim)) list() else as.list(d$sim)

  if (is.null(model)) model <- model_from_data(d$model)

  fit <- list(
    call = NULL,
    par = par,
    start = unname(as.numeric(d$start)),
    value = as.numeric(d$value),
    objective_type = d$objective_type,
    n_obs = as.integer(d$n_obs),
    df = as.integer(d$df),
    se = num_from_data(d$se),
    vcov = mat_from_data(d$vcov),
    ci = mat_from_data(d$ci),
    spec = spec,
    method = as.character(d$method),
    steps = steps,
    n_eval = as.integer(d$n_eval),
    error = error,
    data = data,
    conditions = conditions,
    observables = observables,
    obs_pars = obs_pars,
    t0 = t0,
    sim = sim,
    fixed = fixed,
    model = model
  )
  # Re-derive the objective closure from the model and estimates, as fit_problem
  # does. Without a model (data-only reload) or a custom error it cannot be
  # rebuilt, so it reports that clearly instead.
  if (!is.null(model) && is.character(error) && !identical(error, "custom")) {
    fit$objective <- make_fit_objective(model, data, conditions, error, t0, sim,
                                        observables, obs_pars, fixed, spec)
  } else {
    reason <- if (is.null(model)) {
      "no model is attached (see attach_model())."
    } else {
      "its residual used a custom `error` function, which is not stored."
    }
    fit$objective <- function(values) {
      stop("This reloaded fit cannot evaluate its objective: ", reason,
           call. = FALSE)
    }
  }
  structure(fit, class = "qspfit")
}

#' Attach a model to a reloaded fit
#'
#' A `qspfit` read back from JSON with [read_qspfit()] has no model when the
#' original model's source could not be reached, so [predict()] and [plot()]
#' cannot simulate it. `attach_model()` supplies one (load it afresh with
#' [qsp_model()]) and re-derives the fit's `objective`, so those methods work
#' again.
#'
#' @param fit A `qspfit`, typically from [read_qspfit()].
#' @param model A [qsp_model], the same model the fit was built from.
#' @return The `qspfit` with the model attached.
#' @seealso [read_qspfit()], [write_qspfit()]
#' @examplesIf requireNamespace("jsonlite", quietly = TRUE)
#' sbml <- system.file("examples", "sbmlsimple.xml", package = "r2sbml")
#' model <- qsp_model(sbml)
#' times <- seq(0, 50, by = 5)
#' truth <- c(veq_kon = 1e6, vcat_kcat = 0.1)
#' obs <- data.frame(time = times, P = qsp_simulate(model, times, values = truth)$P)
#' fit <- qsp_fit(model, obs, start = c(veq_kon = 3e5, vcat_kcat = 0.3),
#'                method = "nelder-mead", se = FALSE)
#' f <- tempfile(fileext = ".json")
#' write_qspfit(fit, f)
#' fit2 <- attach_model(read_qspfit(f), model)
#' head(predict(fit2))
#' unlink(f)
#' @export
attach_model <- function(fit, model) {
  if (!inherits(fit, "qspfit")) {
    stop("`fit` must be a qspfit object.", call. = FALSE)
  }
  check_model(model)
  fit$model <- model
  error <- fit$error
  if (is.character(error) && !identical(error, "custom")) {
    fit$objective <- make_fit_objective(model, fit$data, fit$conditions, error,
                                        fit$t0, fit$sim, fit$observables,
                                        fit$obs_pars, fit$fixed, fit$spec)
  }
  fit
}

#' Save and reload a fit as JSON
#'
#' `write_qspfit()` writes a [qsp_fit()] result to a JSON file as plain data,
#' without the closures a live fit holds (the model's integrator, the objective
#' function). `read_qspfit()` reads it back into a `qspfit` whose [coef()],
#' [vcov()], [summary()], [fitted()] and [residuals()] reproduce the original.
#'
#' The model itself is not stored, only a pointer to its source: its original
#' file, and its generated code if the model was built with
#' `qsp_model(keep_code = TRUE)`. On reload the model is rebuilt from whichever
#' is reachable, so [predict()] and [plot()] work again; if neither is, the
#' reloaded fit is data-only and those methods raise a clear error until a model
#' is supplied with [attach_model()].
#'
#' @param fit A `qspfit` from [qsp_fit()].
#' @param file Path to write to / read from.
#' @param model Optional [qsp_model] to attach on read, instead of rebuilding
#'   from the stored source.
#' @param ... Further arguments passed to `jsonlite::write_json()`.
#' @return `write_qspfit()` returns `file` invisibly; `read_qspfit()` returns a
#'   `qspfit`.
#' @examplesIf requireNamespace("jsonlite", quietly = TRUE)
#' sbml <- system.file("examples", "sbmlsimple.xml", package = "r2sbml")
#' model <- qsp_model(sbml)
#' truth <- c(veq_kon = 1e6, vcat_kcat = 0.1)
#' times <- seq(0, 50, by = 5)
#' obs <- data.frame(time = times, P = qsp_simulate(model, times, values = truth)$P)
#' fit <- qsp_fit(model, obs, start = c(veq_kon = 3e5, vcat_kcat = 0.3),
#'                method = "nelder-mead", se = FALSE)
#' f <- tempfile(fileext = ".json")
#' write_qspfit(fit, f)
#' fit2 <- read_qspfit(f)
#' coef(fit2)
#' unlink(f)
#' @seealso [attach_model()]
#' @export
write_qspfit <- function(fit, file, ...) {
  if (!requireNamespace("jsonlite", quietly = TRUE)) {
    stop("write_qspfit() needs the 'jsonlite' package; install it with ",
         "install.packages(\"jsonlite\").", call. = FALSE)
  }
  jsonlite::write_json(fit_to_data(fit), file, auto_unbox = TRUE,
                       digits = NA, na = "null", null = "null", ...)
  invisible(file)
}

#' @rdname write_qspfit
#' @export
read_qspfit <- function(file, model = NULL) {
  if (!requireNamespace("jsonlite", quietly = TRUE)) {
    stop("read_qspfit() needs the 'jsonlite' package; install it with ",
         "install.packages(\"jsonlite\").", call. = FALSE)
  }
  if (!file.exists(file)) {
    stop("Fit file not found: ", file, call. = FALSE)
  }
  d <- jsonlite::read_json(file, simplifyVector = TRUE, simplifyDataFrame = TRUE,
                           simplifyMatrix = TRUE)
  fit_from_data(d, model)
}
