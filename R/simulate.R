#' Simulate a QSP model
#'
#' Integrates a [qsp_model()] with 'deSolve': [deSolve::ode()] for an ODE
#' model and [deSolve::daspk()] for a DAE model.
#'
#' @param model A `qsp_model`.
#' @param times Output times. The first one is the time of the initial
#'   conditions.
#' @param values Optional named numeric vector overriding parameter values
#'   or initial conditions. Each name must be a parameter or a state of the
#'   model.
#' @param method Integrator passed to [deSolve::ode()] (ignored for DAEs).
#' @param rtol,atol Relative and absolute tolerances of the integrator.
#' @param ... Further arguments for [deSolve::ode()] or [deSolve::daspk()],
#'   for example `events` for dosing.
#'
#' @return A data frame with a `time` column, one column per state and one
#'   per extra output of the model.
#'
#' @examples
#' sbml <- system.file("examples", "sbmlsimple.xml", package = "r2sbml")
#' model <- qsp_model(sbml)
#' sim <- qsp_simulate(model, times = seq(0, 50, by = 1))
#' head(sim)
#' @export
qsp_simulate <- function(model, times, values = NULL, method = "lsoda",
                         rtol = 1e-6, atol = 1e-10, ...) {
  check_model(model)
  v <- apply_values(model, values)
  times <- sort(unique(as.numeric(times)))
  out <- if (model$dae) {
    simulate_dae(model, v, times, rtol = rtol, atol = atol, ...)
  } else {
    deSolve::ode(y = v$init, times = times, func = model$rhs,
                 parms = v$parameters, method = method, rtol = rtol,
                 atol = atol, ...)
  }
  out <- as.data.frame(matrix(out, nrow = nrow(out),
                              dimnames = list(NULL, colnames(out))))
  names(out)[1L] <- "time"
  out
}

# daspk can make the initial values consistent (estini = 1) only when the
# algebraic equations come last, so the states and residuals are reordered.
# The generated code reads states and derivatives by name, so only the
# order of the residuals it returns has to be permuted.
simulate_dae <- function(model, v, times, ...) {
  dy <- initial_derivatives(model, v$init, v$parameters)
  dy[!is.finite(dy)] <- 0
  alg <- model$algebraic %||% character(0)
  if (!length(alg)) {
    return(deSolve::daspk(y = v$init, dy = dy, times = times,
                          res = model$rhs, parms = v$parameters, ...))
  }
  perm <- c(setdiff(names(v$init), alg), alg)
  pos <- match(perm, names(v$init))
  res <- function(t, y, dy, parms) {
    out <- model$rhs(t, y, dy, parms)
    out[[1L]] <- out[[1L]][pos]
    out
  }
  out <- deSolve::daspk(y = v$init[perm], dy = dy[perm], times = times,
                        res = res, parms = v$parameters, nalg = length(alg),
                        estini = 1, ...)
  extra <- setdiff(colnames(out), c("time", perm))
  out[, c("time", names(v$init), extra), drop = FALSE]
}

check_model <- function(model) {
  if (!inherits(model, "qsp_model")) {
    stop("`model` must be a qsp_model; see ?qsp_model.", call. = FALSE)
  }
}

# Split named values into the parameters and initial conditions of a model.
apply_values <- function(model, values) {
  init <- model$init
  parameters <- model$parameters
  if (length(values)) {
    nm <- names(values)
    if (is.null(nm) || any(nm == "")) {
      stop("Values to override must be named.", call. = FALSE)
    }
    unknown <- setdiff(nm, c(names(parameters), names(init)))
    if (length(unknown)) {
      stop("Not a parameter or state of the model: ",
           paste(unknown, collapse = ", "), call. = FALSE)
    }
    is_par <- nm %in% names(parameters)
    parameters[nm[is_par]] <- values[is_par]
    init[nm[!is_par]] <- values[!is_par]
  }
  list(init = init, parameters = parameters)
}
