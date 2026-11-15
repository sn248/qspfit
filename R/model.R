#' Load a QSP model from SBML or from r2sbml-generated code
#'
#' Reads a model into a `qsp_model` object that [qsp_simulate()] and
#' [qsp_fit()] can use. An SBML file (`.xml` or `.sbml`) is converted to
#' 'deSolve' code with [r2sbml::convertReactions()] first; an `.R` file is
#' taken to be code that `convertReactions(format = "R")` already wrote.
#'
#' The generated code is evaluated in an environment of its own, isolated
#' from the global environment, and its `library()` calls are skipped. It
#' must define `massBalances`, and normally defines `InitialAmounts` (the
#' state vector) and `parameters`. Every other numeric scalar it defines,
#' such as a compartment volume, is kept as a constant that `massBalances`
#' reads from that environment.
#'
#' Models with algebraic rules are written by r2sbml as a residual function
#' for [deSolve::daspk()]; these are detected and simulated as DAEs. On
#' every simulation `daspk` solves for the states fixed by algebraic rules
#' and for the initial derivatives (`estini = 1`), so the initial values
#' stay consistent when parameters or initial conditions change.
#'
#' @param file Path to an SBML file or to an r2sbml-generated `.R` file.
#' @param keep_code If `TRUE`, keep the generated code in the returned
#'   object (element `code`), for inspection.
#'
#' @return An object of class `qsp_model`: a list with the state vector
#'   `init`, the parameter vector `parameters`, the `constants`, the names
#'   of the extra `outputs` (assignment-rule variables), whether the model
#'   is a `dae`, and the functions needed to simulate it.
#'
#' @examples
#' sbml <- system.file("examples", "sbmlsimple.xml", package = "r2sbml")
#' model <- qsp_model(sbml)
#' model
#' @export
qsp_model <- function(file, keep_code = FALSE) {
  if (!is.character(file) || length(file) != 1L || !file.exists(file)) {
    stop("`file` must be the path of an existing file.", call. = FALSE)
  }
  ext <- tolower(tools_file_ext(file))
  if (ext %in% c("xml", "sbml")) {
    code_file <- tempfile(fileext = ".R")
    on.exit(unlink(code_file), add = TRUE)
    utils::capture.output(r2sbml::convertReactions(file, code_file, format = "R"))
    source_name <- file
  } else if (ext == "r") {
    code_file <- file
    source_name <- file
  } else {
    stop("`file` must be an SBML file (.xml, .sbml) or r2sbml-generated ",
         "deSolve code (.R).", call. = FALSE)
  }

  exprs <- parse(code_file, keep.source = FALSE)
  is_lib <- vapply(exprs, function(e) {
    is.call(e) && as.character(e[[1L]])[1L] %in% c("library", "require",
                                                   "requireNamespace")
  }, logical(1))
  exprs <- exprs[!is_lib]

  # Keep the initial-derivative expression of a DAE so that it can be
  # re-evaluated with new parameters and initial conditions.
  dy_expr <- NULL
  for (e in exprs) {
    if (is_assign(e) && identical(as.character(e[[2L]]), "InitialDerivatives")) {
      dy_expr <- e[[3L]]
    }
  }

  env <- new.env(parent = baseenv())
  for (e in exprs) eval(e, envir = env)

  if (!exists("massBalances", envir = env, inherits = FALSE) ||
      !is.function(env$massBalances)) {
    stop("The model code does not define a `massBalances` function.",
         call. = FALSE)
  }
  init <- get0("InitialAmounts", envir = env, inherits = FALSE,
               ifnotfound = numeric(0))
  parameters <- get0("parameters", envir = env, inherits = FALSE,
                     ifnotfound = numeric(0))
  if (length(init) == 0L) {
    stop("The model has no state variables (`InitialAmounts`).", call. = FALSE)
  }
  init <- unlist(init)
  parameters <- unlist(parameters)
  if (is.null(parameters)) parameters <- numeric(0)

  reserved <- c("massBalances", "InitialAmounts", "parameters",
                "InitialDerivatives")
  const_names <- setdiff(ls(env), reserved)
  const_names <- const_names[vapply(const_names, function(n) {
    v <- env[[n]]
    is.numeric(v) && length(v) == 1L
  }, logical(1))]
  constants <- unlist(mget(const_names, envir = env))
  if (is.null(constants)) constants <- numeric(0)

  rhs <- env$massBalances
  dae <- "derivs" %in% names(formals(rhs))

  model <- structure(list(
    file = source_name,
    init = init,
    parameters = parameters,
    constants = constants,
    dae = dae,
    rhs = rhs,
    dy_expr = dy_expr,
    env = env,
    outputs = character(0),
    code = if (keep_code) readLines(code_file) else NULL
  ), class = "qsp_model")

  if (dae) model$algebraic <- algebraic_states(model)
  model$outputs <- model_outputs(model)
  model
}

# States fixed by an algebraic rule. r2sbml writes the residual of the rule
# fixing a state at that state's position, so a residual that does not
# change when the derivatives do marks its state as algebraic.
algebraic_states <- function(model) {
  y <- model$init
  dy <- initial_derivatives(model, y, model$parameters)
  dy[!is.finite(dy)] <- 0
  r0 <- model$rhs(0, y, dy, model$parameters)[[1L]]
  r1 <- model$rhs(0, y, dy + 1, model$parameters)[[1L]]
  names(y)[r0 == r1]
}

tools_file_ext <- function(x) {
  pos <- regexpr("\\.([[:alnum:]]+)$", x)
  ifelse(pos > -1L, substring(x, pos + 1L), "")
}

is_assign <- function(e) {
  is.call(e) && as.character(e[[1L]])[1L] %in% c("<-", "=") &&
    is.name(e[[2L]])
}

# Names of the extra outputs (assignment-rule variables) a model returns.
model_outputs <- function(model) {
  out <- tryCatch({
    if (model$dae) {
      dy <- initial_derivatives(model, model$init, model$parameters)
      model$rhs(0, model$init, dy, model$parameters)
    } else {
      model$rhs(0, model$init, model$parameters)
    }
  }, error = function(e) NULL)
  if (length(out) >= 2L && !is.null(names(out[[2L]]))) names(out[[2L]])
  else character(0)
}

initial_derivatives <- function(model, init, parameters) {
  if (is.null(model$dy_expr)) return(rep(0, length(init)))
  local_env <- new.env(parent = model$env)
  local_env$InitialAmounts <- init
  local_env$parameters <- parameters
  dy <- eval(model$dy_expr, envir = local_env)
  dy[names(init)]
}

#' @export
print.qsp_model <- function(x, ...) {
  cat("<qsp_model>", if (x$dae) "(DAE, solved with daspk)" else "(ODE)", "\n")
  cat("  source:     ", x$file, "\n")
  cat("  states:     ", length(x$init), " (", paste(names(x$init), collapse = ", "),
      ")\n", sep = "")
  cat("  parameters: ", length(x$parameters), " (",
      paste(names(x$parameters), collapse = ", "), ")\n", sep = "")
  if (length(x$outputs)) {
    cat("  outputs:    ", paste(x$outputs, collapse = ", "), "\n", sep = "")
  }
  if (length(x$constants)) {
    cat("  constants:  ", paste(names(x$constants), collapse = ", "), "\n", sep = "")
  }
  invisible(x)
}
