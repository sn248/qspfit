# write_petab(): export a qsp_problem or a qspfit as a PEtab v1 problem.
#
# The inverse of read_petab(): write the YAML and the four TSV tables so a
# problem built in R (or a completed fit) can be opened in the Python PEtab
# tools -- AMICI / pyPESTO, COPASI -- for a cross-check. The SBML model is
# copied in as-is (so the model must have been built from an SBML file, not
# from r2sbml-generated .R code), observables and their noise models become the
# observable table, the long data frame becomes the measurement table, the
# per-experiment `values` become the condition table, and the parameter spec
# plus the fixed values become the parameter table.
#
# PEtab is likelihood-based, so a least-squares problem (no noise model) is
# written with a Gaussian noise of standard deviation 1; a non-unit `weight`
# w on a row is written as a per-row noise standard deviation 1/sqrt(w), which
# reproduces the weighted sum of squares. Dosing events, custom/"relative"
# residuals and priors are not representable and are reported, not written.

#' Write a problem or fit as a PEtab problem
#'
#' Exports a [qsp_problem()] or a [qsp_fit()] result as a
#' [PEtab](https://petab.readthedocs.io) v1 problem: a YAML file, the SBML
#' model, and the observable, measurement, condition and parameter tables. The
#' point is interchange -- the written problem can be loaded and checked in the
#' Python PEtab ecosystem (AMICI/pyPESTO, COPASI). `read_petab()` reads the
#' result back.
#'
#' For a `qspfit` the parameter table's nominal values are the estimates; for a
#' `qsp_problem` they are the start values.
#'
#' @section Not represented:
#' The model must have been built from an SBML file (`qsp_model()` on an
#' r2sbml-generated `.R` file has no SBML to copy, and errors). Dosing `events`
#' in conditions, a custom or `"relative"` `error`, and priors have no PEtab v1
#' expression here and are dropped with a warning.
#'
#' PEtab requires finite bounds on every estimated parameter (and a positive
#' lower bound on the log scale). qspfit's default log bounds are `(0, Inf)`, so
#' set finite bounds (in `qsp_problem()` or with [set_bounds()]) before writing
#' if the output must pass `petablint`; the bounds are written through as given.
#'
#' @param x A [qsp_problem()] or a `qspfit` from [qsp_fit()].
#' @param dir Directory to write into; created if needed.
#' @param yaml Name of the YAML file within `dir`.
#' @param model_file Name of the SBML file written within `dir`.
#' @return The path to the written YAML file, invisibly.
#' @seealso [read_petab()]
#' @examplesIf requireNamespace("yaml", quietly = TRUE)
#' sbml <- system.file("examples", "sbmlsimple.xml", package = "r2sbml")
#' model <- qsp_model(sbml)
#' truth <- c(veq_kon = 1e6, vcat_kcat = 0.1)
#' times <- seq(0, 50, by = 5)
#' obs <- data.frame(time = times, P = qsp_simulate(model, times, values = truth)$P)
#' prob <- qsp_problem(model, obs, start = c(veq_kon = 3e5, vcat_kcat = 0.3))
#' dir <- tempfile("petab")
#' write_petab(prob, dir)
#' unlink(dir, recursive = TRUE)
#' @export
write_petab <- function(x, dir, yaml = "problem.yaml",
                        model_file = "model.xml") {
  if (!requireNamespace("yaml", quietly = TRUE)) {
    stop("write_petab() needs the 'yaml' package; install it with ",
         "install.packages(\"yaml\").", call. = FALSE)
  }
  src <- petab_source(x)
  if (!dir.exists(dir)) dir.create(dir, recursive = TRUE)

  write_petab_model(src$model, file.path(dir, model_file))

  obs_tab <- write_petab_observables(src)
  meas_tab <- write_petab_measurements(src)
  cond_tab <- write_petab_conditions(src)
  par_tab <- write_petab_parameters(src)

  petab_write_tsv(obs_tab, file.path(dir, "observables.tsv"))
  petab_write_tsv(meas_tab, file.path(dir, "measurements.tsv"))
  petab_write_tsv(cond_tab, file.path(dir, "conditions.tsv"))
  petab_write_tsv(par_tab, file.path(dir, "parameters.tsv"))

  y <- list(
    format_version = 1L,
    parameter_file = "parameters.tsv",
    problems = list(list(
      sbml_files = list(model_file),
      condition_files = list("conditions.tsv"),
      measurement_files = list("measurements.tsv"),
      observable_files = list("observables.tsv"))))
  writeLines(yaml::as.yaml(y), file.path(dir, yaml))
  invisible(file.path(dir, yaml))
}

# Normalise either input into the pieces write_petab() needs, so a problem and
# a fit are written the same way. `nominal` is the parameter table's nominal
# value: a fit's estimates, a problem's start values.
petab_source <- function(x) {
  if (S7::S7_inherits(x, qsp_problem)) {
    nominal <- stats::setNames(x@spec$start, x@spec$name)
    list(model = x@model, data = x@data, conditions = x@conditions,
         observables = x@observables, obs_pars = x@obs_pars, spec = x@spec,
         fixed = x@fixed, error = x@error, nominal = nominal)
  } else if (inherits(x, "qspfit")) {
    list(model = x$model, data = x$data, conditions = x$conditions,
         observables = x$observables, obs_pars = x$obs_pars, spec = x$spec,
         fixed = x$fixed %||% numeric(0), error = x$error, nominal = x$par)
  } else {
    stop("`x` must be a qsp_problem or a qspfit.", call. = FALSE)
  }
}

write_petab_model <- function(model, path) {
  f <- model$file
  ext <- tolower(sub(".*\\.", "", f))
  if (is.null(f) || !length(f) || !ext %in% c("xml", "sbml") || !file.exists(f)) {
    stop("write_petab() needs the model's SBML file to copy, but the model ",
         "was not built from a reachable SBML file (its source is '",
         if (is.null(f)) "none" else f,
         "'). PEtab requires SBML.", call. = FALSE)
  }
  file.copy(f, path, overwrite = TRUE)
}

# One observable-table row per observable. A number noise becomes that number;
# a formula noise is written with `pred` turned back into the observableId; no
# noise (least squares) becomes a unit standard deviation, or a placeholder
# when the measurements carry non-unit weights (see write_petab_measurements).
write_petab_observables <- function(src) {
  obs <- src$observables
  ids <- names(obs)
  weighted <- weighted_observables(src)
  # A global error = "log" means a log transform on every observable that does
  # not set its own, exactly as the residual function treats it.
  tau0 <- if (!is.function(src$error) && identical(src$error, "log")) "log"
          else "lin"
  rows <- lapply(ids, function(id) {
    o <- obs[[id]]
    transform <- if (o@transform == "lin") tau0 else o@transform
    n <- o@noise
    noiseFormula <- if (is.null(n)) {
      if (id %in% weighted) sprintf("noiseParameter1_%s", id) else "1"
    } else if (is.numeric(n)) {
      format(n, digits = 15)
    } else {
      expr <- paste(deparse(n[[2L]]), collapse = " ")
      gsub("\\bpred\\b", id, expr, perl = TRUE)
    }
    data.frame(
      observableId = id,
      observableFormula = paste(deparse(o@formula[[2L]]), collapse = " "),
      observableTransformation = transform,
      noiseFormula = noiseFormula,
      noiseDistribution = "normal",
      stringsAsFactors = FALSE)
  })
  do.call(rbind, rows)
}

# Observables (by id) that have no noise model but whose measurement rows carry
# a non-unit weight: these are written with a per-row noiseParameters column.
weighted_observables <- function(src) {
  d <- src$data
  if (!"weight" %in% names(d)) return(character(0))
  no_noise <- names(src$observables)[vapply(
    src$observables, function(o) is.null(o@noise), logical(1))]
  by_id <- split(d$weight, d$name)
  ids <- names(by_id)[vapply(by_id, function(w) any(w != 1), logical(1))]
  intersect(ids, no_noise)
}

write_petab_measurements <- function(src) {
  d <- src$data
  tab <- data.frame(
    observableId = d$name,
    simulationConditionId = d$experiment,
    measurement = d$value,
    time = d$time,
    stringsAsFactors = FALSE)
  # A non-unit weight w on an observable without a noise model is written as a
  # per-row noise standard deviation 1/sqrt(w), filling noiseParameter1_<id>.
  weighted <- weighted_observables(src)
  if (length(weighted)) {
    np <- rep(NA_character_, nrow(d))
    sel <- d$name %in% weighted
    np[sel] <- format(1 / sqrt(d$weight[sel]), digits = 15)
    tab$noiseParameters <- np
  }
  for (col in intersect(c("replicateId", "datasetId"), names(d))) {
    tab[[col]] <- d[[col]]
  }
  if (!is.function(src$error) && identical(src$error, "relative")) {
    warning("write_petab(): error = \"relative\" has no PEtab expression; ",
            "the measurement table is written but the residual model is not.",
            call. = FALSE)
  }
  if (is.function(src$error)) {
    warning("write_petab(): a custom `error` function has no PEtab expression; ",
            "the residual model is not written.", call. = FALSE)
  }
  tab
}

# The condition table: one row per simulationConditionId that appears in the
# measurements, with a column per overridden model quantity across conditions.
# A missing cell is left empty, which PEtab reads as "keep the model value".
write_petab_conditions <- function(src) {
  ids <- unique(src$data$experiment)
  conds <- src$conditions
  events_dropped <- FALSE
  value_sets <- lapply(ids, function(id) {
    cond <- conds[[id]]
    if (!is.null(cond) && !is.null(cond$events)) events_dropped <<- TRUE
    if (is.null(cond) || is.null(cond$values)) numeric(0) else cond$values
  })
  if (events_dropped) {
    warning("write_petab(): dosing `events` in conditions are not written to ",
            "PEtab v1; only parameter/species overrides are.", call. = FALSE)
  }
  cols <- unique(unlist(lapply(value_sets, names)))
  tab <- data.frame(conditionId = ids, stringsAsFactors = FALSE)
  for (col in cols) {
    tab[[col]] <- vapply(value_sets, function(v) {
      if (col %in% names(v)) format(v[[col]], digits = 15) else NA_character_
    }, character(1))
  }
  tab
}

# The parameter table: estimated parameters (estimate = 1) from the spec, then
# fixed values (estimate = 0). PEtab bounds are on the linear scale, as the
# spec's are; the spec's "linear"/"log" scale maps to PEtab "lin"/"log".
write_petab_parameters <- function(src) {
  spec <- src$spec
  scale_map <- c(linear = "lin", log = "log")
  est <- data.frame(
    parameterId = spec$name,
    parameterScale = unname(scale_map[spec$scale]),
    lowerBound = finite_or_na(spec$lower),
    upperBound = finite_or_na(spec$upper),
    nominalValue = fmt_num(src$nominal[spec$name]),
    estimate = 1L,
    stringsAsFactors = FALSE)
  fixed <- src$fixed
  if (length(fixed)) {
    fx <- data.frame(
      parameterId = names(fixed),
      parameterScale = "lin",
      lowerBound = NA_character_,
      upperBound = NA_character_,
      nominalValue = fmt_num(fixed),
      estimate = 0L,
      stringsAsFactors = FALSE)
    rbind(est, fx)
  } else {
    est
  }
}

finite_or_na <- function(x) ifelse(is.finite(x), fmt_num(x), NA_character_)

fmt_num <- function(x) vapply(unname(x), function(v) {
  if (is.na(v)) NA_character_ else format(v, digits = 15)
}, character(1))

petab_write_tsv <- function(tab, path) {
  utils::write.table(tab, path, sep = "\t", quote = FALSE, row.names = FALSE,
                     na = "")
}
