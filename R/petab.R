# read_petab(): import a PEtab v1 parameter-estimation problem as a qsp_problem.
#
# PEtab (https://petab.readthedocs.io) specifies a problem as a YAML file that
# links an SBML model with four TSV tables: observables, measurements,
# conditions and parameters. This reader maps each onto the pieces qsp_problem
# already has -- observables onto qsp_observable()s, the measurement table onto
# the long data frame (its columns are the aliases prepare_data() accepts),
# conditions onto per-experiment `values`, and the parameter table onto the
# start/bounds/scale spec plus the `fixed` (estimate = 0) values. The SBML is
# read with qsp_model(), so there is no libSBML dependency.
#
# It targets PEtab v1 and errors clearly on features not yet handled
# (preequilibration, steady-state measurements, parameter-valued conditions,
# per-row-varying observable/noise parameters).

#' Read a PEtab parameter-estimation problem
#'
#' Imports a [PEtab](https://petab.readthedocs.io) v1 problem -- an SBML model
#' plus observable, measurement, condition and parameter tables linked by a
#' YAML file -- as a [qsp_problem()] ready for [qsp_fit()]. Because every PEtab
#' observable carries a noise model, the resulting fit uses the -2
#' log-likelihood objective.
#'
#' @param yaml Path to the PEtab YAML file.
#'
#' @details
#' Supported: a single-problem, single-model PEtab v1 file; observable
#' transformations (`lin`/`log`/`log10`); Gaussian noise models; numeric and
#' parameter-valued observable/noise placeholders that are constant across a
#' given observable's measurements; numeric condition overrides (`NaN` keeps
#' the model value); and `estimate = 0` parameters, which become fixed values.
#'
#' Not yet supported, each with a clear error: `preequilibrationConditionId`,
#' non-finite (steady-state) measurement times, condition cells that name
#' another parameter, per-row-varying observable/noise parameters, and
#' non-Gaussian noise distributions. PEtab priors are ignored with a warning.
#'
#' @return A [qsp_problem()].
#' @seealso [write_petab()], [qsp_problem()], [qsp_fit()]
#' @examplesIf requireNamespace("yaml", quietly = TRUE)
#' # Write a small PEtab problem, then read it back
#' sbml <- system.file("examples", "sbmlsimple.xml", package = "r2sbml")
#' model <- qsp_model(sbml)
#' times <- seq(0, 50, by = 5)
#' truth <- c(veq_kon = 1e6, vcat_kcat = 0.1)
#' obs <- data.frame(time = times, P = qsp_simulate(model, times, values = truth)$P)
#' prob <- qsp_problem(model, obs, start = c(veq_kon = 3e5, vcat_kcat = 0.3))
#' dir <- tempfile("petab")
#' yaml_file <- write_petab(prob, dir)
#' read_petab(yaml_file)
#' unlink(dir, recursive = TRUE)
#' @export
read_petab <- function(yaml) {
  if (!requireNamespace("yaml", quietly = TRUE)) {
    stop("read_petab() needs the 'yaml' package; install it with ",
         "install.packages(\"yaml\").", call. = FALSE)
  }
  if (!file.exists(yaml)) {
    stop("PEtab YAML file not found: ", yaml, call. = FALSE)
  }
  spec <- yaml::read_yaml(yaml)
  dir <- dirname(yaml)

  fv <- spec$format_version
  if (is.null(fv) || !as.character(fv) %in% c("1", "1.0.0")) {
    stop("read_petab() supports PEtab format_version 1; got ",
         if (is.null(fv)) "none" else as.character(fv), ".", call. = FALSE)
  }
  probs <- spec$problems
  if (length(probs) != 1L) {
    stop("read_petab() supports a single-problem PEtab file; found ",
         length(probs), ".", call. = FALSE)
  }
  pr <- probs[[1L]]
  sbml <- unlist(pr$sbml_files)
  if (length(sbml) != 1L) {
    stop("read_petab() supports exactly one SBML model per problem.",
         call. = FALSE)
  }
  model <- qsp_model(petab_path(dir, sbml))

  obs_tab <- petab_read_tables(dir, pr$observable_files, "observable")
  meas <- petab_read_tables(dir, pr$measurement_files, "measurement")
  cond_tab <- petab_read_tables(dir, pr$condition_files, "condition")
  par_tab <- petab_read_tables(dir, spec$parameter_file, "parameter")

  petab_check_measurements(meas)
  observables <- petab_observables(obs_tab, meas)
  observables <- observables[names(observables) %in% unique(meas$observableId)]
  pars <- petab_parameters(par_tab)
  conditions <- petab_conditions(cond_tab, meas)

  keep <- intersect(c("observableId", "simulationConditionId", "time",
                      "measurement", "replicateId", "datasetId"), names(meas))
  data <- meas[, keep, drop = FALSE]

  qsp_problem(model, data, start = pars$start, lower = pars$lower,
              upper = pars$upper, scale = pars$scale, fixed = pars$fixed,
              observables = observables, conditions = conditions)
}

# Resolve a PEtab file path: absolute as-is, otherwise relative to the YAML.
petab_path <- function(dir, f) {
  if (startsWith(f, "/") || grepl("^[A-Za-z]:", f)) f else file.path(dir, f)
}

# Read one PEtab TSV table.
petab_read_table <- function(path) {
  if (!file.exists(path)) stop("PEtab table not found: ", path, call. = FALSE)
  utils::read.delim(path, sep = "\t", header = TRUE, quote = "",
                    stringsAsFactors = FALSE, check.names = FALSE,
                    na.strings = c("NA", ""))
}

# Read and row-bind the (possibly several) files given for one table kind.
# The condition table is optional; the others are required.
petab_read_tables <- function(dir, files, kind) {
  files <- unlist(files)
  if (is.null(files) || !length(files)) {
    if (kind == "condition") return(NULL)
    stop("read_petab(): the PEtab YAML names no ", kind, " file.", call. = FALSE)
  }
  tabs <- lapply(files, function(f) petab_read_table(petab_path(dir, f)))
  do.call(rbind, tabs)
}

petab_check_measurements <- function(meas) {
  req <- c("observableId", "simulationConditionId", "time", "measurement")
  miss <- setdiff(req, names(meas))
  if (length(miss)) {
    stop("read_petab(): measurement table is missing column(s): ",
         paste(miss, collapse = ", "), ".", call. = FALSE)
  }
  pre <- "preequilibrationConditionId"
  if (pre %in% names(meas) && any(!is.na(meas[[pre]]))) {
    stop("read_petab(): preequilibrationConditionId is not yet supported.",
         call. = FALSE)
  }
  if (any(!is.finite(meas$time))) {
    stop("read_petab(): non-finite (steady-state) measurement times are not ",
         "yet supported.", call. = FALSE)
  }
  invisible(meas)
}

# The constant fills for an observable's observableParameters / noiseParameters
# placeholders, from its measurement rows. Errors if they vary by row.
petab_fills <- function(meas, obs_id, column) {
  if (!column %in% names(meas)) return(character(0))
  vals <- meas[meas$observableId == obs_id, column]
  vals <- vals[!is.na(vals)]
  if (!length(vals)) return(character(0))
  u <- unique(vals)
  if (length(u) > 1L) {
    stop("read_petab(): per-row-varying ", column, " for observable '", obs_id,
         "' is not yet supported.", call. = FALSE)
  }
  trimws(strsplit(as.character(u), ";", fixed = TRUE)[[1L]])
}

# Replace observableParameter{i}_{id} / noiseParameter{i}_{id} with their fills.
petab_fill_placeholders <- function(expr, id, kind, fills) {
  for (i in seq_along(fills)) {
    token <- sprintf("%sParameter%d_%s", kind, i, id)
    expr <- gsub(paste0("\\b", token, "\\b"), fills[i], expr, perl = TRUE)
  }
  expr
}

# Build one qsp_observable per observable-table row.
petab_observables <- function(obs, meas) {
  req <- c("observableId", "observableFormula")
  miss <- setdiff(req, names(obs))
  if (length(miss)) {
    stop("read_petab(): observable table is missing column(s): ",
         paste(miss, collapse = ", "), ".", call. = FALSE)
  }
  if ("noiseDistribution" %in% names(obs)) {
    nd <- obs$noiseDistribution[!is.na(obs$noiseDistribution)]
    if (any(nd != "normal")) {
      stop("read_petab(): only the normal noiseDistribution is supported.",
           call. = FALSE)
    }
  }
  out <- list()
  for (i in seq_len(nrow(obs))) {
    id <- obs$observableId[i]
    obs_fills <- petab_fills(meas, id, "observableParameters")
    noise_fills <- petab_fills(meas, id, "noiseParameters")

    f_expr <- petab_fill_placeholders(obs$observableFormula[i], id,
                                      "observable", obs_fills)
    formula <- stats::as.formula(paste("~", f_expr))

    transform <- if ("observableTransformation" %in% names(obs) &&
                     !is.na(obs$observableTransformation[i])) {
      obs$observableTransformation[i]
    } else "lin"

    noise <- NULL
    if ("noiseFormula" %in% names(obs) && !is.na(obs$noiseFormula[i])) {
      n_expr <- petab_fill_placeholders(as.character(obs$noiseFormula[i]), id,
                                        "noise", noise_fills)
      # In a noise formula the observableId stands for the prediction.
      n_expr <- gsub(paste0("\\b", id, "\\b"), "pred", n_expr, perl = TRUE)
      num <- suppressWarnings(as.numeric(n_expr))
      noise <- if (!is.na(num)) num else stats::as.formula(paste("~", n_expr))
    }
    out[[id]] <- qsp_observable(formula, transform = transform, noise = noise)
  }
  out
}

# Map the parameter table onto start / lower / upper / scale and fixed values.
petab_parameters <- function(par) {
  req <- c("parameterId", "estimate", "nominalValue")
  miss <- setdiff(req, names(par))
  if (length(miss)) {
    stop("read_petab(): parameter table is missing column(s): ",
         paste(miss, collapse = ", "), ".", call. = FALSE)
  }
  if (any(grepl("Prior", names(par)))) {
    warning("read_petab(): PEtab priors are ignored (no prior support yet).",
            call. = FALSE)
  }
  est <- as.integer(par$estimate) == 1L
  ids <- par$parameterId
  nominal <- as.numeric(par$nominalValue)

  scale_raw <- if ("parameterScale" %in% names(par)) {
    par$parameterScale
  } else rep("lin", nrow(par))
  scale_map <- c(lin = "linear", log = "log", log10 = "log")
  scale_all <- unname(scale_map[scale_raw])
  if (any(is.na(scale_all[est]))) {
    stop("read_petab(): unknown parameterScale; expected lin, log or log10.",
         call. = FALSE)
  }

  mk <- function(x, i) stats::setNames(x[i], ids[i])
  list(
    start = mk(nominal, est),
    lower = if ("lowerBound" %in% names(par)) mk(as.numeric(par$lowerBound), est),
    upper = if ("upperBound" %in% names(par)) mk(as.numeric(par$upperBound), est),
    scale = mk(scale_all, est),
    fixed = if (any(!est)) mk(nominal, !est) else NULL
  )
}

# Per-condition `values`: numeric condition-table cells become overrides; NaN
# or empty keeps the model value; a cell naming another parameter is an error.
petab_conditions <- function(cond, meas) {
  if (is.null(cond) || !nrow(cond)) return(NULL)
  if (!"conditionId" %in% names(cond)) {
    stop("read_petab(): condition table needs a conditionId column.",
         call. = FALSE)
  }
  override <- setdiff(names(cond), c("conditionId", "conditionName"))
  out <- list()
  for (i in seq_len(nrow(cond))) {
    cid <- cond$conditionId[i]
    vals <- numeric(0)
    for (col in override) {
      raw <- cond[[col]][i]
      if (is.na(raw)) next  # empty or NaN: keep the model value
      num <- suppressWarnings(as.numeric(raw))
      if (is.na(num)) {
        stop("read_petab(): condition '", cid, "' sets '", col, "' to '", raw,
             "'; parameter-valued condition cells are not yet supported.",
             call. = FALSE)
      }
      vals[col] <- num
    }
    if (length(vals)) out[[cid]] <- list(values = vals)
  }
  out <- out[names(out) %in% unique(meas$simulationConditionId)]
  if (length(out)) out else NULL
}
