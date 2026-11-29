# Bring observed data into long form and check it against the model.
#
# Long form: columns `time`, `name`, `value`, and optionally `weight` and
# `experiment`. Wide form: a `time` column, an optional `experiment` column
# and one column per observed variable.
prepare_data <- function(data, model, observable_names = character(0)) {
  if (!is.data.frame(data)) {
    stop("`data` must be a data frame.", call. = FALSE)
  }
  data <- as.data.frame(data, stringsAsFactors = FALSE)
  # Accept PEtab measurement-table column names as aliases, so a PEtab table
  # can be fitted directly: observableId -> name, simulationConditionId ->
  # experiment, measurement -> value. Only rename when the target is absent.
  aliases <- c(observableId = "name", simulationConditionId = "experiment",
               measurement = "value")
  for (from in names(aliases)) {
    to <- aliases[[from]]
    if (from %in% names(data) && !to %in% names(data)) {
      names(data)[names(data) == from] <- to
    }
  }
  # Grouping ids carried through to fit$data (e.g. for plotting), never
  # treated as observation columns.
  passthrough <- c("replicateId", "datasetId")
  if (!"time" %in% names(data)) {
    stop("`data` must have a `time` column.", call. = FALSE)
  }
  if (!"experiment" %in% names(data)) data$experiment <- "1"
  data$experiment <- as.character(data$experiment)

  if (!all(c("name", "value") %in% names(data))) {
    obs_cols <- setdiff(names(data), c("time", "experiment", "weight",
                                       passthrough))
    if (!length(obs_cols)) {
      stop("`data` has no observation columns.", call. = FALSE)
    }
    data <- do.call(rbind, lapply(obs_cols, function(col) {
      data.frame(experiment = data$experiment, time = data$time, name = col,
                 value = data[[col]], weight = 1, stringsAsFactors = FALSE)
    }))
  }
  if (!"weight" %in% names(data)) data$weight <- 1

  keep_extra <- intersect(passthrough, names(data))
  data <- data[, c("experiment", "time", "name", "value", "weight", keep_extra)]
  data$name <- as.character(data$name)
  data$time <- as.numeric(data$time)
  data$value <- as.numeric(data$value)
  data$weight <- as.numeric(data$weight)
  data <- data[!is.na(data$value) & !is.na(data$time), , drop = FALSE]
  if (!nrow(data)) stop("`data` has no non-missing observations.", call. = FALSE)
  if (any(!is.finite(data$weight) | data$weight < 0)) {
    stop("Weights must be finite and non-negative.", call. = FALSE)
  }

  observable <- c(names(model$init), model$outputs, observable_names)
  unknown <- setdiff(unique(data$name), observable)
  if (length(unknown)) {
    stop("Observed variables not in the model and without an observable: ",
         paste(unknown, collapse = ", "),
         ". The model's states and outputs are: ",
         paste(c(names(model$init), model$outputs), collapse = ", "),
         ". Map other names with `observables`.", call. = FALSE)
  }

  data <- data[order(data$experiment, data$time, data$name), , drop = FALSE]
  rownames(data) <- NULL
  data
}

# Check `conditions`, a list named by experiment. Each element is a list
# with an optional `values` (named numeric overrides) and any further
# arguments for qsp_simulate(), such as `events`.
prepare_conditions <- function(conditions, data, model) {
  experiments <- unique(data$experiment)
  if (is.null(conditions)) conditions <- list()
  if (!is.list(conditions) || (length(conditions) && is.null(names(conditions)))) {
    stop("`conditions` must be a list named by experiment.", call. = FALSE)
  }
  unknown <- setdiff(names(conditions), experiments)
  if (length(unknown)) {
    stop("`conditions` names experiments not in the data: ",
         paste(unknown, collapse = ", "), call. = FALSE)
  }
  out <- lapply(experiments, function(ex) {
    cond <- conditions[[ex]]
    if (is.null(cond)) cond <- list()
    if (!is.null(cond$values)) apply_values(model, cond$values)
    cond
  })
  names(out) <- experiments
  out
}
