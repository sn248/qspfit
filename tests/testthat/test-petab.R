# read_petab(): import a PEtab v1 problem as a qsp_problem.

mo <- qsp_model(example_sbml("sbmlsimple"))
truth <- c(veq_kon = 1e6, vcat_kcat = 0.1)

# Write a complete PEtab v1 problem into `dir`, returning the YAML path.
write_petab <- function(dir, measurements, parameters, conditions,
                        observables, yaml = NULL) {
  wt <- function(x, f) utils::write.table(
    x, file.path(dir, f), sep = "\t", quote = FALSE, row.names = FALSE, na = "")
  file.copy(example_sbml("sbmlsimple"), file.path(dir, "model.xml"))
  wt(observables, "observables.tsv")
  wt(measurements, "measurements.tsv")
  wt(conditions, "conditions.tsv")
  wt(parameters, "parameters.tsv")
  y <- yaml %||% paste(
    "format_version: 1",
    "parameter_file: parameters.tsv",
    "problems:",
    "  - sbml_files:",
    "      - model.xml",
    "    condition_files:",
    "      - conditions.tsv",
    "    measurement_files:",
    "      - measurements.tsv",
    "    observable_files:",
    "      - observables.tsv",
    sep = "\n")
  writeLines(y, file.path(dir, "petab.yaml"))
  file.path(dir, "petab.yaml")
}

`%||%` <- function(x, y) if (is.null(x)) y else x

# A standard small problem: two proportional-noise observables (P and ES)
# sharing one noise sd `sigma_P`, veq_koff fixed at its model value.
standard_problem <- function(dir, seed = 11, sd_true = 0.08) {
  times <- seq(2, 50, by = 2)
  sim <- qsp_simulate(mo, c(0, times), values = truth)[-1, ]
  set.seed(seed)
  prop <- function(x) x * (1 + stats::rnorm(length(x), 0, sd_true))
  meas <- rbind(
    data.frame(observableId = "obs_P", simulationConditionId = "c1",
               time = times, measurement = prop(sim$P),
               noiseParameters = "sigma_P", stringsAsFactors = FALSE),
    data.frame(observableId = "obs_ES", simulationConditionId = "c1",
               time = times, measurement = prop(sim$ES),
               noiseParameters = "sigma_P", stringsAsFactors = FALSE))
  meas <- meas[meas$measurement > 0, ]
  observables <- data.frame(
    observableId = c("obs_P", "obs_ES"),
    observableFormula = c("P", "ES"),
    observableTransformation = c("lin", "lin"),
    noiseFormula = c("noiseParameter1_obs_P * obs_P",
                     "noiseParameter1_obs_ES * obs_ES"),
    noiseDistribution = c("normal", "normal"), stringsAsFactors = FALSE)
  koff <- unname(mo$parameters[["veq_koff"]])
  parameters <- data.frame(
    parameterId = c("veq_kon", "vcat_kcat", "sigma_P", "veq_koff"),
    parameterScale = c("log10", "log10", "lin", "lin"),
    lowerBound = c(1e3, 1e-3, 1e-3, NA),
    upperBound = c(1e9, 1e3, 1e1, NA),
    nominalValue = c(3e5, 0.3, 0.15, koff),
    estimate = c(1, 1, 1, 0), stringsAsFactors = FALSE)
  conditions <- data.frame(conditionId = "c1", stringsAsFactors = FALSE)
  write_petab(dir, meas, parameters, conditions, observables)
}

test_that("read_petab() builds a qsp_problem with the right pieces", {
  skip_if_not_installed("yaml")
  dir <- withr::local_tempdir()
  prob <- read_petab(standard_problem(dir))
  expect_true(S7::S7_inherits(prob, qsp_problem))
  expect_setequal(names(prob@observables), c("obs_P", "obs_ES"))
  # sigma_P is an estimated observable parameter; veq_koff is fixed.
  expect_true("sigma_P" %in% prob@spec$name)
  expect_true("veq_koff" %in% names(prob@fixed))
  expect_false("veq_koff" %in% prob@spec$name)
  expect_identical(unique(prob@data$experiment), "c1")
})

test_that("a PEtab problem fits under the -2 log-likelihood", {
  skip_if_not_installed("yaml")
  dir <- withr::local_tempdir()
  prob <- read_petab(standard_problem(dir))
  fit <- qsp_fit(prob, method = c("cmaes", "nelder-mead"), seed = 1)
  expect_identical(fit$objective_type, "-2 log-likelihood")
  expect_equal(coef(fit)[c("veq_kon", "vcat_kcat")], truth, tolerance = 0.2)
  expect_true(is.finite(fit$se[["sigma_P"]]))
})

test_that("read_petab() rejects unsupported versions and features", {
  skip_if_not_installed("yaml")
  dir <- withr::local_tempdir()
  standard_problem(dir)
  # overwrite the yaml with an unsupported version
  writeLines(paste(c("format_version: 2",
                     "parameter_file: parameters.tsv",
                     "problems:",
                     "  - sbml_files: [model.xml]",
                     "    condition_files: [conditions.tsv]",
                     "    measurement_files: [measurements.tsv]",
                     "    observable_files: [observables.tsv]"),
                   collapse = "\n"), file.path(dir, "petab.yaml"))
  expect_error(read_petab(file.path(dir, "petab.yaml")), "format_version 1")
})

test_that("read_petab() rejects preequilibration and parameter-valued conditions", {
  skip_if_not_installed("yaml")
  # preequilibration
  dir <- withr::local_tempdir()
  yaml_path <- standard_problem(dir)
  m <- utils::read.delim(file.path(dir, "measurements.tsv"), sep = "\t",
                         check.names = FALSE, stringsAsFactors = FALSE)
  m$preequilibrationConditionId <- "c1"
  utils::write.table(m, file.path(dir, "measurements.tsv"), sep = "\t",
                     quote = FALSE, row.names = FALSE, na = "")
  expect_error(read_petab(yaml_path), "preequilibration")

  # a condition cell that names another parameter
  dir2 <- withr::local_tempdir()
  yaml2 <- standard_problem(dir2)
  cond <- data.frame(conditionId = "c1", veq_kon = "some_par",
                     stringsAsFactors = FALSE)
  utils::write.table(cond, file.path(dir2, "conditions.tsv"), sep = "\t",
                     quote = FALSE, row.names = FALSE, na = "")
  expect_error(read_petab(yaml2), "parameter-valued")
})
