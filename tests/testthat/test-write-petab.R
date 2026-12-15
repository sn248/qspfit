# write_petab(): export a qsp_problem / qspfit as a PEtab v1 problem, and read
# it back. (`write_petab` here is the package function; the local helper of the
# same name in test-petab.R is scoped to that file.)

skip_if_not_installed("yaml")

mo <- qsp_model(example_sbml("sbmlsimple"))
truth <- c(veq_kon = 1e6, vcat_kcat = 0.1)
times <- seq(5, 50, by = 5)
start <- c(veq_kon = 3e5, vcat_kcat = 0.3)

test_that("write_petab() writes all PEtab files", {
  obs <- simulated_data(mo, truth, times, c("P", "ES"))
  prob <- qsp_problem(mo, obs, start = start)
  dir <- tempfile("petab")
  y <- write_petab(prob, dir)

  expect_true(file.exists(y))
  for (f in c("model.xml", "observables.tsv", "measurements.tsv",
              "conditions.tsv", "parameters.tsv")) {
    expect_true(file.exists(file.path(dir, f)), info = f)
  }
  meas <- read.delim(file.path(dir, "measurements.tsv"))
  expect_setequal(names(meas),
                  c("observableId", "simulationConditionId", "measurement",
                    "time"))
  expect_equal(nrow(meas), nrow(prob@data))
  pars <- read.delim(file.path(dir, "parameters.tsv"))
  expect_setequal(pars$parameterId, c("veq_kon", "vcat_kcat"))
  expect_true(all(pars$estimate == 1))
})

test_that("a problem survives a write_petab() / read_petab() round-trip", {
  obs <- simulated_data(mo, truth, times, c("P", "ES"))
  prob <- qsp_problem(mo, obs, start = start, scale = c(veq_kon = "log",
                                                        vcat_kcat = "linear"))
  dir <- tempfile("petab")
  y <- write_petab(prob, dir)
  back <- read_petab(y)

  expect_s3_class(back@spec, "data.frame")
  # Same estimated parameters, start values, bounds and scale.
  expect_setequal(back@spec$name, prob@spec$name)
  o <- match(prob@spec$name, back@spec$name)
  expect_equal(back@spec$start[o], prob@spec$start)
  expect_equal(back@spec$scale[o], prob@spec$scale)
  # Same observables (as formulas) and the same number of measurements.
  expect_setequal(names(back@observables), names(prob@observables))
  expect_equal(nrow(back@data), nrow(prob@data))
  f_back <- paste(deparse(back@observables$P@formula), collapse = "")
  expect_equal(f_back, "~P")
})

test_that("a log transform and fixed parameters round-trip", {
  obs <- simulated_data(mo, truth, times, "P")
  koff <- unname(mo$parameters[["veq_koff"]])
  prob <- qsp_problem(mo, obs, start = start, error = "log",
                      fixed = c(veq_koff = koff))
  dir <- tempfile("petab")
  obs_tab <- {
    write_petab(prob, dir)
    read.delim(file.path(dir, "observables.tsv"))
  }
  expect_equal(obs_tab$observableTransformation[obs_tab$observableId == "P"],
               "log")
  pars <- read.delim(file.path(dir, "parameters.tsv"))
  expect_equal(pars$estimate[pars$parameterId == "veq_koff"], 0)
  expect_equal(pars$nominalValue[pars$parameterId == "veq_koff"], koff)

  back <- read_petab(file.path(dir, "problem.yaml"))
  expect_equal(unname(back@fixed[["veq_koff"]]), koff)
  expect_equal(back@observables$P@transform, "log")
})

test_that("non-unit weights become per-row noise parameters", {
  sim <- qsp_simulate(mo, c(0, times), values = truth)[-1, ]
  d <- data.frame(experiment = "1", time = times, name = "P", value = sim$P,
                  weight = seq_len(length(times)))
  prob <- qsp_problem(mo, d, start = start)
  dir <- tempfile("petab")
  write_petab(prob, dir)

  obs_tab <- read.delim(file.path(dir, "observables.tsv"))
  expect_equal(obs_tab$noiseFormula[obs_tab$observableId == "P"],
               "noiseParameter1_P")
  meas <- read.delim(file.path(dir, "measurements.tsv"))
  expect_true("noiseParameters" %in% names(meas))
  expect_equal(meas$noiseParameters, 1 / sqrt(d$weight), tolerance = 1e-10)
})

test_that("a fit writes its estimates as the nominal values", {
  obs <- simulated_data(mo, truth, times, "P")
  fit <- qsp_fit(mo, obs, start = start, method = c("cmaes", "nelder-mead"),
                 error = "log", se = FALSE, seed = 1)
  dir <- tempfile("petab")
  write_petab(fit, dir)
  pars <- read.delim(file.path(dir, "parameters.tsv"))
  est <- stats::setNames(pars$nominalValue, pars$parameterId)
  expect_equal(est[names(coef(fit))], coef(fit), tolerance = 1e-8)
})

test_that("write_petab() needs an SBML-sourced model", {
  code <- tempfile(fileext = ".R")
  utils::capture.output(
    r2sbml::convertReactions(example_sbml("sbmlsimple"), code, format = "R"))
  m_r <- qsp_model(code)
  obs <- simulated_data(m_r, truth, times, "P")
  prob <- qsp_problem(m_r, obs, start = start)
  expect_error(write_petab(prob, tempfile("petab")), "SBML")
})

test_that("conditions with dosing events warn but still write overrides", {
  obs <- simulated_data(mo, truth, times, "P")
  ev <- list(data = data.frame(var = "P", time = 10, value = 1,
                               method = "add"))
  prob <- qsp_problem(mo, obs, start = start,
                      conditions = list(`1` = list(values = c(veq_koff = 0.1),
                                                   events = ev)))
  dir <- tempfile("petab")
  expect_warning(write_petab(prob, dir), "events")
  cond <- read.delim(file.path(dir, "conditions.tsv"))
  expect_true("veq_koff" %in% names(cond))
  expect_equal(cond$veq_koff[cond$conditionId == "1"], 0.1)
})

test_that("petablint validates the written problem", {
  skip_if(Sys.which("petablint") == "", "petablint not installed")
  obs <- simulated_data(mo, truth, times, c("P", "ES"))
  # PEtab needs finite bounds (positive lower on the log scale), so give them.
  prob <- qsp_problem(mo, obs, start = start,
                      lower = c(veq_kon = 1e3, vcat_kcat = 1e-3),
                      upper = c(veq_kon = 1e9, vcat_kcat = 10))
  dir <- tempfile("petab")
  y <- write_petab(prob, dir)
  status <- system2("petablint", c("-y", shQuote(y)),
                    stdout = TRUE, stderr = TRUE)
  expect_equal(attr(status, "status") %||% 0L, 0L)
})
