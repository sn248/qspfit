# prepare_data(): PEtab column aliases and grouping-id passthrough (§3).

mo <- qsp_model(example_sbml("sbmlsimple"))
truth <- c(veq_kon = 1e6, vcat_kcat = 0.1)
times <- seq(5, 50, by = 5)
start <- c(veq_kon = 3e5, vcat_kcat = 0.3)

test_that("PEtab measurement-table column names are accepted as aliases", {
  sim <- qsp_simulate(mo, c(0, times), values = truth)[-1, ]
  petab <- data.frame(
    observableId = "P",
    simulationConditionId = "c1",
    time = times,
    measurement = sim$P,
    replicateId = 1L,
    datasetId = "d1")
  fit <- qsp_fit(mo, petab, start = start, method = "nelder-mead",
                 error = "log", seed = 1, se = FALSE)
  expect_equal(coef(fit), truth, tolerance = 1e-2)
  expect_identical(unique(fit$data$experiment), "c1")
  # grouping ids are carried through to fit$data
  expect_true(all(c("replicateId", "datasetId") %in% names(fit$data)))
  expect_identical(unique(fit$data$datasetId), "d1")
})

test_that("an existing target column is not overwritten by its alias", {
  sim <- qsp_simulate(mo, c(0, times), values = truth)[-1, ]
  d <- data.frame(time = times, name = "P", value = sim$P,
                  observableId = "ES")  # ignored: `name` already present
  prob <- qsp_problem(mo, d, start = start)
  expect_identical(unique(prob@data$name), "P")
  expect_false("observableId" %in% names(prob@data))
})

test_that("grouping ids are not mistaken for wide-form observation columns", {
  sim <- qsp_simulate(mo, c(0, times), values = truth)[-1, ]
  wide <- data.frame(time = times, P = sim$P, replicateId = 1L)
  prob <- qsp_problem(mo, wide, start = start)
  expect_identical(unique(prob@data$name), "P")  # not c("P", "replicateId")
})
