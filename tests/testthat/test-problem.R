# qsp_problem(): the structured container, and qsp_fit() on a problem.

mo <- qsp_model(example_sbml("sbmlsimple"))
truth <- c(veq_kon = 1e6, vcat_kcat = 0.1)
times <- seq(5, 50, by = 5)
start <- c(veq_kon = 3e5, vcat_kcat = 0.3)

test_that("qsp_problem() builds a validated container", {
  obs <- simulated_data(mo, truth, times, c("P", "ES"))
  prob <- qsp_problem(mo, obs, start = start)
  expect_true(S7::S7_inherits(prob, qsp_problem))
  expect_identical(sort(unique(prob@data$name)), c("ES", "P"))
  expect_identical(prob@spec$name, c("veq_kon", "vcat_kcat"))
  expect_identical(names(prob@observables), c("ES", "P"))
  expect_output(print(prob), "<qsp_problem>")
})

test_that("fitting a problem equals fitting its parts", {
  obs <- simulated_data(mo, truth, times, "P")
  f_parts <- qsp_fit(mo, obs, start = start, method = "nelder-mead",
                     error = "log", seed = 1, se = FALSE)
  prob <- qsp_problem(mo, obs, start = start, error = "log")
  f_prob <- qsp_fit(prob, method = "nelder-mead", seed = 1, se = FALSE)
  expect_equal(coef(f_prob), coef(f_parts))
  expect_equal(f_prob$value, f_parts$value)
})

test_that("a problem carries observables through to predict()", {
  sim <- qsp_simulate(mo, c(0, times), values = truth)[-1, ]
  d <- data.frame(time = times, total = sim$ES + sim$P, ES = sim$ES)
  prob <- qsp_problem(mo, d, start = start, error = "log",
                      observables = list(total = qsp_observable(~ ES + P)))
  fit <- qsp_fit(prob, method = c("cmaes", "nelder-mead"), seed = 1, se = FALSE)
  expect_equal(coef(fit), truth, tolerance = 1e-2)
  p <- stats::predict(fit, times = times)
  expect_equal(p$total, p$ES + p$P)
})

test_that("qsp_fit() rejects problem-defining args alongside a problem", {
  obs <- simulated_data(mo, truth, times, "P")
  prob <- qsp_problem(mo, obs, start = start)
  expect_error(qsp_fit(prob, data = obs), "already carries")
  expect_error(qsp_fit(prob, start = start), "already carries")
  expect_error(
    qsp_fit(prob, observables = list(P = qsp_observable(~ P))),
    "already carries")
})

test_that("qsp_problem() validates names and parameters at construction", {
  obs <- simulated_data(mo, truth, times, "P")
  # an observed name that is neither a model quantity nor an observable
  d <- data.frame(time = times, Pobs = obs$P)
  expect_error(qsp_problem(mo, d, start = start), "not in the model")
  # an observable parameter without a start value
  expect_error(
    qsp_problem(mo, d, start = start,
                observables = list(Pobs = qsp_observable(~ scale_P * P))),
    "need a start value")
  # bounds that do not bracket the start
  expect_error(
    qsp_problem(mo, obs, start = start, upper = c(veq_kon = 1e4)),
    "outside their bounds")
})
