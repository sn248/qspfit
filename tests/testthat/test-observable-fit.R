# Wiring of qsp_observable() into qsp_fit(): the output-to-observation map.

mo <- qsp_model(example_sbml("sbmlsimple"))
truth <- c(veq_kon = 1e6, vcat_kcat = 0.1)
times <- seq(5, 50, by = 5)
start <- c(veq_kon = 3e5, vcat_kcat = 0.3)

test_that("identity observables leave the fit unchanged", {
  obs <- simulated_data(mo, truth, times, c("P", "ES"))
  f0 <- qsp_fit(mo, obs, start = start, method = "nelder-mead",
                error = "log", seed = 1, se = FALSE)
  f1 <- qsp_fit(mo, obs, start = start, method = "nelder-mead",
                error = "log", seed = 1, se = FALSE,
                observables = list(P = qsp_observable(~ P),
                                   ES = qsp_observable(~ ES)))
  expect_equal(coef(f1), coef(f0))
})

test_that("a composite observable recovers the parameters", {
  sim <- qsp_simulate(mo, c(0, times), values = truth)[-1, ]
  d <- data.frame(time = times, total = sim$ES + sim$P, ES = sim$ES)
  fit <- qsp_fit(mo, d, start = start,
                 observables = list(total = qsp_observable(~ ES + P)),
                 method = c("cmaes", "nelder-mead"), error = "log",
                 seed = 1, se = FALSE)
  expect_equal(coef(fit), truth, tolerance = 1e-2)
})

test_that("an estimated scale factor is recovered alongside the parameters", {
  scale_true <- 2.5
  sim <- qsp_simulate(mo, c(0, times), values = truth)[-1, ]
  d <- data.frame(time = times, Pobs = scale_true * sim$P)
  fit <- qsp_fit(mo, d, start = c(start, scale_P = 1),
                 observables = list(Pobs = qsp_observable(~ scale_P * P)),
                 method = c("cmaes", "nelder-mead"), error = "log",
                 seed = 1, se = FALSE)
  expect_equal(coef(fit)[["scale_P"]], scale_true, tolerance = 2e-2)
  expect_equal(coef(fit)[c("veq_kon", "vcat_kcat")], truth, tolerance = 2e-2)
})

test_that("observable parameters get standard errors", {
  scale_true <- 2.5
  sim <- qsp_simulate(mo, c(0, times), values = truth)[-1, ]
  d <- data.frame(time = times, Pobs = scale_true * sim$P)
  fit <- qsp_fit(mo, d, start = c(start, scale_P = 1),
                 observables = list(Pobs = qsp_observable(~ scale_P * P)),
                 method = c("cmaes", "nelder-mead"), error = "log", seed = 1)
  expect_true("scale_P" %in% names(fit$se))
  expect_true(is.finite(fit$se[["scale_P"]]))
})

test_that("qsp_fit guards and validates observables", {
  obs <- simulated_data(mo, truth, times, "P")
  # transform / noise not yet wired into the objective
  expect_error(
    qsp_fit(mo, obs, start = start,
            observables = list(P = qsp_observable(~ P, transform = "log"))),
    "not wired")
  # an observable naming a quantity that is not in the data
  expect_error(
    qsp_fit(mo, obs, start = start,
            observables = list(Q = qsp_observable(~ P))),
    "not in the data")
  # a missing start value for an observable parameter
  d <- data.frame(time = times, Pobs = obs$P)
  expect_error(
    qsp_fit(mo, d, start = start,
            observables = list(Pobs = qsp_observable(~ scale_P * P))),
    "need a start value")
})
