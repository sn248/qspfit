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
  # predict()/plot() can recover the composite observable's curve.
  p <- stats::predict(fit, times = times)
  expect_true("total" %in% names(p))
  expect_equal(p$total, p$ES + p$P)
  expect_silent({
    grDevices::pdf(NULL)
    on.exit(grDevices::dev.off())
    plot(fit)
  })
})

test_that("predict() applies an observable's parameters", {
  scale_true <- 2.5
  sim <- qsp_simulate(mo, c(0, times), values = truth)[-1, ]
  d <- data.frame(time = times, Pobs = scale_true * sim$P)
  fit <- qsp_fit(mo, d, start = c(start, scale_P = 1),
                 observables = list(Pobs = qsp_observable(~ scale_P * P)),
                 method = c("cmaes", "nelder-mead"), error = "log",
                 seed = 1, se = FALSE)
  p <- stats::predict(fit, times = times)
  expect_true("Pobs" %in% names(p))
  expect_equal(p$Pobs, coef(fit)[["scale_P"]] * p$P)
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

test_that("an observable transform matches the equivalent error shortcut", {
  obs <- simulated_data(mo, truth, times, "P")
  f_err <- qsp_fit(mo, obs, start = start, method = "nelder-mead",
                   error = "log", seed = 1, se = FALSE)
  f_tr <- qsp_fit(mo, obs, start = start, method = "nelder-mead",
                  error = "ls", seed = 1, se = FALSE,
                  observables = list(P = qsp_observable(~ P, transform = "log")))
  expect_equal(coef(f_tr), coef(f_err))
})

test_that("an estimated noise sd is recovered under a -2 log-likelihood", {
  dense <- seq(2, 50, by = 2)
  sim <- qsp_simulate(mo, c(0, dense), values = truth)[-1, ]
  sd_true <- 0.08
  set.seed(11)
  # Proportional noise on both observed states, sharing one noise sd `b`.
  d <- data.frame(
    time = dense,
    P = sim$P * (1 + stats::rnorm(nrow(sim), 0, sd_true)),
    ES = sim$ES * (1 + stats::rnorm(nrow(sim), 0, sd_true)))
  d <- d[d$P > 0 & d$ES > 0, ]
  fit <- qsp_fit(mo, d, start = c(start, b = 0.15),
                 observables = list(P = qsp_observable(~ P, noise = ~ b * pred),
                                    ES = qsp_observable(~ ES, noise = ~ b * pred)),
                 method = c("cmaes", "nelder-mead"), seed = 1)
  expect_identical(fit$objective_type, "-2 log-likelihood")
  expect_equal(coef(fit)[["b"]], sd_true, tolerance = 0.4)
  # loose: a single noisy realisation, parameters only approximately recovered
  expect_equal(coef(fit)[c("veq_kon", "vcat_kcat")], truth, tolerance = 0.2)
  expect_true(is.finite(fit$se[["b"]]))
  s <- summary(fit)
  expect_true(is.finite(s$aic) && is.finite(s$bic))
})

test_that("the objective element includes the log-variance term", {
  obs <- simulated_data(mo, truth, times, "P")
  obs$P <- obs$P * rep(c(0.95, 1.05), length.out = nrow(obs))
  fit <- qsp_fit(mo, obs, start = c(start, b = 0.15),
                 observables = list(P = qsp_observable(~ P, noise = ~ b * pred)),
                 method = "nelder-mead", se = FALSE)
  expect_equal(fit$objective(coef(fit)), fit$value)
  # Without that term, a larger noise sd always looks better.
  worse <- coef(fit)
  worse[["b"]] <- 10 * worse[["b"]]
  expect_gt(fit$objective(worse), fit$value)

  skip_if_not_installed("jsonlite")
  f <- withr::local_tempfile(fileext = ".json")
  write_qspfit(fit, f)
  fit2 <- read_qspfit(f)
  expect_equal(fit2$objective(coef(fit2)), fit2$value)
})

test_that("qsp_fit guards observable and objective combinations", {
  obs <- simulated_data(mo, truth, times, "P")
  # an observable naming a quantity not in the data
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
  # custom / relative error cannot combine with transforms or noise
  expect_error(
    qsp_fit(mo, obs, start = start, error = "relative",
            observables = list(P = qsp_observable(~ P, transform = "log"))),
    "relative")
  expect_error(
    qsp_fit(mo, obs, start = c(start, s = 0.1), error = function(o, p, d) o - p,
            observables = list(P = qsp_observable(~ P, noise = ~ s))),
    "custom")
  # mixing a noise-model observable with a weight-based one
  es <- simulated_data(mo, truth, times, "ES")$ES
  d2 <- data.frame(time = times, P = obs$P, ES = es)
  expect_error(
    qsp_fit(mo, d2, start = c(start, s = 0.1),
            observables = list(P = qsp_observable(~ P, noise = ~ s))),
    "every observable a noise model")
  # a weight alongside a noise model
  dw <- data.frame(experiment = "1", time = times, name = "P",
                   value = obs$P, weight = 2)
  expect_error(
    qsp_fit(mo, dw, start = c(start, s = 0.1),
            observables = list(P = qsp_observable(~ P, noise = ~ s))),
    "supersedes")
})
