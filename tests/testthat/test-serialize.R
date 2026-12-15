# Plain-data result objects: write_qspfit() / read_qspfit() round-trips.

skip_if_not_installed("jsonlite")

mo <- qsp_model(example_sbml("sbmlsimple"))
truth <- c(veq_kon = 1e6, vcat_kcat = 0.1)
times <- seq(5, 50, by = 5)
start <- c(veq_kon = 3e5, vcat_kcat = 0.3)

roundtrip <- function(fit, model = NULL) {
  f <- tempfile(fileext = ".json")
  write_qspfit(fit, f)
  read_qspfit(f, model = model)
}

test_that("a least-squares fit round-trips through JSON", {
  obs <- simulated_data(mo, truth, times, c("P", "ES"))
  fit <- qsp_fit(mo, obs, start = start, method = "nelder-mead",
                 error = "log", seed = 1)
  fit2 <- roundtrip(fit)

  expect_s3_class(fit2, "qspfit")
  expect_equal(coef(fit2), coef(fit))
  expect_equal(vcov(fit2), vcov(fit))
  expect_equal(fitted(fit2), fitted(fit))
  expect_equal(residuals(fit2), residuals(fit))
  expect_equal(summary(fit2)$table, summary(fit)$table)
  expect_equal(fit2$value, fit$value)
  expect_equal(fit2$objective_type, fit$objective_type)
  expect_equal(fit2$ci, fit$ci)
})

test_that("the literal fromJSON(toJSON(.)) form reproduces the accessors", {
  obs <- simulated_data(mo, truth, times, "P")
  fit <- qsp_fit(mo, obs, start = start, method = "nelder-mead",
                 error = "log", seed = 1)
  d <- jsonlite::fromJSON(jsonlite::toJSON(fit_to_data(fit), auto_unbox = TRUE,
                                           digits = NA, na = "null"),
                          simplifyVector = TRUE, simplifyDataFrame = TRUE,
                          simplifyMatrix = TRUE)
  fit2 <- fit_from_data(d)
  expect_equal(coef(fit2), coef(fit))
  expect_equal(vcov(fit2), vcov(fit))
  expect_equal(summary(fit2)$table, summary(fit)$table)
  expect_equal(fitted(fit2), fitted(fit))
})

test_that("a reloaded fit can predict and plot once its model is rebuilt", {
  obs <- simulated_data(mo, truth, times, "P")
  fit <- qsp_fit(mo, obs, start = start, method = "nelder-mead",
                 error = "log", se = FALSE, seed = 1)
  # The model's SBML file (system.file) is still reachable, so read_qspfit()
  # rebuilds the model and predict() works without re-attaching one.
  fit2 <- roundtrip(fit)
  expect_false(is.null(fit2$model))
  expect_equal(stats::predict(fit2, times = times)$P,
               stats::predict(fit, times = times)$P)
  expect_silent({
    grDevices::pdf(NULL)
    on.exit(grDevices::dev.off())
    plot(fit2)
  })
})

test_that("a data-only reload errors on predict until a model is attached", {
  obs <- simulated_data(mo, truth, times, "P")
  fit <- qsp_fit(mo, obs, start = start, method = "nelder-mead",
                 error = "log", se = FALSE, seed = 1)
  f <- tempfile(fileext = ".json")
  write_qspfit(fit, f)
  # Make the model unreachable: blank out the stored source pointer.
  d <- jsonlite::read_json(f, simplifyVector = TRUE, simplifyDataFrame = TRUE,
                           simplifyMatrix = TRUE)
  d$model$file <- "/no/such/model.xml"
  d$model$code <- NULL
  fit2 <- fit_from_data(d)
  expect_null(fit2$model)
  expect_error(stats::predict(fit2), "no model attached")
  expect_error(fit2$objective(coef(fit2)), "no model is attached")

  fit3 <- attach_model(fit2, mo)
  expect_equal(stats::predict(fit3, times = times)$P,
               stats::predict(fit, times = times)$P)
  expect_true(is.finite(fit3$objective(coef(fit3))))
})

test_that("a composite observable with a noise model round-trips", {
  sim <- qsp_simulate(mo, c(0, times), values = truth)[-1, ]
  set.seed(7)
  total <- (sim$ES + sim$P) * (1 + stats::rnorm(length(times), 0, 0.08))
  d <- data.frame(time = times, total = total)
  # The −2 log-likelihood objective (sigma estimated); its standard errors can
  # be singular here, which is not what this test is about.
  fit <- suppressWarnings(
    qsp_fit(mo, d, start = c(start, sigma = 0.1),
            observables = list(total = qsp_observable(
              ~ ES + P, noise = ~ sigma * pred)),
            method = c("cmaes", "nelder-mead"), seed = 1))
  fit2 <- roundtrip(fit)

  expect_equal(fit2$objective_type, "-2 log-likelihood")
  expect_equal(coef(fit2), coef(fit))
  expect_equal(vcov(fit2), vcov(fit))
  # The observable (formula and noise) is reconstructed, not just its numbers.
  o <- fit2$observables$total
  expect_true(S7::S7_inherits(o, qsp_observable))
  expect_equal(paste(deparse(o@formula), collapse = ""), "~ES + P")
  expect_true(inherits(o@noise, "formula"))
  expect_true("sigma" %in% fit2$obs_pars)
  expect_equal(summary(fit2)$aic, summary(fit)$aic)
})
