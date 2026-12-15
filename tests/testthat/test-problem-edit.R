# Fixed parameters and the problem-editing helpers.

mo <- qsp_model(example_sbml("sbmlsimple"))
truth <- c(veq_kon = 1e6, vcat_kcat = 0.1)
times <- seq(5, 50, by = 5)
start <- c(veq_kon = 3e5, vcat_kcat = 0.3)

test_that("a fixed parameter is held at its value and the rest are fitted", {
  obs <- simulated_data(mo, truth, times, "P")
  prob <- qsp_problem(mo, obs, start = start, error = "log")
  p2 <- fix_parameters(prob, c(veq_kon = 1e6))
  expect_identical(p2@spec$name, "vcat_kcat")
  expect_equal(unname(p2@fixed), 1e6)
  fit <- qsp_fit(p2, method = c("cmaes", "nelder-mead"), seed = 1, se = FALSE)
  expect_named(coef(fit), "vcat_kcat")
  expect_equal(coef(fit)[["vcat_kcat"]], truth[["vcat_kcat"]], tolerance = 1e-2)
})

test_that("fix_parameters() by name fixes at the current start", {
  obs <- simulated_data(mo, truth, times, "P")
  prob <- qsp_problem(mo, obs, start = start)
  p2 <- fix_parameters(prob, "veq_kon")
  expect_equal(p2@fixed[["veq_kon"]], start[["veq_kon"]])
  expect_identical(p2@spec$name, "vcat_kcat")
})

test_that("fix_parameters() rejects unknown or exhaustive fixes", {
  obs <- simulated_data(mo, truth, times, "P")
  prob <- qsp_problem(mo, obs, start = start)
  expect_error(fix_parameters(prob, "nope"), "Not an estimated")
  expect_error(fix_parameters(prob, c("veq_kon", "vcat_kcat")),
               "at least one")
})

test_that("free_parameters() round-trips with fix_parameters()", {
  obs <- simulated_data(mo, truth, times, "P")
  prob <- qsp_problem(mo, obs, start = start)
  p2 <- free_parameters(fix_parameters(prob, c(veq_kon = 5e5)), "veq_kon")
  expect_setequal(p2@spec$name, c("veq_kon", "vcat_kcat"))
  expect_length(p2@fixed, 0L)
  expect_equal(p2@spec$start[p2@spec$name == "veq_kon"], 5e5)
  expect_error(free_parameters(prob, "veq_kon"), "Not a fixed")
})

test_that("set_bounds() replaces bounds and revalidates", {
  obs <- simulated_data(mo, truth, times, "P")
  prob <- qsp_problem(mo, obs, start = start)
  p2 <- set_bounds(prob, lower = c(veq_kon = 1e4), upper = c(veq_kon = 1e8))
  row <- p2@spec[p2@spec$name == "veq_kon", ]
  expect_equal(row$lower, 1e4)
  expect_equal(row$upper, 1e8)
  expect_error(set_bounds(prob, upper = c(veq_kon = 1e4)),
               "outside their bounds")
  expect_error(set_bounds(prob, lower = c(nope = 1)), "Not an estimated")
})

test_that("an observable parameter can be fixed", {
  scale_true <- 2.5
  sim <- qsp_simulate(mo, c(0, times), values = truth)[-1, ]
  d <- data.frame(time = times, Pobs = scale_true * sim$P)
  prob <- qsp_problem(mo, d, start = c(start, scale_P = 1), error = "log",
                      observables = list(Pobs = qsp_observable(~ scale_P * P)))
  p2 <- fix_parameters(prob, c(scale_P = scale_true))
  expect_false("scale_P" %in% p2@spec$name)
  expect_true("scale_P" %in% p2@obs_pars)
  fit <- qsp_fit(p2, method = c("cmaes", "nelder-mead"), seed = 1, se = FALSE)
  expect_equal(coef(fit)[c("veq_kon", "vcat_kcat")], truth, tolerance = 2e-2)
})

test_that("qsp_problem(fixed=) validates; qsp_fit() forbids it with a problem", {
  obs <- simulated_data(mo, truth, times, "P")
  expect_error(qsp_problem(mo, obs, start = start, fixed = c(nope = 1)),
               "Not a parameter or state")
  expect_error(qsp_problem(mo, obs, start = start, fixed = c(veq_kon = 1e6)),
               "both estimated and fixed")
  prob <- qsp_problem(mo, obs, start = start)
  expect_error(qsp_fit(prob, fixed = c(veq_kon = 1e6)), "already carries")
})

test_that("fixing at the true value recovers the free parameter's print", {
  obs <- simulated_data(mo, truth, times, "P")
  prob <- qsp_problem(mo, obs, start = start)
  p2 <- fix_parameters(prob, c(veq_kon = 1e6))
  expect_output(print(p2), "fixed:")
})
