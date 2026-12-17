m <- qsp_model(example_sbml("sbmlsimple"))
truth <- c(veq_kon = 1e6, vcat_kcat = 0.1)
times <- seq(5, 50, by = 5)
obs <- simulated_data(m, truth, times, c("P", "ES"))
start <- c(veq_kon = 3e5, vcat_kcat = 0.3)

test_that("every optimizer reaches the least-squares optimum", {
  skip_on_cran() # slow: runs every optimizer
  set.seed(7)
  noisy <- obs
  noisy$P <- noisy$P * exp(rnorm(nrow(noisy), 0, 0.03))
  noisy$ES <- noisy$ES * exp(rnorm(nrow(noisy), 0, 0.03))
  ref <- qsp_fit(m, noisy, start = start, method = c("cmaes", "nelder-mead"),
                 error = "log", seed = 1, se = FALSE)
  # Random streams differ between platforms, so where a stochastic method stops
  # on its own is only held to a large improvement on the start. A local polish
  # from that point must then reach the optimum.
  start_value <- ref$objective(start)
  for (meth in c("cmaes", "sa", "de", "cne", "pso", "spsa")) {
    fit <- qsp_fit(m, noisy, start = start, method = c(meth, "nelder-mead"),
                   error = "log", seed = 1, se = FALSE,
                   control = list(max_eval = 2000))
    expect_lt(fit$steps$value[1], 0.05 * start_value, label = meth)
    expect_lte(fit$steps$n_eval[1], 2000 + 5)
    expect_equal(coef(fit), coef(ref), tolerance = 1e-3, label = meth)
  }

  local <- "nelder-mead"
  if (requireNamespace("minqa", quietly = TRUE)) local <- c(local, "bobyqa")
  if (requireNamespace("nloptr", quietly = TRUE)) local <- c(local, "sbplx")
  for (meth in local) {
    fit <- qsp_fit(m, noisy, start = start, method = meth, error = "log",
                   se = FALSE, control = list(max_eval = 2000))
    expect_equal(coef(fit), coef(ref), tolerance = 1e-3, label = meth)
    expect_lte(fit$n_eval, 2000 + 5)
  }
})

test_that("the default method reaches the optimum", {
  skip_on_cran() # slow; the chained-methods test covers the default there
  # CMA-ES alone often stops early, so the default must include a polish.
  for (seed in 1:2) {
    fit <- qsp_fit(m, obs, start = start, error = "log", seed = seed, se = FALSE)
    expect_equal(coef(fit), truth, tolerance = 1e-3)
  }
  one <- qsp_fit(m, obs, start = start["vcat_kcat"], fixed = truth["veq_kon"],
                 error = "log", seed = 1, se = FALSE)
  expect_equal(coef(one), truth["vcat_kcat"], tolerance = 1e-3)
})

test_that("chained methods polish to the exact optimum with standard errors", {
  fit <- qsp_fit(m, obs, start = start, method = c("cmaes", "nelder-mead"),
                 error = "log", seed = 1)
  expect_equal(coef(fit), truth, tolerance = 1e-3)
  expect_equal(fit$steps$method, c("cmaes", "nelder-mead"))
  expect_true(fit$value < 1e-8)
  expect_length(fitted(fit), nrow(obs) * 2)
  expect_s3_class(summary(fit), "summary.qspfit")
  expect_output(print(summary(fit)), "Optimizer steps")
  pdf(NULL)
  on.exit(dev.off())
  expect_silent(plot(fit))
})

test_that("standard errors match nls() on the same residuals", {
  set.seed(3)
  noisy <- obs
  noisy$P <- noisy$P * (1 + rnorm(nrow(noisy), 0, 0.05))
  noisy$ES <- noisy$ES * (1 + rnorm(nrow(noisy), 0, 0.05))
  fit <- qsp_fit(m, noisy, start = start, method = "nelder-mead",
                 error = "relative", seed = 1)
  expect_true(all(fit$ci[, "lower"] < coef(fit) & coef(fit) < fit$ci[, "upper"]))

  # nls on log parameters minimises the same sum of squares.
  rel <- function(lkon, lkcat) {
    sim <- qsp_simulate(m, c(0, times),
                        values = c(veq_kon = exp(lkon), vcat_kcat = exp(lkcat)))[-1, ]
    c((noisy$P - sim$P) / noisy$P, (noisy$ES - sim$ES) / noisy$ES)
  }
  start_log <- stats::setNames(as.list(log(coef(fit))), c("lkon", "lkcat"))
  ref <- nls(zero ~ rel(lkon, lkcat), start = start_log,
             data = data.frame(zero = numeric(2 * nrow(noisy))))
  se_log <- summary(ref)$coefficients[, "Std. Error"]
  expect_equal(unname(exp(coef(ref))), unname(coef(fit)), tolerance = 1e-4)
  expect_equal(unname(fit$se / coef(fit)), unname(se_log), tolerance = 1e-2)
})

test_that("seeds make stochastic fits reproducible", {
  f <- function() qsp_fit(m, obs, start = start, method = "de", seed = 42,
                          se = FALSE, control = list(max_eval = 300))
  expect_identical(coef(f()), coef(f()))
})

test_that("bounds are respected", {
  fit <- qsp_fit(m, obs, start = c(veq_kon = 3e5, vcat_kcat = 0.05),
                 upper = c(vcat_kcat = 0.08),
                 method = "cmaes", seed = 1, se = FALSE, error = "log")
  expect_lte(coef(fit)[["vcat_kcat"]], 0.08)
  expect_equal(coef(fit)[["vcat_kcat"]], 0.08, tolerance = 1e-3)
  expect_error(qsp_fit(m, obs, start = start, lower = c(veq_kon = 5e5)),
               "outside their bounds")
})

test_that("initial conditions can be estimated", {
  values <- c(truth, S = 1.5e-6)
  d <- simulated_data(m, values, times, c("P", "S"))
  fit <- qsp_fit(m, d, start = c(start, S = 1e-6),
                 method = "nelder-mead", seed = 1, error = "log")
  expect_equal(coef(fit), values, tolerance = 1e-3)
})

test_that("long data, weights and experiments with conditions", {
  low <- simulated_data(m, c(truth, S = 5e-7), times, "P")
  high <- simulated_data(m, c(truth, S = 2e-6), times, "P")
  long <- rbind(data.frame(experiment = "low", time = low$time, name = "P",
                           value = low$P),
                data.frame(experiment = "high", time = high$time, name = "P",
                           value = high$P))
  conditions <- list(low = list(values = c(S = 5e-7)),
                     high = list(values = c(S = 2e-6)))
  fit <- qsp_fit(m, long, start = start, conditions = conditions,
                 method = "nelder-mead", seed = 1, error = "log")
  expect_equal(coef(fit), truth, tolerance = 1e-3)
  expect_equal(predict(fit, times = c(0, 10), experiment = "high")$P[2],
               high$P[high$time == 10], tolerance = 1e-4)
  expect_error(qsp_fit(m, long, start = start,
                       conditions = list(other = list())), "other")
})

test_that("assignment-rule outputs can be fitted", {
  ma <- qsp_model(example_sbml("sbmlassignmentrules"))
  tr <- c(in_k1 = 0.1, out_k2 = 0.15)
  d <- simulated_data(ma, tr, 1:20, c("S2", "X1"))
  fit <- qsp_fit(ma, d, start = c(in_k1 = 0.3, out_k2 = 0.05),
                 method = "nelder-mead", seed = 1)
  expect_equal(coef(fit), tr, tolerance = 1e-3)
})

test_that("DAE models can be fitted", {
  md <- qsp_model(example_sbml("sbmlalgebraicrules"))
  tr <- c(k1_on = 1, k2 = 0.5)
  d <- simulated_data(md, tr, seq(0.5, 10, by = 0.5), c("P", "S"))
  fit <- qsp_fit(md, d, start = c(k1_on = 2, k2 = 0.2),
                 method = "nelder-mead", seed = 1)
  expect_equal(coef(fit), tr, tolerance = 1e-3)
})

test_that("a custom residual function is used", {
  calls <- 0
  res <- function(obs, pred, data) { calls <<- calls + 1; obs - pred }
  fit <- qsp_fit(m, obs, start = start, error = res, method = "nelder-mead",
                 se = FALSE, control = list(max_eval = 50))
  expect_gt(calls, 0)
  expect_equal(fit$value, sum(residuals(fit)^2))
})

test_that("data problems are reported", {
  expect_error(qsp_fit(m, data.frame(time = 1, Q = 1), start = start), "Q")
  expect_error(qsp_fit(m, data.frame(t = 1, P = 1), start = start), "time")
  expect_error(qsp_fit(m, data.frame(time = 1, P = 0), start = start,
                       error = "log"), "positive")
  expect_error(qsp_fit(m, obs, start = c(veq_kon = -1)), "positive")
})
