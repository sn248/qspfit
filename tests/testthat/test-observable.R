test_that("qsp_observable constructs and validates", {
  o <- qsp_observable(~ ES + P)
  expect_s3_class(o@formula, "formula")
  expect_identical(o@transform, "lin")
  expect_null(o@noise)

  expect_identical(qsp_observable(~ P, transform = "log")@transform, "log")

  # two-sided formula, bad transform, bad noise are rejected
  expect_error(qsp_observable(y ~ P), "one-sided")
  expect_error(qsp_observable(~ P, transform = "sqrt"), "transform")
  expect_error(qsp_observable(~ P, noise = -1), "noise")
  expect_error(qsp_observable(~ P, noise = "x"), "noise")
})

test_that("observable_vars and observable_parameters split model and extra names", {
  o <- qsp_observable(~ scale * P + offset)
  expect_setequal(observable_vars(o), c("scale", "P", "offset"))

  model_vars <- c("P", "ES", "S")
  expect_identical(observable_parameters(o, model_vars),
                   c("scale", "offset"))

  # identity observable over a model quantity has no observable parameters
  id <- identity_observable("P")
  expect_identical(observable_parameters(id, model_vars), character(0))

  # `pred` in a noise model is reserved, not an observable parameter
  o2 <- qsp_observable(~ P, noise = ~ sigma * pred)
  expect_setequal(observable_vars(o2), c("P", "sigma"))
  expect_identical(observable_parameters(o2, model_vars), "sigma")
})

test_that("eval_observable evaluates the formula over data and parameters", {
  o <- qsp_observable(~ A + B)
  expect_equal(eval_observable(o, list(A = 1:3, B = c(10, 20, 30))),
               c(11, 22, 33))

  os <- qsp_observable(~ scale * P + offset)
  expect_equal(
    eval_observable(os, data = list(P = c(2, 4)),
                    pars = c(scale = 3, offset = 1)),
    c(7, 13))

  # data may be a simulation data frame; math functions resolve
  sim <- data.frame(time = c(0, 1), P = c(1, exp(1)))
  expect_equal(eval_observable(qsp_observable(~ log(P)), sim), c(0, 1))
})

test_that("eval_noise realises constant, proportional and combined models", {
  pred <- c(1, 10, 100)
  expect_null(eval_noise(qsp_observable(~ P), pred))
  expect_equal(eval_noise(qsp_observable(~ P, noise = 0.5), pred),
               rep(0.5, 3))
  expect_equal(
    eval_noise(qsp_observable(~ P, noise = ~ sigma * pred), pred,
               pars = c(sigma = 0.1)),
    0.1 * pred)
  expect_equal(
    eval_noise(qsp_observable(~ P, noise = ~ sqrt(a^2 + (b * pred)^2)), pred,
               pars = c(a = 1, b = 0.2)),
    sqrt(1 + (0.2 * pred)^2))
})

test_that("apply_transform matches the named scale", {
  x <- c(1, 10, 100)
  expect_equal(apply_transform(x, "lin"), x)
  expect_equal(apply_transform(x, "log"), log(x))
  expect_equal(apply_transform(x, "log10"), c(0, 1, 2))
})

test_that("print.qsp_observable is a one-line summary", {
  expect_output(print(qsp_observable(~ ES + P)), "qsp_observable.*ES \\+ P")
  expect_output(print(qsp_observable(~ P, transform = "log")),
                "transform = log")
  expect_output(print(qsp_observable(~ P, noise = ~ sigma * pred)),
                "noise = ~sigma")
})
