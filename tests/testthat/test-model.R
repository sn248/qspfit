test_that("an SBML file becomes a qsp_model", {
  m <- qsp_model(example_sbml("sbmlsimple"))
  expect_s3_class(m, "qsp_model")
  expect_named(m$init, c("E", "S", "P", "ES"))
  expect_named(m$parameters, c("veq_koff", "veq_kon", "vcat_kcat"))
  expect_equal(m$constants, c(comp = 1e-14))
  expect_false(m$dae)
  expect_output(print(m), "4 \\(E, S, P, ES\\)")
})

test_that("r2sbml-generated code can be loaded directly", {
  code <- tempfile(fileext = ".R")
  on.exit(unlink(code))
  utils::capture.output(
    r2sbml::convertReactions(example_sbml("sbmlsimple"), code, format = "R"))
  m <- qsp_model(code)
  expect_equal(m$parameters, qsp_model(example_sbml("sbmlsimple"))$parameters)
  # Loading does not attach deSolve into, or write to, the global env.
  expect_false(exists("massBalances", envir = globalenv()))
})

test_that("assignment-rule outputs are detected and observable", {
  m <- qsp_model(example_sbml("sbmlassignmentrules"))
  expect_equal(m$outputs, c("S1", "S2"))
  sim <- qsp_simulate(m, 0:3)
  expect_true(all(c("time", "X0", "X1", "T", "S1", "S2") %in% names(sim)))
})

test_that("algebraic-rule models are simulated as DAEs", {
  m <- qsp_model(example_sbml("sbmlalgebraicrules"))
  expect_true(m$dae)
  sim <- qsp_simulate(m, seq(0, 5, by = 0.5))
  expect_equal(nrow(sim), 11)
  # The conservation E + ES = E_total holds along the solution.
  expect_equal(sim$E + sim$ES, sim$E_total, tolerance = 1e-5)
})

test_that("bad input is refused with a clear message", {
  expect_error(qsp_model("no-such-file.xml"), "existing file")
  txt <- tempfile(fileext = ".txt")
  writeLines("x", txt)
  on.exit(unlink(txt))
  expect_error(qsp_model(txt), "SBML file")
  m <- qsp_model(example_sbml("sbmlsimple"))
  expect_error(qsp_simulate(m, 0:1, values = c(nope = 1)), "nope")
})
