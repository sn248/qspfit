example_sbml <- function(name) {
  system.file("examples", paste0(name, ".xml"), package = "r2sbml")
}

# Noise-free observations of `vars` simulated at `values`, skipping t0.
simulated_data <- function(model, values, times, vars) {
  sim <- qsp_simulate(model, c(0, times), values = values)[-1, ]
  sim[, c("time", vars)]
}
