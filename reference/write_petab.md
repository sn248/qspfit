# Write a problem or fit as a PEtab problem

Exports a
[`qsp_problem()`](https://sn248.github.io/qspfit/reference/qsp_problem.md)
or a [`qsp_fit()`](https://sn248.github.io/qspfit/reference/qsp_fit.md)
result as a [PEtab](https://petab.readthedocs.io) v1 problem: a YAML
file, the SBML model, and the observable, measurement, condition and
parameter tables. The point is interchange – the written problem can be
loaded and checked in the Python PEtab ecosystem (AMICI/pyPESTO,
COPASI).
[`read_petab()`](https://sn248.github.io/qspfit/reference/read_petab.md)
reads the result back.

## Usage

``` r
write_petab(x, dir, yaml = "problem.yaml", model_file = "model.xml")
```

## Arguments

- x:

  A
  [`qsp_problem()`](https://sn248.github.io/qspfit/reference/qsp_problem.md)
  or a `qspfit` from
  [`qsp_fit()`](https://sn248.github.io/qspfit/reference/qsp_fit.md).

- dir:

  Directory to write into; created if needed.

- yaml:

  Name of the YAML file within `dir`.

- model_file:

  Name of the SBML file written within `dir`.

## Value

The path to the written YAML file, invisibly.

## Details

For a `qspfit` the parameter table's nominal values are the estimates;
for a `qsp_problem` they are the start values.

## Not represented

The model must have been built from an SBML file
([`qsp_model()`](https://sn248.github.io/qspfit/reference/qsp_model.md)
on an r2sbml-generated `.R` file has no SBML to copy, and errors).
Dosing `events` in conditions, a custom or `"relative"` `error`, and
priors have no PEtab v1 expression here and are dropped with a warning.

PEtab requires finite bounds on every estimated parameter (and a
positive lower bound on the log scale). qspfit's default log bounds are
`(0, Inf)`, so set finite bounds (in
[`qsp_problem()`](https://sn248.github.io/qspfit/reference/qsp_problem.md)
or with
[`set_bounds()`](https://sn248.github.io/qspfit/reference/set_bounds.md))
before writing if the output must pass `petablint`; the bounds are
written through as given.

## See also

[`read_petab()`](https://sn248.github.io/qspfit/reference/read_petab.md)

## Examples

``` r
sbml <- system.file("examples", "sbmlsimple.xml", package = "r2sbml")
model <- qsp_model(sbml)
truth <- c(veq_kon = 1e6, vcat_kcat = 0.1)
times <- seq(0, 50, by = 5)
obs <- data.frame(time = times, P = qsp_simulate(model, times, values = truth)$P)
prob <- qsp_problem(model, obs, start = c(veq_kon = 3e5, vcat_kcat = 0.3))
dir <- tempfile("petab")
write_petab(prob, dir)
unlink(dir, recursive = TRUE)
```
