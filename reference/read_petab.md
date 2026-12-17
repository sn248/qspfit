# Read a PEtab parameter-estimation problem

Imports a [PEtab](https://petab.readthedocs.io) v1 problem – an SBML
model plus observable, measurement, condition and parameter tables
linked by a YAML file – as a
[`qsp_problem()`](https://sn248.github.io/qspfit/reference/qsp_problem.md)
ready for
[`qsp_fit()`](https://sn248.github.io/qspfit/reference/qsp_fit.md).
Because every PEtab observable carries a noise model, the resulting fit
uses the -2 log-likelihood objective.

## Usage

``` r
read_petab(yaml)
```

## Arguments

- yaml:

  Path to the PEtab YAML file.

## Value

A
[`qsp_problem()`](https://sn248.github.io/qspfit/reference/qsp_problem.md).

## Details

Supported: a single-problem, single-model PEtab v1 file; observable
transformations (`lin`/`log`/`log10`); Gaussian noise models; numeric
and parameter-valued observable/noise placeholders that are constant
across a given observable's measurements; numeric condition overrides
(`NaN` keeps the model value); and `estimate = 0` parameters, which
become fixed values.

Not yet supported, each with a clear error:
`preequilibrationConditionId`, non-finite (steady-state) measurement
times, condition cells that name another parameter, per-row-varying
observable/noise parameters, and non-Gaussian noise distributions. PEtab
priors are ignored with a warning.

## See also

[`write_petab()`](https://sn248.github.io/qspfit/reference/write_petab.md),
[`qsp_problem()`](https://sn248.github.io/qspfit/reference/qsp_problem.md),
[`qsp_fit()`](https://sn248.github.io/qspfit/reference/qsp_fit.md)

## Examples

``` r
# Write a small PEtab problem, then read it back
sbml <- system.file("examples", "sbmlsimple.xml", package = "r2sbml")
model <- qsp_model(sbml)
times <- seq(0, 50, by = 5)
truth <- c(veq_kon = 1e6, vcat_kcat = 0.1)
obs <- data.frame(time = times, P = qsp_simulate(model, times, values = truth)$P)
prob <- qsp_problem(model, obs, start = c(veq_kon = 3e5, vcat_kcat = 0.3))
dir <- tempfile("petab")
yaml_file <- write_petab(prob, dir)
read_petab(yaml_file)
#> <qsp_problem>
#>   data:        11 observations of 1 quantity(ies) over 1 experiment(s)
#>   observables: P
#>   estimated:   2 model + 0 observable parameter(s)
#>   parameters:  veq_kon, vcat_kcat
#>   residual:    -2 log-likelihood (noise models)
unlink(dir, recursive = TRUE)
```
