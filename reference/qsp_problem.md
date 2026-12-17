# A structured parameter-estimation problem

`qsp_problem()` bundles a model, observed data, experimental conditions,
observables and the parameter spec (start values, bounds, scale) into
one validated object. It is the input
[`qsp_fit()`](https://sn248.github.io/qspfit/reference/qsp_fit.md) fits:

## Usage

``` r
qsp_problem(
  model,
  data,
  start,
  lower = NULL,
  upper = NULL,
  scale = "log",
  error = c("ls", "log", "relative"),
  observables = list(),
  conditions = NULL,
  fixed = NULL,
  t0 = 0,
  sim = list()
)
```

## Arguments

- model:

  A [qsp_model](https://sn248.github.io/qspfit/reference/qsp_model.md).

- data:

  Observed data, in long or wide form; see
  [`qsp_fit()`](https://sn248.github.io/qspfit/reference/qsp_fit.md).

- start:

  A named numeric vector of start values, or a character vector of model
  parameter/state names to start from their model values.

- lower, upper:

  Optional bounds; see
  [`qsp_fit()`](https://sn248.github.io/qspfit/reference/qsp_fit.md).

- scale:

  Per-parameter optimisation scale, `"log"` (default) or `"linear"`.

- error:

  The residual model when no observable carries a noise model, one of
  `"ls"`, `"log"`, `"relative"`, or a function; see
  [`qsp_fit()`](https://sn248.github.io/qspfit/reference/qsp_fit.md).

- observables:

  A named list of
  [`qsp_observable()`](https://sn248.github.io/qspfit/reference/qsp_observable.md)s,
  named by the `name` they predict in `data`.

- conditions:

  A list named by experiment; see
  [`qsp_fit()`](https://sn248.github.io/qspfit/reference/qsp_fit.md).

- fixed:

  Optional named numeric vector of parameters held fixed (not estimated)
  at the given values: model parameters/states or observable parameters.
  A name cannot be both in `start` and in `fixed`. Edit a built problem
  with
  [`fix_parameters()`](https://sn248.github.io/qspfit/reference/fix_parameters.md)
  /
  [`free_parameters()`](https://sn248.github.io/qspfit/reference/free_parameters.md)
  /
  [`set_bounds()`](https://sn248.github.io/qspfit/reference/set_bounds.md).

- t0:

  Time of the initial state.

- sim:

  Extra arguments for
  [`qsp_simulate()`](https://sn248.github.io/qspfit/reference/qsp_simulate.md).

## Value

A `qsp_problem` object (an S7 object).

## Details

    prob <- qsp_problem(model, data, start = c(k = 1), observables = ...)
    fit  <- qsp_fit(prob)

Building a problem runs every consistency check up front (the data names
resolve to model quantities or observables, observable parameters have
start values, conditions name real experiments and model quantities,
bounds bracket the starts), so an invalid problem cannot reach the
optimizer. The arguments mirror
[`qsp_fit()`](https://sn248.github.io/qspfit/reference/qsp_fit.md)'s
model-building arguments.

## See also

[`qsp_fit()`](https://sn248.github.io/qspfit/reference/qsp_fit.md),
[`qsp_observable()`](https://sn248.github.io/qspfit/reference/qsp_observable.md)

## Examples

``` r
sbml <- system.file("examples", "sbmlsimple.xml", package = "r2sbml")
model <- qsp_model(sbml)
truth <- c(veq_kon = 1e6, vcat_kcat = 0.1)
times <- seq(0, 50, by = 5)
obs <- data.frame(time = times, P = qsp_simulate(model, times, values = truth)$P)
prob <- qsp_problem(model, obs, start = c(veq_kon = 3e5, vcat_kcat = 0.3))
prob
#> <qsp_problem>
#>   data:        11 observations of 1 quantity(ies) over 1 experiment(s)
#>   observables: P
#>   estimated:   2 model + 0 observable parameter(s)
#>   parameters:  veq_kon, vcat_kcat
#>   residual:    ls
```
