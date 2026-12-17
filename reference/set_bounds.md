# Edit a problem's parameter bounds

Edit a problem's parameter bounds

## Usage

``` r
set_bounds(problem, lower = NULL, upper = NULL)
```

## Arguments

- problem:

  A
  [`qsp_problem()`](https://sn248.github.io/qspfit/reference/qsp_problem.md).

- lower, upper:

  Named numeric vectors of new bounds for a subset of the estimated
  parameters. The new bounds must still bracket the start values.

## Value

A new `qsp_problem` with the bounds replaced.

## See also

[`fix_parameters()`](https://sn248.github.io/qspfit/reference/fix_parameters.md),
[`free_parameters()`](https://sn248.github.io/qspfit/reference/free_parameters.md)

## Examples

``` r
sbml <- system.file("examples", "sbmlsimple.xml", package = "r2sbml")
model <- qsp_model(sbml)
times <- seq(0, 50, by = 5)
truth <- c(veq_kon = 1e6, vcat_kcat = 0.1)
obs <- data.frame(time = times, P = qsp_simulate(model, times, values = truth)$P)
prob <- qsp_problem(model, obs, start = c(veq_kon = 3e5, vcat_kcat = 0.3))
set_bounds(prob, lower = c(veq_kon = 1e4), upper = c(veq_kon = 1e8))
#> <qsp_problem>
#>   data:        11 observations of 1 quantity(ies) over 1 experiment(s)
#>   observables: P
#>   estimated:   2 model + 0 observable parameter(s)
#>   parameters:  veq_kon, vcat_kcat
#>   residual:    ls
```
