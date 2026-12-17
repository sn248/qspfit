# Fix parameters at a value, removing them from estimation

Fix parameters at a value, removing them from estimation

## Usage

``` r
fix_parameters(problem, values)
```

## Arguments

- problem:

  A
  [`qsp_problem()`](https://sn248.github.io/qspfit/reference/qsp_problem.md).

- values:

  Either a named numeric vector giving the values to fix at, or a
  character vector of parameter names to fix at their current start
  values. Every name must currently be estimated.

## Value

A new `qsp_problem` with those parameters fixed. At least one parameter
must remain estimated.

## See also

[`free_parameters()`](https://sn248.github.io/qspfit/reference/free_parameters.md),
[`set_bounds()`](https://sn248.github.io/qspfit/reference/set_bounds.md)

## Examples

``` r
sbml <- system.file("examples", "sbmlsimple.xml", package = "r2sbml")
model <- qsp_model(sbml)
times <- seq(0, 50, by = 5)
truth <- c(veq_kon = 1e6, vcat_kcat = 0.1)
obs <- data.frame(time = times, P = qsp_simulate(model, times, values = truth)$P)
prob <- qsp_problem(model, obs, start = c(veq_kon = 3e5, vcat_kcat = 0.3))
fix_parameters(prob, c(vcat_kcat = 0.1))
#> <qsp_problem>
#>   data:        11 observations of 1 quantity(ies) over 1 experiment(s)
#>   observables: P
#>   estimated:   1 model + 0 observable parameter(s)
#>   parameters:  veq_kon
#>   fixed:       vcat_kcat = 0.1
#>   residual:    ls
# or fix at the current start value
fix_parameters(prob, "vcat_kcat")
#> <qsp_problem>
#>   data:        11 observations of 1 quantity(ies) over 1 experiment(s)
#>   observables: P
#>   estimated:   1 model + 0 observable parameter(s)
#>   parameters:  veq_kon
#>   fixed:       vcat_kcat = 0.3
#>   residual:    ls
```
