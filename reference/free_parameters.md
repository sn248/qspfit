# Free fixed parameters back into estimation

Free fixed parameters back into estimation

## Usage

``` r
free_parameters(problem, names, lower = NULL, upper = NULL, scale = NULL)
```

## Arguments

- problem:

  A
  [`qsp_problem()`](https://sn248.github.io/qspfit/reference/qsp_problem.md).

- names:

  Character vector of currently fixed parameters to estimate again,
  starting from their fixed values.

- lower, upper, scale:

  Optional named vectors of bounds and scale for the freed parameters;
  the usual defaults apply otherwise (see
  [`qsp_fit()`](https://sn248.github.io/qspfit/reference/qsp_fit.md)).

## Value

A new `qsp_problem` with those parameters estimated.

## See also

[`fix_parameters()`](https://sn248.github.io/qspfit/reference/fix_parameters.md),
[`set_bounds()`](https://sn248.github.io/qspfit/reference/set_bounds.md)

## Examples

``` r
sbml <- system.file("examples", "sbmlsimple.xml", package = "r2sbml")
model <- qsp_model(sbml)
times <- seq(0, 50, by = 5)
truth <- c(veq_kon = 1e6, vcat_kcat = 0.1)
obs <- data.frame(time = times, P = qsp_simulate(model, times, values = truth)$P)
prob <- qsp_problem(model, obs, start = c(veq_kon = 3e5, vcat_kcat = 0.3))
fixed <- fix_parameters(prob, c(vcat_kcat = 0.1))
free_parameters(fixed, "vcat_kcat")
#> <qsp_problem>
#>   data:        11 observations of 1 quantity(ies) over 1 experiment(s)
#>   observables: P
#>   estimated:   2 model + 0 observable parameter(s)
#>   parameters:  veq_kon, vcat_kcat
#>   residual:    ls
```
