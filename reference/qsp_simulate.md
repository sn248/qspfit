# Simulate a QSP model

Integrates a
[`qsp_model()`](https://sn248.github.io/qspfit/reference/qsp_model.md)
with 'deSolve':
[`deSolve::ode()`](https://rdrr.io/pkg/deSolve/man/ode.html) for an ODE
model and
[`deSolve::daspk()`](https://rdrr.io/pkg/deSolve/man/daspk.html) for a
DAE model.

## Usage

``` r
qsp_simulate(
  model,
  times,
  values = NULL,
  method = "lsoda",
  rtol = 1e-06,
  atol = 1e-10,
  ...
)
```

## Arguments

- model:

  A `qsp_model`.

- times:

  Output times. The first one is the time of the initial conditions.

- values:

  Optional named numeric vector overriding parameter values or initial
  conditions. Each name must be a parameter or a state of the model.

- method:

  Integrator passed to
  [`deSolve::ode()`](https://rdrr.io/pkg/deSolve/man/ode.html) (ignored
  for DAEs).

- rtol, atol:

  Relative and absolute tolerances of the integrator.

- ...:

  Further arguments for
  [`deSolve::ode()`](https://rdrr.io/pkg/deSolve/man/ode.html) or
  [`deSolve::daspk()`](https://rdrr.io/pkg/deSolve/man/daspk.html), for
  example `events` for dosing.

## Value

A data frame with a `time` column, one column per state and one per
extra output of the model.

## Examples

``` r
sbml <- system.file("examples", "sbmlsimple.xml", package = "r2sbml")
model <- qsp_model(sbml)
sim <- qsp_simulate(model, times = seq(0, 50, by = 1))
head(sim)
#>   time            E            S            P           ES
#> 1    0 5.000000e-07 1.000000e-06 0.000000e+00 0.000000e+00
#> 2    1 2.513742e-07 7.359019e-07 1.547232e-08 2.486258e-07
#> 3    2 1.900144e-07 6.459587e-07 4.405568e-08 3.099856e-07
#> 4    3 1.741521e-07 5.981141e-07 7.603804e-08 3.258479e-07
#> 5    4 1.722567e-07 5.634758e-07 1.087809e-07 3.277433e-07
#> 6    5 1.750950e-07 5.336621e-07 1.414330e-07 3.249050e-07
```
