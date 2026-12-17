# Methods for fitted QSP models

Methods for fitted QSP models

## Usage

``` r
# S3 method for class 'qspfit'
print(x, ...)

# S3 method for class 'qspfit'
summary(object, ...)

# S3 method for class 'qspfit'
coef(object, ...)

# S3 method for class 'qspfit'
vcov(object, ...)

# S3 method for class 'qspfit'
fitted(object, ...)

# S3 method for class 'qspfit'
residuals(object, ...)

# S3 method for class 'qspfit'
predict(object, times = NULL, experiment = NULL, ...)

# S3 method for class 'qspfit'
plot(x, log = "", ...)
```

## Arguments

- ...:

  Unused, or passed on to
  [`qsp_simulate()`](https://sn248.github.io/qspfit/reference/qsp_simulate.md)
  by [`predict()`](https://rdrr.io/r/stats/predict.html).

- object, x:

  A `qspfit` from
  [`qsp_fit()`](https://sn248.github.io/qspfit/reference/qsp_fit.md).

- times:

  Output times for [`predict()`](https://rdrr.io/r/stats/predict.html);
  by default a fine grid over the observations.

- experiment:

  For [`predict()`](https://rdrr.io/r/stats/predict.html), which
  experiment's conditions to simulate; by default the first.

- log:

  Passed to
  [`graphics::plot()`](https://rdrr.io/r/graphics/plot.default.html),
  e.g. `"y"`.

## Value

- [`print()`](https://rdrr.io/r/base/print.html) returns `x`, invisibly.

- [`summary()`](https://rdrr.io/r/base/summary.html) returns a
  `summary.qspfit` object: a list with the estimates, standard errors
  and 95% confidence intervals (`table`), the objective `value` and
  `objective_type`, the residual SD (`sigma`) for a least-squares fit or
  `aic` and `bic` for a likelihood fit, the optimizer `steps`, and the
  correlation matrix of the estimates (`cor`).

- [`coef()`](https://rdrr.io/r/stats/coef.html) returns a named numeric
  vector of estimates.

- [`vcov()`](https://rdrr.io/r/stats/vcov.html) returns the covariance
  matrix of the estimates, or `NULL` if standard errors were not
  computed.

- [`fitted()`](https://rdrr.io/r/stats/fitted.values.html) and
  [`residuals()`](https://rdrr.io/r/stats/residuals.html) return numeric
  vectors with one element per row of the fitted data.

- [`predict()`](https://rdrr.io/r/stats/predict.html) returns a data
  frame as from
  [`qsp_simulate()`](https://sn248.github.io/qspfit/reference/qsp_simulate.md),
  with one added column per observable.

- [`plot()`](https://rdrr.io/r/graphics/plot.default.html) is called for
  its side effect, one panel of observations and fitted curve per
  experiment and observable, and returns `x`, invisibly.
