# Define an observable linking model output to observed data

An observable maps the model's simulated states and outputs to a
quantity that was measured. It is passed to
[`qsp_fit()`](https://sn248.github.io/qspfit/reference/qsp_fit.md) as a
named list, e.g. `observables = list(total = qsp_observable(~ ES + P))`,
where the name (`total`) is the `name` used in the `data`.

## Usage

``` r
qsp_observable(formula = NULL, transform = "lin", noise = NULL)
```

## Arguments

- formula:

  A one-sided formula over the model's states and outputs, and
  optionally extra observable parameters (e.g. `~ scale * P + offset`).
  Observable parameters not present in the model are estimated like
  model parameters. Arithmetic and the usual math functions (`exp`,
  `log`, `sqrt`, ...) are allowed.

- transform:

  Scale on which the residual is formed, one of `"lin"` (default),
  `"log"` or `"log10"`; applied to both the observation and the
  prediction. This generalises
  [`qsp_fit()`](https://sn248.github.io/qspfit/reference/qsp_fit.md)'s
  global `error = "log"`.

- noise:

  Optional noise model giving the measurement standard deviation: a
  non-negative number (constant), or a one-sided formula in which `pred`
  is the prediction and any other name is a number or a parameter to
  estimate, e.g. `~ sigma` (constant), `~ sigma * pred` (proportional)
  or `~ sqrt(a^2 + (b * pred)^2)` (combined). `NULL` (default) means no
  explicit noise model, so the observation's `weight` is used, as in
  current
  [`qsp_fit()`](https://sn248.github.io/qspfit/reference/qsp_fit.md)
  calls.

## Value

A `qsp_observable` object (an S7 object).

## Examples

``` r
qsp_observable(~ ES + P)
#> <qsp_observable> ~ES + P
qsp_observable(~ scale_P * P, transform = "log")
#> <qsp_observable> ~scale_P * P, transform = log
qsp_observable(~ P, noise = ~ sqrt(a^2 + (b * pred)^2))
#> <qsp_observable> ~P, noise = ~sqrt(a^2 + (b * pred)^2)
```
