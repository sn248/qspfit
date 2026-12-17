# Attach a model to a reloaded fit

A `qspfit` read back from JSON with
[`read_qspfit()`](https://sn248.github.io/qspfit/reference/write_qspfit.md)
has no model when the original model's source could not be reached, so
[`predict()`](https://rdrr.io/r/stats/predict.html) and
[`plot()`](https://rdrr.io/r/graphics/plot.default.html) cannot simulate
it. `attach_model()` supplies one (load it afresh with
[`qsp_model()`](https://sn248.github.io/qspfit/reference/qsp_model.md))
and re-derives the fit's `objective`, so those methods work again.

## Usage

``` r
attach_model(fit, model)
```

## Arguments

- fit:

  A `qspfit`, typically from
  [`read_qspfit()`](https://sn248.github.io/qspfit/reference/write_qspfit.md).

- model:

  A [qsp_model](https://sn248.github.io/qspfit/reference/qsp_model.md),
  the same model the fit was built from.

## Value

The `qspfit` with the model attached.

## See also

[`read_qspfit()`](https://sn248.github.io/qspfit/reference/write_qspfit.md),
[`write_qspfit()`](https://sn248.github.io/qspfit/reference/write_qspfit.md)

## Examples

``` r
sbml <- system.file("examples", "sbmlsimple.xml", package = "r2sbml")
model <- qsp_model(sbml)
times <- seq(0, 50, by = 5)
truth <- c(veq_kon = 1e6, vcat_kcat = 0.1)
obs <- data.frame(time = times, P = qsp_simulate(model, times, values = truth)$P)
fit <- qsp_fit(model, obs, start = c(veq_kon = 3e5, vcat_kcat = 0.3),
               method = "nelder-mead", se = FALSE)
f <- tempfile(fileext = ".json")
write_qspfit(fit, f)
fit2 <- attach_model(read_qspfit(f), model)
head(predict(fit2))
#>   time            E            S            P           ES
#> 1 0.00 5.000000e-07 1.000000e-06 0.000000e+00 0.000000e+00
#> 2 0.25 3.982936e-07 8.969347e-07 1.358915e-09 1.017064e-07
#> 3 0.50 3.305310e-07 8.257305e-07 4.800438e-09 1.694690e-07
#> 4 0.75 2.838589e-07 7.742069e-07 9.652008e-09 2.161411e-07
#> 5 1.00 2.509918e-07 7.355076e-07 1.548418e-08 2.490082e-07
#> 6 1.25 2.275298e-07 7.055173e-07 2.201251e-08 2.724702e-07
unlink(f)
```
