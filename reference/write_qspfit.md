# Save and reload a fit as JSON

`write_qspfit()` writes a
[`qsp_fit()`](https://sn248.github.io/qspfit/reference/qsp_fit.md)
result to a JSON file as plain data, without the closures a live fit
holds (the model's integrator, the objective function). `read_qspfit()`
reads it back into a `qspfit` whose
[`coef()`](https://rdrr.io/r/stats/coef.html),
[`vcov()`](https://rdrr.io/r/stats/vcov.html),
[`summary()`](https://rdrr.io/r/base/summary.html),
[`fitted()`](https://rdrr.io/r/stats/fitted.values.html) and
[`residuals()`](https://rdrr.io/r/stats/residuals.html) reproduce the
original.

## Usage

``` r
write_qspfit(fit, file, ...)

read_qspfit(file, model = NULL)
```

## Arguments

- fit:

  A `qspfit` from
  [`qsp_fit()`](https://sn248.github.io/qspfit/reference/qsp_fit.md).

- file:

  Path to write to / read from.

- ...:

  Further arguments passed to
  [`jsonlite::write_json()`](https://rdrr.io/pkg/jsonlite/man/read_json.html).

- model:

  Optional
  [qsp_model](https://sn248.github.io/qspfit/reference/qsp_model.md) to
  attach on read, instead of rebuilding from the stored source.

## Value

`write_qspfit()` returns `file` invisibly; `read_qspfit()` returns a
`qspfit`.

## Details

The model itself is not stored, only a pointer to its source: its
original file, and its generated code if the model was built with
`qsp_model(keep_code = TRUE)`. On reload the model is rebuilt from
whichever is reachable, so
[`predict()`](https://rdrr.io/r/stats/predict.html) and
[`plot()`](https://rdrr.io/r/graphics/plot.default.html) work again; if
neither is, the reloaded fit is data-only and those methods raise a
clear error until a model is supplied with
[`attach_model()`](https://sn248.github.io/qspfit/reference/attach_model.md).

## See also

[`attach_model()`](https://sn248.github.io/qspfit/reference/attach_model.md)

## Examples

``` r
sbml <- system.file("examples", "sbmlsimple.xml", package = "r2sbml")
model <- qsp_model(sbml)
truth <- c(veq_kon = 1e6, vcat_kcat = 0.1)
times <- seq(0, 50, by = 5)
obs <- data.frame(time = times, P = qsp_simulate(model, times, values = truth)$P)
fit <- qsp_fit(model, obs, start = c(veq_kon = 3e5, vcat_kcat = 0.3),
               method = "nelder-mead", se = FALSE)
f <- tempfile(fileext = ".json")
write_qspfit(fit, f)
fit2 <- read_qspfit(f)
coef(fit2)
#>      veq_kon    vcat_kcat 
#> 1.002632e+06 9.989278e-02 
unlink(f)
```
