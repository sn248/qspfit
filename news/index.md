# Changelog

## qspfit 0.1.0

First CRAN release.

### Vignettes

- [`vignette("reproducing-results")`](https://sn248.github.io/qspfit/articles/reproducing-results.md)
  reproduces published results for three BioModels entries: a refit of
  STAT5 dimerization to the original data, the EGF-Akt-S6 dose response,
  and the steady states of a beta-cell mass model.

### Default optimizer

- [`qsp_fit()`](https://sn248.github.io/qspfit/reference/qsp_fit.md) now
  defaults to `method = c("cmaes", "nelder-mead")` instead of `"cmaes"`.
  A bug in the ‘ensmallen’ library
  (<https://github.com/mlpack/ensmallen/issues/472>) makes the CMA-ES
  step size diverge, so on its own it often stops before the optimum;
  the Nelder-Mead polish then finishes the fit.

### Bug fixes

- The `objective` element of a fit with a noise model now returns the
  full -2 log-likelihood, matching `fit$value`. It left out the
  log-variance term, so profiles of noise parameters, or of anything the
  noise depends on, were wrong. Estimates and standard errors were not
  affected.

### Structured problem format

A general, validated way to describe a fitting problem — observables,
data, conditions and the parameter spec — that hand-built problems and
importers all share.

- [`qsp_observable()`](https://sn248.github.io/qspfit/reference/qsp_observable.md)
  maps model output to an observed quantity: a one-sided formula over
  states, outputs and estimated observable parameters, a per-observable
  transform (`lin`/`log`/`log10`), and an optional noise model. Passed
  to [`qsp_fit()`](https://sn248.github.io/qspfit/reference/qsp_fit.md)
  as `observables = list(name = qsp_observable(...))`.
- When any observable carries a noise model,
  [`qsp_fit()`](https://sn248.github.io/qspfit/reference/qsp_fit.md)
  fits a −2 log-likelihood objective (estimating the noise parameters)
  and reports AIC/BIC; otherwise it stays weighted least squares, the
  default. [`predict()`](https://rdrr.io/r/stats/predict.html) and
  [`plot()`](https://rdrr.io/r/graphics/plot.default.html) now evaluate
  observables, so composite and transformed observables round-trip.
- [`qsp_problem()`](https://sn248.github.io/qspfit/reference/qsp_problem.md)
  bundles a model, data, conditions, observables and the parameter spec
  into one validated S7 object. `qsp_fit(problem, ...)` fits it. Edit a
  built problem with
  [`set_bounds()`](https://sn248.github.io/qspfit/reference/set_bounds.md),
  [`fix_parameters()`](https://sn248.github.io/qspfit/reference/fix_parameters.md)
  and
  [`free_parameters()`](https://sn248.github.io/qspfit/reference/free_parameters.md),
  each returning a revalidated problem; `fixed` parameters are held at a
  value instead of estimated.
- `prepare_data()` accepts PEtab measurement-table column names as
  aliases (`observableId`, `simulationConditionId`, `measurement`) and
  carries `replicateId` / `datasetId` through to `fit$data`.
- [`read_petab()`](https://sn248.github.io/qspfit/reference/read_petab.md)
  imports a PEtab v1 problem (SBML + observable, measurement, condition
  and parameter tables) as a `qsp_problem`, with no libSBML dependency.
  Unsupported v1 features (preequilibration, steady-state measurements,
  parameter-valued conditions, per-row-varying observable/noise
  parameters) raise clear errors. Needs the suggested `yaml` package.
- [`write_petab()`](https://sn248.github.io/qspfit/reference/write_petab.md)
  exports a `qsp_problem` or a `qspfit` back to a PEtab v1 problem
  (YAML, SBML, and the four tables), so a problem built in R can be
  checked in the Python PEtab tools. A least-squares residual is written
  as a unit Gaussian noise, and a non-unit `weight` as a per-row noise
  standard deviation; dosing events, a custom/`"relative"` residual and
  an `.R`-only model are reported, not written. Needs the suggested
  `yaml` package.
- [`write_qspfit()`](https://sn248.github.io/qspfit/reference/write_qspfit.md)
  /
  [`read_qspfit()`](https://sn248.github.io/qspfit/reference/write_qspfit.md)
  save a fit as plain JSON and read it back into a `qspfit` whose
  [`coef()`](https://rdrr.io/r/stats/coef.html),
  [`vcov()`](https://rdrr.io/r/stats/vcov.html),
  [`summary()`](https://rdrr.io/r/base/summary.html),
  [`fitted()`](https://rdrr.io/r/stats/fitted.values.html) and
  [`residuals()`](https://rdrr.io/r/stats/residuals.html) reproduce the
  original — the serialisable output counterpart of `qsp_problem`. The
  model’s integrator and the objective closure are not stored but
  re-derived on reload from the model’s source (or supplied with
  [`attach_model()`](https://sn248.github.io/qspfit/reference/attach_model.md)).
  Needs the suggested `jsonlite` package.

### Documentation

- New vignette `gprotein`: fits the yeast G protein cycle (Yi et
  al. 2003, BioModels `BIOMD0000000072`, bundled under CC0) to
  experimental data, reproducing the classic SimBiology estimation
  example and demonstrating a composite observable
  `GaFrac = ~ Ga / (Ga + G + Gd)`.
- New vignette `coagulation`: loads and simulates the Nayak et
  al. (2015) human blood coagulation QSP model (65 species, 62
  reactions; BioModels `BIOMD0000000611`, bundled under CC0) and
  reproduces its baseline thrombin-generation curve — a check that
  `qspfit`/`r2sbml` handle a realistically sized QSP model.
