# qspfit (development version)

## Structured problem format

A general, validated way to describe a fitting problem — observables, data,
conditions and the parameter spec — that hand-built problems and importers all
share (see `todo.md`, "structured problem format").

- `qsp_observable()` maps model output to an observed quantity: a one-sided
  formula over states, outputs and estimated observable parameters, a
  per-observable transform (`lin`/`log`/`log10`), and an optional noise model.
  Passed to `qsp_fit()` as `observables = list(name = qsp_observable(...))`.
- When any observable carries a noise model, `qsp_fit()` fits a −2
  log-likelihood objective (estimating the noise parameters) and reports
  AIC/BIC; otherwise it stays weighted least squares, the default. `predict()`
  and `plot()` now evaluate observables, so composite and transformed
  observables round-trip.
- `qsp_problem()` bundles a model, data, conditions, observables and the
  parameter spec into one validated S7 object. `qsp_fit(problem, ...)` fits it.
  Edit a built problem with `set_bounds()`, `fix_parameters()` and
  `free_parameters()`, each returning a revalidated problem; `fixed` parameters
  are held at a value instead of estimated.
- `prepare_data()` accepts PEtab measurement-table column names as aliases
  (`observableId`, `simulationConditionId`, `measurement`) and carries
  `replicateId` / `datasetId` through to `fit$data`.
- `read_petab()` imports a PEtab v1 problem (SBML + observable, measurement,
  condition and parameter tables) as a `qsp_problem`, with no libSBML
  dependency. Unsupported v1 features (preequilibration, steady-state
  measurements, parameter-valued conditions, per-row-varying observable/noise
  parameters) raise clear errors. Needs the suggested `yaml` package.

## Documentation

- New vignette `gprotein`: fits the yeast G protein cycle (Yi et al. 2003,
  BioModels `BIOMD0000000072`, bundled under CC0) to experimental data,
  reproducing the classic SimBiology estimation example and demonstrating a
  composite observable `GaFrac = ~ Ga / (Ga + G + Gd)`.
- New vignette `coagulation`: loads and simulates the Nayak et al. (2015) human
  blood coagulation QSP model (65 species, 62 reactions; BioModels
  `BIOMD0000000611`, bundled under CC0) and reproduces its baseline
  thrombin-generation curve — a check that `qspfit`/`r2sbml` handle a
  realistically sized QSP model.
