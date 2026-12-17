# Package index

## Loading and simulating a model

- [`qsp_model()`](https://sn248.github.io/qspfit/reference/qsp_model.md)
  : Load a QSP model from SBML or from r2sbml-generated code
- [`qsp_simulate()`](https://sn248.github.io/qspfit/reference/qsp_simulate.md)
  : Simulate a QSP model

## Fitting

Estimate parameters, then inspect, predict from and plot the fit.

- [`qsp_fit()`](https://sn248.github.io/qspfit/reference/qsp_fit.md) :
  Estimate QSP model parameters from observed data
- [`print(`*`<qspfit>`*`)`](https://sn248.github.io/qspfit/reference/qspfit-methods.md)
  [`summary(`*`<qspfit>`*`)`](https://sn248.github.io/qspfit/reference/qspfit-methods.md)
  [`coef(`*`<qspfit>`*`)`](https://sn248.github.io/qspfit/reference/qspfit-methods.md)
  [`vcov(`*`<qspfit>`*`)`](https://sn248.github.io/qspfit/reference/qspfit-methods.md)
  [`fitted(`*`<qspfit>`*`)`](https://sn248.github.io/qspfit/reference/qspfit-methods.md)
  [`residuals(`*`<qspfit>`*`)`](https://sn248.github.io/qspfit/reference/qspfit-methods.md)
  [`predict(`*`<qspfit>`*`)`](https://sn248.github.io/qspfit/reference/qspfit-methods.md)
  [`plot(`*`<qspfit>`*`)`](https://sn248.github.io/qspfit/reference/qspfit-methods.md)
  : Methods for fitted QSP models

## Describing a fitting problem

Map model output to measured quantities, and bundle model, data,
conditions and parameters into one validated object.

- [`qsp_observable()`](https://sn248.github.io/qspfit/reference/qsp_observable.md)
  : Define an observable linking model output to observed data
- [`qsp_problem()`](https://sn248.github.io/qspfit/reference/qsp_problem.md)
  : A structured parameter-estimation problem
- [`set_bounds()`](https://sn248.github.io/qspfit/reference/set_bounds.md)
  : Edit a problem's parameter bounds
- [`fix_parameters()`](https://sn248.github.io/qspfit/reference/fix_parameters.md)
  : Fix parameters at a value, removing them from estimation
- [`free_parameters()`](https://sn248.github.io/qspfit/reference/free_parameters.md)
  : Free fixed parameters back into estimation

## PEtab import and export

- [`read_petab()`](https://sn248.github.io/qspfit/reference/read_petab.md)
  : Read a PEtab parameter-estimation problem
- [`write_petab()`](https://sn248.github.io/qspfit/reference/write_petab.md)
  : Write a problem or fit as a PEtab problem

## Saving and reloading fits

- [`write_qspfit()`](https://sn248.github.io/qspfit/reference/write_qspfit.md)
  [`read_qspfit()`](https://sn248.github.io/qspfit/reference/write_qspfit.md)
  : Save and reload a fit as JSON
- [`attach_model()`](https://sn248.github.io/qspfit/reference/attach_model.md)
  : Attach a model to a reloaded fit
