# qspfit

Fit Quantitative Systems Pharmacology (QSP) models to observed data with
gradient-free optimizers.

`qspfit` reads a model from an [SBML](https://sbml.org) file through
[r2sbml](https://github.com/sn248/r2sbml), simulates it with
[deSolve](https://cran.r-project.org/package=deSolve), and estimates
parameters and initial conditions by least squares. The optimizers need only
objective values, never gradients, which suits ODE models whose sensitivities
are expensive or unavailable.

| `method`        | Algorithm                                   | Source                          |
| --------------- | ------------------------------------------- | ------------------------------- |
| `"cmaes"`       | CMA-ES                                      | ensmallen, via RcppEnsmallen    |
| `"de"`          | differential evolution                      | ensmallen                       |
| `"pso"`         | local-best particle swarm                   | ensmallen                       |
| `"sa"`          | simulated annealing                         | ensmallen                       |
| `"cne"`         | conventional neuro-evolution                | ensmallen                       |
| `"spsa"`        | simultaneous perturbation (SPSA)            | ensmallen                       |
| `"nelder-mead"` | Nelder-Mead simplex                         | `stats::optim()`                |
| `"bobyqa"`      | BOBYQA (quadratic model)                    | `minqa` (optional)              |
| `"sbplx"`       | Subplex                                     | `nloptr` (optional)             |

The default is `c("cmaes", "nelder-mead")`: a CMA-ES search followed by a
Nelder-Mead polish. Avoid `"cmaes"` on its own for now, because a
[bug in ensmallen](https://github.com/mlpack/ensmallen/issues/472) often stops
it before the optimum.

## Installation

```r
install.packages("qspfit")
```

or the development version from GitHub:

```r
# install.packages("remotes")
remotes::install_github("sn248/qspfit")
```

Building from source needs a C++ compiler. `r2sbml` is installed from CRAN
along with the other dependencies. On Linux it compiles libSBML, which takes
several minutes and needs CMake and the libxml2 headers.

## Usage

```r
library(qspfit)

# 1. Load a model: an SBML file, or deSolve code written by
#    r2sbml::convertReactions(format = "R").
model <- qsp_model(system.file("examples", "sbmlsimple.xml", package = "r2sbml"))
model
#> <qsp_model> (ODE)
#>   states:     4 (E, S, P, ES)
#>   parameters: 3 (veq_koff, veq_kon, vcat_kcat)
#>   constants:  comp

# 2. Observed data, long (time, name, value) or wide (time + one column per
#    observed state or output).
obs <- data.frame(time = seq(5, 50, by = 5),
                  P  = c(...), ES = c(...))

# 3. Fit: a global search followed by a local polish.
fit <- qsp_fit(model, obs,
               start  = c(veq_kon = 3e5, vcat_kcat = 0.3),
               method = c("cmaes", "nelder-mead"),
               error  = "log", seed = 1)

summary(fit)   # estimates, SEs, 95% CIs, correlations, optimizer steps
plot(fit)      # observations and fitted curves
predict(fit, times = seq(0, 100, by = 1))
```

What else `qsp_fit()` can do:

- **Initial conditions** can be estimated alongside parameters: put a
  state's name in `start`.
- **Bounds** (`lower`, `upper`) and a **scale** per quantity (`"log"`, the
  default, or `"linear"`).
- **Residuals**: `"ls"` (weighted, through a `weight` column), `"log"`,
  `"relative"`, or your own function `(obs, pred, data)`.
- **Several experiments** at once: add an `experiment` column, and give each
  experiment its own fixed values or dosing `events` through `conditions`:

  ```r
  qsp_fit(model, data, start = ...,
          conditions = list(low  = list(values = c(S = 5e-7)),
                            high = list(values = c(S = 2e-6),
                                        events = list(data = dosing))))
  ```

- **Algebraic rules**: models with them are DAEs and are solved with
  `deSolve::daspk()`. Their algebraic states are recomputed for each new set
  of parameters, so the initial values stay consistent.
- **Standard errors** come from a finite-difference Jacobian of the
  residuals at the optimum (`se = TRUE`).
- **Evaluation budget**: `control = list(max_eval = 2000)` limits each
  optimizer. Settings for each method are listed in `?qsp_fit`.

## Limitations

`qspfit` inherits the limitations of r2sbml's deSolve export. The ones that
matter most for fitting:

- **SBML events are not exported**, so give doses as deSolve `events`.
- **Models using `delay` do not run.**

See `vignette("limitations", package = "r2sbml")`.

## Licence

GPL (>= 2).
