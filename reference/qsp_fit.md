# Estimate QSP model parameters from observed data

Fits parameters and/or initial conditions of a
[`qsp_model()`](https://sn248.github.io/qspfit/reference/qsp_model.md)
to observed data by minimising a (weighted) sum of squared residuals
with gradient-free optimizers.

## Usage

``` r
qsp_fit(
  model,
  data,
  start,
  lower = NULL,
  upper = NULL,
  scale = "log",
  method = c("cmaes", "nelder-mead"),
  control = list(),
  error = c("ls", "log", "relative"),
  observables = list(),
  conditions = NULL,
  fixed = NULL,
  t0 = 0,
  sim = list(),
  se = TRUE,
  seed = NULL,
  trace = FALSE
)
```

## Arguments

- model:

  A `qsp_model` from
  [`qsp_model()`](https://sn248.github.io/qspfit/reference/qsp_model.md),
  or a
  [`qsp_problem()`](https://sn248.github.io/qspfit/reference/qsp_problem.md).
  When a `qsp_problem` is given it already carries the data, bounds,
  observables and conditions, so only `method`, `control`, `se`, `seed`
  and `trace` apply and the problem-defining arguments must be omitted.

- data:

  Observed data; see the Data section.

- start:

  Named numeric vector of start values for the quantities to estimate
  (parameters or initial conditions of states), or a character vector of
  their names to start from the model's own values.

- lower, upper:

  Bounds, as named numeric vectors (missing names are unbounded) or
  vectors in the order of `start`.

- scale:

  `"log"` or `"linear"`, either one value for all or a named vector.

- method:

  Optimizer(s), run in turn; see the Optimizers section. The default is
  a CMA-ES search followed by a Nelder-Mead polish.

- control:

  Optimizer settings; see the Optimizers section.

- error:

  Residual: `"ls"`, `sqrt(w) * (obs - pred)`; `"log"`,
  `sqrt(w) * (log(obs) - log(pred))`; `"relative"`,
  `sqrt(w) * (obs - pred) / obs`. Or a function `(obs, pred, data)`
  returning the residual vector.

- observables:

  Named list of
  [`qsp_observable()`](https://sn248.github.io/qspfit/reference/qsp_observable.md)s,
  named by the `name` they predict in `data`. An observable maps the
  model's states and outputs to an observed quantity by a formula, e.g.
  `list(total = qsp_observable(~ ES + P))`, and may introduce extra
  parameters (such as a scale factor) that are estimated alongside the
  model's; give them start values in `start`. A `name` without an
  observable is predicted by the identically named state or output, so
  calls that do not use `observables` are unchanged. An observable may
  also set a `transform` (generalising `error = "log"`) and a `noise`
  model; when any observable has a noise model the objective becomes a
  -2 log-likelihood (with the noise parameters estimated) rather than a
  sum of squares, and `error` and `weight` do not apply.

- conditions:

  Per-experiment settings; see the Experiments section.

- fixed:

  Optional named numeric vector of parameters held fixed at the given
  values instead of estimated; see
  [`qsp_problem()`](https://sn248.github.io/qspfit/reference/qsp_problem.md).

- t0:

  Time of the initial conditions.

- sim:

  List of further arguments for
  [`qsp_simulate()`](https://sn248.github.io/qspfit/reference/qsp_simulate.md)
  used in every simulation, e.g. `list(method = "lsoda", rtol = 1e-8)`.

- se:

  If `TRUE`, compute standard errors from a finite-difference Jacobian
  of the residuals at the optimum.

- seed:

  Optional random seed, for reproducible stochastic optimizers.

- trace:

  If `TRUE`, report progress while optimizing.

## Value

An object of class `qspfit`, with methods for
[`print()`](https://rdrr.io/r/base/print.html),
[`summary()`](https://rdrr.io/r/base/summary.html),
[`coef()`](https://rdrr.io/r/stats/coef.html),
[`vcov()`](https://rdrr.io/r/stats/vcov.html),
[`fitted()`](https://rdrr.io/r/stats/fitted.values.html),
[`residuals()`](https://rdrr.io/r/stats/residuals.html),
[`predict()`](https://rdrr.io/r/stats/predict.html) and
[`plot()`](https://rdrr.io/r/graphics/plot.default.html). Element
`objective` is the objective as a function of a named vector on the
natural scale, handy for profiling.

## Data

`data` is a data frame in either of two layouts:

- **long**: columns `time`, `name` (a state or output of the model) and
  `value`, and optionally `weight` (multiplies the squared residual;
  default 1) and `experiment`;

- **wide**: a `time` column, optionally `experiment`, and one column per
  observed variable, named after it.

Missing values are dropped. Observed variables may be states or the
assignment-rule outputs that r2sbml writes (see `model$outputs`).

## Experiments

Data from several experiments (doses, cell lines, ...) can be fitted
together through an `experiment` column. `conditions` then describes
each experiment as a list, named by experiment, whose elements are lists
with an optional `values` entry (named parameter or initial-condition
values fixed for that experiment) and any further arguments for
[`qsp_simulate()`](https://sn248.github.io/qspfit/reference/qsp_simulate.md),
such as `events` for dosing. Fixed `values` take precedence over
estimates of the same name.

## Parameter scales and bounds

Each estimated quantity is optimised on a `"log"` (default) or
`"linear"` scale, centred on its start value. Bounds are enforced by
projection: the model is simulated at the nearest point within the
bounds and the objective is inflated by the squared distance outside
them, so the optimum always lies within bounds. On the log scale values
must be positive.

## Optimizers

From 'ensmallen' (via 'RcppEnsmallen'):

- `"cmaes"`: covariance matrix adaptation evolution strategy. Controls:
  `lambda` (population, 0 = automatic), `max_iter`, `tolerance`,
  `step_size` (initial sigma on the internal scale, default 0.5). Do not
  rely on it alone: a known bug in 'ensmallen' (present in 3.11.2; see
  <https://github.com/mlpack/ensmallen/issues/472>) makes its step size
  diverge, so it often stops before reaching the optimum. Follow it with
  a local method, as the default does.

- `"sa"`: simulated annealing with an exponential schedule. Controls:
  `lambda` (cooling rate), `max_iter`, `init_temp`, `init_moves`,
  `move_ctrl_sweep`, `tolerance`, `max_tolerance_sweep`,
  `max_move_coef`, `init_move_coef`, `gain`.

- `"de"`: differential evolution. Controls: `pop_size`, `max_gen`,
  `crossover_rate`, `differential_weight`, `tolerance` (negative to
  disable stopping on a generation without improvement; the default).

- `"cne"`: conventional neuro-evolution. Controls: `pop_size`,
  `max_gen`, `mutation_prob`, `mutation_size`, `select_percent`,
  `tolerance`.

- `"pso"`: local-best particle swarm. Controls: `n_particles`,
  `max_iter`, `horizon`, `tolerance`, `exploitation`, `exploration`, and
  `init_range` (half-width of the initial box on the internal scale for
  quantities without finite bounds, default 3).

- `"spsa"`: simultaneous perturbation stochastic approximation, run on
  the logarithm of the objective so that its gains do not depend on the
  objective's scale. Controls: `alpha`, `gamma`, `step_size`,
  `eval_step_size`, `max_iter`, `tolerance`.

From R:

- `"nelder-mead"`:
  [`stats::optim()`](https://rdrr.io/r/stats/optim.html). Controls:
  `max_eval`, `tolerance`.

- `"bobyqa"`:
  [`minqa::bobyqa()`](https://rdrr.io/pkg/minqa/man/bobyqa.html) (needs
  minqa, two or more estimated quantities). Controls: `max_eval`,
  `rhobeg`, `rhoend`.

- `"sbplx"`: Subplex,
  [`nloptr::sbplx()`](https://astamm.github.io/nloptr/reference/sbplx.html)
  (needs nloptr). Controls: `max_eval`, `tolerance`.

Every method also accepts `max_eval`, a budget of objective evaluations
(0 = none for the ensmallen methods). It applies to each method in turn,
not to their total. Several methods can be given; they run in turn, each
starting from the best point of the one before, which is a convenient
way to follow a global search (`"cmaes"`, `"de"`, `"pso"`) by a local
polish (`"nelder-mead"`, `"bobyqa"`). With more than one method,
`control` may be a list of control lists named by method.

## Examples

``` r
sbml <- system.file("examples", "sbmlsimple.xml", package = "r2sbml")
model <- qsp_model(sbml)

# Simulate data with known parameters, then perturb the start values.
truth <- c(veq_kon = 1e6, vcat_kcat = 0.1)
times <- seq(0, 50, by = 5)
sim <- qsp_simulate(model, times, values = truth)
obs <- data.frame(time = times, P = sim$P)

fit <- qsp_fit(model, obs, start = c(veq_kon = 3e5, vcat_kcat = 0.3),
               method = c("cmaes", "nelder-mead"), seed = 1)
summary(fit)
#> $table
#>           start     estimate           se   rse_pct     lower_95     upper_95
#> veq_kon   3e+05 9.305364e+05 2.208692e+04 2.3735687 8.818900e+05 9.818662e+05
#> vcat_kcat 3e-01 1.028523e-01 9.811607e-04 0.9539516 1.006565e-01 1.050959e-01
#>           scale
#> veq_kon     log
#> vcat_kcat   log
#> 
#> $value
#> [1] 5.321556e-19
#> 
#> $objective_type
#> [1] "SSR"
#> 
#> $n_obs
#> [1] 11
#> 
#> $df
#> [1] 9
#> 
#> $sigma
#> [1] 2.431633e-10
#> 
#> $aic
#> [1] NA
#> 
#> $bic
#> [1] NA
#> 
#> $steps
#>        method        value n_eval seconds
#> 1       cmaes 2.018713e-16    489   0.706
#> 2 nelder-mead 5.321556e-19     93   0.154
#> 
#> $error
#> [1] "ls"
#> 
#> $cor
#>              veq_kon  vcat_kcat
#> veq_kon    1.0000000 -0.9996775
#> vcat_kcat -0.9996775  1.0000000
#> 
#> attr(,"class")
#> [1] "summary.qspfit"
```
