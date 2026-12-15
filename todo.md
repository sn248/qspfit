# todo

Planned work and known gaps. Each item notes how it was scoped, so it can be
confirmed before being acted on.

## Sensitivity analysis and virtual populations

Scoped 2026-11-15 against the 0.0.0.9000 package (PR #1). I prototyped three
things on the r2sbml example models:

- **Simulation cost.** `qsp_simulate()` takes about 1.3 ms for
  `sbmlsimple` (4 states, 51 times) and 3 ms for the `sbmlalgebraicrules`
  DAE.
- **Forked parallel batches.** 400 simulations took 0.46 s serially and
  0.31 s with `mclapply` on 4 cores, with identical results. At about 1 ms
  per simulation the fork overhead outweighs the work.
- **Finite-difference local sensitivities.** Normalised sensitivities of `P`
  with respect to the log parameters look right: `vcat_kcat` is near 1 early
  and falls as substrate runs out.

Installed and usable as `Suggests`: `lhs`, `spacefillr` (Sobol sequences),
`future.apply`, `mvtnorm`, `progressr`. Not installed: `sensitivity`.

The three features share most of their machinery. Build that first:

### 0. Shared foundations (prerequisite)

- **`qsp_simulate_batch(model, values, times, conditions, ...)`.** `values`
  is a matrix or data frame with one row per parameter set. It returns
  long-form results with an `id` column and records failed simulations
  (as NA rows plus a `status` column) instead of stopping. Run in parallel
  through `future.apply`, so the user picks the backend with `future::plan()`
  and nothing is hard-wired to forking (Windows has no fork). Report progress
  through `progressr`. Every later feature calls this, and `qsp_fit()`'s
  multi-experiment loop can move onto it too.
- **Random numbers that don't depend on the parallel backend.** Draw every
  sample in the parent process before dispatching, so a seed reproduces a
  run whatever `plan()` is. Then only the integrator runs in the workers.
- **A parameter-distribution spec, `qsp_dist()`**, shared by global
  sensitivity analysis and virtual populations:
  `qsp_dist(kon = lognormal(1e6, cv = 0.3), kcat = uniform(0.05, 0.2), S = fixed(1e-6), cor = ...)`.
  Marginals: `uniform`, `loguniform`, `normal`, `lognormal`, `truncnormal`,
  `fixed`, `empirical(x)`. Correlation through a Gaussian copula on the
  marginals' quantiles. `qsp_dist(fit)` builds a multivariate normal on each
  quantity's fitting scale from `vcov(fit)`, which covers parameter
  uncertainty. It needs a `sample(dist, n, method = c("random", "lhs", "sobol"))`
  generic.
- **Output summaries.** Global sensitivity and virtual-population selection
  work on scalar outputs, not trajectories. The user passes
  `outputs = list(auc_P = auc("P"), cmax = max_of("ES"), P24 = at("P", 24))`
  or any `function(sim) -> number`. Write helpers `at()`, `auc()`
  (trapezoidal), `max_of()`, `min_of()`, `time_of_max()` and
  `time_above()`. Time-resolved indices then mean a summary per output time.
- **A compiled simulation backend (decide before phase 2).** Real QSP models
  (50–500 states, stiff) evaluated through an R `massBalances` will take
  roughly 50 ms to 1 s per simulation. Sobol indices need N(p + 2)
  simulations: p = 30 parameters and N = 2000 is 64,000 simulations, about
  1.8 h serially at 100 ms each. r2sbml already exports `mrgsolve` and
  `rxode2` code, and both packages are installed, so add
  `qsp_model(file, backend = "mrgsolve")` behind the same interface. rxode2
  also simulates many subjects in one compiled call, which suits virtual
  populations directly. Risk: confirm that r2sbml's mrgsolve/rxode2 exports
  match the deSolve one on the example models (the DAE model is not
  supported there; r2sbml warns).

### 1. Local sensitivity analysis

`qsp_local_sens(x, times, outputs = NULL, params = NULL, values = NULL, h = 1e-4, normalise = "log")`

- `x` is a `qsp_model` (evaluated at `values`, or at the model's own values)
  or a `qspfit` (evaluated at the estimates, with the data's experiments and
  conditions).
- Central differences on log parameters, as the prototype and
  `uncertainty()` in `R/fit.R` already do. Factor the shared Jacobian code
  into one internal function. The cost is 2p simulations, so batch them.
  Linear-scale parameters, and outputs that cross zero, use absolute or
  semi-normalised coefficients (`normalise = "none" | "param" | "log"`).
- Returns a tidy data frame (`time`, `output`, `param`, `value`) with
  methods for:
  - `plot()`: sensitivity over time for each output, and a heatmap of
    parameter × output for scalar summaries;
  - ranking: `summary()` gives the time-integrated |S|.
- **Identifiability**, which is what fitting needs most. From the
  sensitivity matrix at the data's times:
  - collinearity index of parameter subsets (Brun et al., 2001), and
    `qsp_identifiability(fit)` listing subsets whose index is above
    about 10–20;
  - the eigenvalues and condition number of the Fisher information.

  This explains the "Jacobian is singular" warning `qsp_fit()` gives today.
- Profile likelihood: `qsp_profile(fit, param)` refits with one parameter
  fixed on a grid, using the existing optimizers and `fit$objective`. This is
  the gradient-free route to practical identifiability and to intervals that
  are better than Wald intervals. It is expensive (grid × fit), so it belongs
  after batching.
- Finite differences stay the fallback. Document that `rtol` must be about
  100× smaller than `h`.

Effort: small. Tests compare against an analytic sensitivity of a model
with a closed-form solution (first-order decay) and against the prototype
numbers.

#### Forward sensitivities with CVODES from sundialr

Scoped 2026-11-15 by prototyping against sundialr 0.2.1 (installed, and
maintained alongside this package in `../sundialr`).

`sundialr::cvodes(time_vector, IC, input_function, Parameters, reltolerance, abstolerance, SensType, ErrCon, jacobian, sensitivity)`
integrates CVODES forward sensitivity equations. It takes the right-hand
side as `function(t, y, p)` returning `ydot`. When `sensitivity = NULL`,
CVODES approximates the sensitivity right-hand side by difference quotients.

**Prototype results:**

- **First-order decay** `y' = -k y`: dy/dk matches the analytic `-t y0 e^(-kt)`
  to 7 digits.
- **`sbmlsimple`**: normalised sensitivities of `P` with respect to all three
  parameters agree with central finite differences of `qsp_simulate()` to
  2e-7 (`rtol = 1e-10`, `ErrCon = TRUE`). Note: sundialr 0.2.1 ignored `ErrCon`,
  so this ran without sensitivity error control; see the status note below.
- **Adapter.** The r2sbml `massBalances` reads states and parameters by name
  and returns `list(derivs, outputs)`. cvodes passes unnamed vectors and
  wants a plain vector. A closure bridges the two. It also holds the fixed
  parameters, so only the parameters of interest are passed as
  `Parameters`, which keeps the system to n·p_sel equations:

  ```r
  rhs <- function(t, y, p) {
    names(y) <- state_names; names(p) <- sens_names
    model$rhs(t, y, c(p, fixed))[[1]]
  }
  ```
- **Cost.** On this 4-state, 3-parameter model one cvodes call (11–22 ms) is
  *slower* than 2p deSolve solves (6 ms). The difference-quotient
  sensitivity right-hand side calls the R function about p extra times per
  internal step, which costs about as much as finite differences. What
  CVODES buys is accuracy and error control on the sensitivities
  (`ErrCon = TRUE`, effective from sundialr 0.2.2), with no step size `h`
  to tune. That matters on stiff
  models and on sensitivities near zero, where finite differences lose
  digits. It becomes faster only with an analytic `sensitivity` function
  (see below).

**Plan in qspfit:**

- `qsp_local_sens(..., method = c("auto", "cvodes", "fd"))`. `"auto"` picks
  CVODES when all of these hold:
  - sundialr is installed (`Suggests: sundialr (>= 0.2.2)`);
  - the model is an ODE;
  - every entry in the experiment's `events` uses `method = "add"` at a
    fixed time with a fixed value, i.e. no dose amount or dose time is
    among the parameters being differentiated (cvodes carries yS across a
    dose unchanged, which is only right when the dose depends on no
    parameter).

  Sensitivities with respect to initial conditions go through cvodes'
  `sensIC` argument (new in 0.2.2); their blocks follow the parameter
  blocks, in the order given.

  deSolve-style `events` (`var`, `time`, `value`, `method = "add"`) map
  directly onto cvodes' `Events` (new in 0.2.2): a data frame of 1-based
  state index (`match(var, state_names)`), time and value. Events at the
  first output time add to the initial state. The result keeps one row per
  output time, and a row at a dose time reports the state just after the
  dose. Check that deSolve (`qsp_simulate()`) reports the same at a dose
  time before comparing the two paths row by row.

  Use `ErrCon = TRUE`. With the difference-quotient sensitivity RHS it
  cannot reach `rtol` near 1e-10 (the quotients are too noisy for the error
  test and CVODES runs out of steps); 1e-9 or looser works, and an analytic
  `sensitivity` function works at 1e-10. Default `rtol` to 1e-8 for the
  cvodes path.

  Otherwise it picks finite differences and says why in a message. An
  explicit `"cvodes"` errors on any of those instead of falling back.
- Internal `cvodes_sens(model, times, values, params, rtol, atol)` returns
  states and an n_times × n_states × n_params array, named. It hides the
  adapter and the column order. Read the columns **parameter-major**: all
  states with respect to p1, then all with respect to p2
  (`sens[, 1 + n_y * (j - 1) + i]` is dy_i/dp_j). Pin that order in a test
  (see bug 1 below).
- **Sensitivities of assignment-rule outputs** (`S1`, `S2`), which cvodes
  does not return: use the chain rule at each output time,
  `dg/dp = (∂g/∂y) yS + ∂g/∂p`. The partial derivatives come from finite
  differences of `model$rhs`'s second return value. That is algebra on the
  saved states, with no extra integration, so it stays cheap and accurate.
- Reuse it for the `qsp_fit()` standard errors and the identifiability
  diagnostics: the residual Jacobian is `-sqrt(w) * dy/dθ`, adjusted for
  the log or relative residual. Keep finite differences for custom residual
  functions.
- **Analytic sensitivity right-hand side (later):** `J %*% yS + df/dp`
  built from symbolic derivatives of the generated `massBalances`
  expressions. Two ways to get them:
  - `Deriv::Deriv` on the parsed R expressions, in qspfit;
  - r2sbml emitting the Jacobian, if libSBML's `ASTNode::derivative()` is
    available in the bundled version (check this).

  Either removes the p extra right-hand-side calls per step and supplies the
  `jacobian` argument too. Only worth doing after the plain version works
  and a real model shows the cost.
- Tests:
  - decay against the analytic answer;
  - `sbmlsimple` against finite differences (tolerance 1e-5);
  - a column-order regression test with two parameters whose sensitivities
    differ in sign;
  - the `"auto"` fallback messages.

**Gaps in sundialr 0.2.1** (found while prototyping) are listed in
`../sundialr/dev/qspfit-suggestions.md`, in the sundialr repo.
**Status 2026-11-22:** items 1–5 and 7 are fixed in sundialr 0.2.2 (PR #22,
not yet on CRAN): the docs give the real column order, `ErrCon` defaults to
`FALSE`, the states come back as `attr(result, "solution")`, `sensIC` gives
initial-condition sensitivities, and the names on `IC` reach the callbacks,
so the adapter no longer needs `names(y) <- state_names` (it still merges
the fixed parameters and returns a plain vector), and `Events` restarts
the integration at each fixed dose, carrying the sensitivities across.
Still open: 6 (IDAS), so DAE models stay on finite differences, as do
experiments whose dose amounts or times are parameters.

Also fixed in 0.2.2, not in the original list: `ErrCon` was validated but
never passed to CVODES, so `ErrCon = TRUE` did nothing in 0.2.1 and the
prototype numbers above were obtained without sensitivity error control.
It now works (about 30x more accurate sensitivities at `rtol = 1e-5` on a
test chain), with the tight-tolerance caveat noted in the plan above.
Re-run the `sbmlsimple` comparison against 0.2.2 before relying on it.

### 2. Global sensitivity analysis

`qsp_gsa(model, dist, outputs, method = c("morris", "sobol", "prcc", "efast"), n, ...)`

| Method | Cost (simulations) | Gives | Use |
| --- | --- | --- | --- |
| Morris elementary effects | r(p + 1), r = 10–50 | μ*, σ per parameter | screening many parameters cheaply |
| Sobol / Saltelli | N(p + 2), N = 500–5000 | first-order S_i, total S_Ti, bootstrap CIs | variance decomposition on the screened subset |
| LHS-PRCC | N, N ≈ 500–2000 | partial rank correlation, p-values | monotone relationships; common in QSP papers |
| eFAST | about 65p minimum | S_i, S_Ti | cheaper alternative to Sobol (optional) |

- **Implement the estimators natively; don't depend on `sensitivity`.**
  They are short and well defined:
  - Saltelli A/B/AB_i sampling with the Jansen total-effect and Saltelli
    (2010) first-order estimators;
  - Morris with Campolongo's improved trajectories;
  - PRCC via rank regression residuals.

  `sensitivity` is large and has its own model-calling conventions that
  fight batch simulation. Use it in tests as a reference
  (`Suggests: sensitivity`): compare against `soboljansen()` and
  `morris()` on the Ishigami function, which has known analytic indices.
- Sampling through `qsp_dist`, so correlated inputs are possible. Sobol
  indices assume independent inputs, so warn when `cor` is set and point to
  PRCC, or to Shapley effects (later).
- Sample by quasi-random Sobol sequences (`spacefillr`) for Sobol, with
  `lhs` for PRCC and pseudo-random as a fallback when they are not
  installed.
- Simulations that fail must not be silently dropped: that biases Sobol
  estimators. Report the count. Saltelli designs need complete rows, so drop
  whole A/B/AB_i blocks and warn. Refuse to continue past a failure fraction
  (default 5%).
- Time-resolved indices: `outputs` evaluated at each of `times`, then
  `plot()` shows S_Ti(t) as stacked areas.
- Convergence: `n` can be a vector (`c(500, 1000, 2000)`). The design is
  extended by later points of the same Sobol sequence, and the indices are
  reported for each `n`, so the user can see whether they have stabilised
  without recomputing.

Effort: medium. Mostly estimator code and tests; the cost is the batch
simulation work done in phase 0.

### 3. Virtual population simulation

Three levels, in increasing difficulty. Ship them in this order:

**3a. Sampled populations and prediction intervals**

`qsp_vpop(model, dist, n, times, conditions = NULL, outputs = NULL)`
samples `dist`, simulates each virtual patient (VP) under each condition
(dosing regimens through `events`, as in `qsp_fit()`), and returns a
`qsp_vpop` object holding:

- the sampled parameters;
- trajectories, kept or dropped with `keep = "summary"` to save memory;
- output summaries.

Methods:

- `summary()` gives percentiles per time and output;
- `plot()` shows median and 5–95% bands, overlaying observed data when
  given (a VPC-style check);
- `as.data.frame()`.

`qsp_vpop(fit, n)` samples from `qsp_dist(fit)`, which gives parameter
uncertainty bands for a fitted model. Effort: small once phase 0 exists.

**3b. Plausible patients**

Following Allen et al. (2016) and Rieger et al. (2018):

- `constraints` sets physiological ranges on outputs, e.g.
  `list(baseline_E = c(0.3, 0.7), P24 = c(1e-7, 5e-7))`.
- Draw candidate parameter sets from wide bounds (`qsp_dist` of uniforms).
- For each candidate, minimise the constraint violation with a cheap local
  method: `"nelder-mead"` / `"bobyqa"`, reusing `run_optimizer()` and
  `max_eval`.
- Keep the candidates that reach zero violation.

The acceptance rate is reported. Many QSP models accept under 1% of raw
samples, which is why the optimisation step exists. Effort: medium, and the
existing optimizer plumbing carries most of it.

**3c. Selecting or weighting a virtual population to match clinical data**

Given target distributions of observed outputs (marginals, or a
multivariate normal from published means/SDs/correlations):

- **Allen et al. (2016) acceptance–rejection**: accept each plausible
  patient with probability proportional to the ratio of target to plausible
  density in output space. Estimate the density with a kernel density
  estimate; the scale factor is optimised to maximise the goodness of fit.
- **Prevalence weighting** (Klinke 2008; Schmidt et al. 2013): give each
  plausible patient a weight, optimised with a K-S / chi-square objective
  against target histograms. This keeps all plausible patients, so no
  computation is thrown away.

Report fit-to-target diagnostics: K-S statistics per output, and the
effective sample size of the weights. Effort: large. Each method needs its
own validation on a synthetic target with a known answer.

### Suggested order and releases

1. Phase 0 batch + `qsp_dist` + output helpers, and local sensitivity with
   identifiability (0.1.0). Use finite differences first, then CVODES from
   sundialr 0.2.2, which fixes bugs 1–5 (including dosing via `Events`) and
   makes `ErrCon` take effect.
2. Morris + Sobol + PRCC, and virtual populations 3a (0.2.0).
3. Compiled backend (`mrgsolve`/`rxode2`). This blocks realistic model
   sizes for 2 onwards, so pull it forward if the first real model is
   large.
4. Profile likelihood; plausible patients (3b).
5. Virtual-population selection (3c); eFAST; Shapley effects for
   correlated inputs.

### Open questions

- Which real model is the first target? Its size and stiffness decide
  whether the compiled backend comes before phase 2.
- Should virtual populations carry inter-individual variability on initial
  conditions as well as parameters? `qsp_dist` can treat states like
  parameters, as `qsp_fit()` already does. Yes unless there is a reason
  not to.
- Plotting stays in base graphics, as now, or moves to ggplot2 in
  `Suggests` for faceted band plots. Faceting VPCs in base graphics is
  awkward; ggplot2 as an optional dependency is probably worth it here.

## Observed data, model output and experiment input: a structured problem format

Scoped 2026-11-18, reframed 2026-11-29 (two general pillars; S7 for the
containers). From reading `R/data.R`, `R/fit.R` and `R/simulate.R`, with no
prototype. `yaml` is installed (needed as `Suggests` for PEtab); TSV tables
read with `utils::read.delim`; `S7` is a candidate dependency (see "S7 or
S3?" below). No other dependency is needed.

Today `qsp_fit()` takes a long or wide data frame (`experiment`, `time`,
`name`, `value`, `weight`) and a `conditions` list keyed by experiment,
whose entries hold `values` overrides and `events`, plus start values and
bounds as separate arguments. Two things stop this generalising:

- an observed `name` must *be* a model state or assignment-rule output
  (`prepare_data()`, `data.R:40-47`): no `scale * P + offset`, no `A + B`,
  no "the assay reads total bound"; the measurement's `name` and the model
  output are forced to be the same string;
- there is no single object that binds model + data + conditions +
  observables + parameter spec, so the "what to fit" problem is scattered
  across `qsp_fit()`'s 14 arguments, and every reader and the website has to
  assemble those pieces loosely.

The plan keeps the long data frame as the on-disk measurement format and
adds **two general pillars**, with everything else a consumer of them:

1. **`qsp_observable()` — the output↔observation mapping** (§1). A formula
   over states/outputs (plus observable parameters), a transform and a noise
   model. The one part that adds capability, and the only thing that
   decouples a measurement's `name` from a model internal.
2. **`qsp_problem` — the structured container** (§2). One validated object
   holding model, data, conditions, observables and the parameter spec.
   `qsp_fit(problem, ...)` fits it. The readers (§4 NONMEM, §5 PEtab) and
   qspfit.org all *produce* a `qsp_problem`; they are not separate formats.

The output counterpart is **plain-data result objects** (§6): `qspfit` and
simulation results serialisable to JSON and back, so a fit is the same
structured thing whether built in R or returned by the website.

The containers are a good fit for **S7** (typed, validated properties); the
"S7 or S3?" decision is recorded below.

| PEtab table | Maps to in qspfit |
| --- | --- |
| measurements (`observableId`, `simulationConditionId`, `time`, `measurement`, `noiseParameters`, `replicateId`) | `data` (`name`, `experiment`, `time`, `value`, and `weight` or noise) |
| conditions (`conditionId`, plus one column per parameter, species or compartment) | `conditions[[id]]$values` |
| observables (`observableFormula`, `observableTransformation`, `noiseFormula`, `noiseDistribution`) | `qsp_observable()` (§1) |
| parameters (`parameterScale`, `lowerBound`, `upperBound`, `nominalValue`, `estimate`) | `qsp_problem` fields: `start`, `lower`, `upper`, `scale`, fixed values |

### 1. Observables and noise models (prerequisite)

This is the one part that adds capability; the readers are mapping work on
top of it.

- **`qsp_observable(formula, transform = "lin", noise = ...)`**, passed as
  `qsp_fit(..., observables = list(total = qsp_observable(~ ES + P)))`.
  - `formula` is a one-sided formula over states, outputs and extra
    observable parameters (e.g. `~ scale_P * P + offset_P`). Evaluate it on
    the simulation data frame inside `make_residual_fun()`, where the
    prediction is currently picked out with `out[[nm]]`.
  - Observable parameters that are not in the model are estimated like
    model parameters. `param_spec()` must accept them, and they must be
    removed from `values` before `qsp_simulate()` is called. Later: profile
    out scaling and offset analytically (they are linear given the
    simulation), which removes them from the optimizer.
  - `transform`: `"lin"`, `"log"`, `"log10"` per observable. This
    generalises today's global `error = "log"`.
  - A data `name` that is a state or output and has no observable entry
    keeps an identity observable, so existing calls behave as now.
- **Noise model**: `noise = ~ sigma` (constant), `~ sigma * pred`
  (proportional) or `~ sqrt(a^2 + (b * pred)^2)` (combined), where `sigma`,
  `a`, `b` are numbers or estimated parameters. Normal only at first;
  Laplace later.
- **The objective changes when any sigma is estimated.** Then the
  objective is −2 log-likelihood, `sum(r^2 / sigma^2 + 2 log sigma)`, not
  the SSR. Things that assume an SSR need updating:
  - `make_objective()` and the residual function's return value (return
    the log-sigma term alongside the residual vector);
  - `uncertainty()`: the Gauss–Newton covariance from the residual
    Jacobian no longer holds. Use a finite-difference Hessian of the
    objective (cost about 2p² simulations), or the Fisher information with
    sigma parameters added;
  - `summary.qspfit()` prints "Objective (SSR)" and a residual SD; print
    −2LL, AIC and BIC instead, and the estimated sigmas in the table;
  - `fit$objective`, which the planned `qsp_profile()` uses.
  When every sigma is fixed, the problem stays least squares with
  `weight = 1 / sigma^2`. Error if a data row has both a non-default
  `weight` and an observable with a noise model.
- **Interaction with sensitivity analysis.** The residual Jacobian that
  local sensitivity and identifiability will reuse (the sensitivity
  analysis section above) must
  go through the observable formula and transformation. Do this phase
  before that code is written, or factor the Jacobian so the observable is
  a separate chain-rule step.
- Keep `error` as a shortcut: `error = "log"` means `transform = "log"` on
  every observable; `error = function(...)` still overrides everything.
- Tests:
  - an observable `~ A + B` fitted to data simulated with known
    parameters;
  - an estimated scale factor recovered on synthetic data;
  - an estimated proportional sigma recovered (within a tolerance) from
    data with known noise, with a fixed seed;
  - existing tests unchanged.

Effort: medium. Most of it is in `make_residual_fun()`, `make_objective()`
and `uncertainty()`.

### 2. `qsp_problem` — the structured container

**Status: implemented** (`R/problem.R`). `qsp_problem()` is an S7 class with a
custom constructor that runs `prepare_data()` / `resolve_observables()` /
`prepare_conditions()` / `param_spec()` once and stores the prepared forms;
`qsp_fit()` branches on `S7::S7_inherits(model, qsp_problem)` and both entry
points share a `fit_problem()` core, so building from a model internally
builds a problem (one validation path). The "immutable once validated"
mutating helpers now ship too: `set_bounds()`, `fix_parameters()` and
`free_parameters()` each return a revalidated new problem, backed by a
`fixed` property (named non-estimated values, model or observable parameters)
that `qsp_fit()` folds into the residual. Still deferred: "swap a rate law"
(model editing, needs r2sbml).

One validated object holding everything needed to fit: `model` (a
`qsp_model`), `data` (canonical long form, §3), `conditions` (per
experiment: `values` and `events`), `observables` (a named list of
`qsp_observable`s, §1), and the parameter spec — `start`, `lower`, `upper`,
`scale` and the fixed (non-estimated) values. Built from R, then fitted:

```r
prob <- qsp_problem(model, data, observables = ..., start = ..., ...)
fit  <- qsp_fit(prob, method = "cmaes")
```

- **Why first, not a by-product of the PEtab reader.** It is the in-memory
  format that hand-built problems, `read_nonmem()`, `read_petab()` and the
  website all converge on. Defining it up front collapses `qsp_fit()`'s
  signature to `(problem, method, control, se, seed, trace)`, gives one
  thing to validate, `print()` and round-trip, and turns the readers into
  "produce a `qsp_problem`" instead of returning a loose `list(data,
  conditions)`.
- **Validation in one place.** The names in `data`, `conditions`, the
  observables and the parameter spec must agree with the model and with each
  other: every observed `name` resolves to an observable; every observable
  parameter is either in the model or in the parameter spec; conditions name
  real experiments and real model quantities; bounds bracket the starts.
  That is what `prepare_data()` / `prepare_conditions()` / `param_spec()`
  check today, pulled into the constructor so it runs once, wherever the
  problem came from.
- **Immutable once validated.** Edits (change a bound, fix a parameter, swap
  a rate law) go through small helpers that revalidate, so the website's
  model-editing step cannot hand `qsp_fit()` an invalid problem.

Effort: small to medium — mostly relocating existing checks behind a
constructor.

### 3. Data-frame conventions

**Status: implemented** (the aliases and passthrough; censoring deferred).

- `prepare_data()` accepts PEtab column names as aliases:
  `observableId` → `name`, `simulationConditionId` → `experiment`,
  `measurement` → `value`. **Done** — only applied when the target column is
  absent, so explicit columns win.
- Keep `replicateId` and `datasetId` through to `fit$data`. **Done** — carried
  through long form and never treated as wide-form observation columns.
  (Using them to group in `plot()` is a later `plot()` enhancement.)
- Later: censoring. A `lloq` column (or PEtab's `censoring` extension)
  handled by the M3 method (likelihood of being below the limit). Needs
  the likelihood objective from §1. **Still to do.**

Effort: small.

### 4. `read_nonmem(df, cmt = ..., covariates = NULL)`

Returns a `qsp_problem` (§2) ready for `qsp_fit()`, and later for
`qsp_vpop()`.

- Each `ID` becomes an `experiment`.
- `EVID = 0` (or `MDV = 0`) rows become observations. The observed
  quantity comes from `DVID` if present, otherwise from `CMT`.
- `EVID = 1` rows become deSolve `events` (`var`, `time`, `value`,
  `method = "add"`) in `conditions[[ID]]$events`. `ADDL` / `II` are
  expanded into explicit doses.
- `cmt` maps NONMEM compartment numbers (or `DVID` values) to model states
  for doses and to observables for observations, e.g.
  `cmt = list(dose = c("1" = "A_gut"), obs = c("2" = "C_plasma"))`.
  There is no automatic mapping; error on unmapped values.
- `covariates` maps time-constant columns to model parameters, e.g.
  `c(WT = "body_weight")`, giving `conditions[[ID]]$values`. Error if a
  mapped covariate changes within an ID (time-varying covariates need
  forcings; not planned).
- **Not supported at first, with clear errors:**
  - `RATE > 0` (zero-order infusions). deSolve events are instantaneous,
    so an infusion needs a rate parameter in the model switched on and
    off by events. Possible later via an `infusion = c("1" = "k_in")`
    mapping; the mrgsolve/rxode2 backend handles infusions natively.
  - `SS` (steady-state dosing), `EVID = 3/4` (resets).
- **Risk: amounts vs concentrations.** `AMT` is an amount. If r2sbml's
  states are concentrations (species without `hasOnlySubstanceUnits`), a
  bolus must add `AMT / V`. Check what r2sbml exports on an example model
  and either divide by the compartment size or document that `cmt` must
  point at an amount state.
- Tests: a one-compartment oral model with multiple doses via `ADDL`, two
  IDs with different weights, round-trip against hand-built `events`.

Effort: small to medium.

### 5. `read_petab(yaml)`

**Status: implemented** (`R/petab.R`), PEtab v1 core. Reads the YAML + four
TSV tables, builds `qsp_observable`s (with observableParameter/noiseParameter
placeholder substitution and observableId→`pred` in noise formulas), maps the
parameter table to start/bounds/scale + `fixed` (estimate = 0), and the
condition table to per-experiment `values`. The measurement table is passed
through with its native PEtab columns, which `prepare_data()`'s §3 aliases
rename. `yaml` is a new `Suggests` (checked at runtime). Clear errors on the
deferred features below. **Still to do:** preequilibration, steady-state
(`time = inf`) measurements, per-row-varying observable/noise parameters,
PEtab v2, and bundling Benchmark-Models-PEtab fixtures in `inst/extdata`
(current tests build a synthetic v1 problem in a tempdir).

Returns a `qsp_problem` (§2); `qsp_fit(problem, method = ...)` then fits it.

- Target PEtab **v1** (`format_version: 1`); error on other versions.
- Read `sbml_files` with `qsp_model()`. Only one model per problem.
- **Conditions table**: numeric entries become `values`; `NaN` keeps the
  model's value. Entries that name another parameter (allowed by PEtab)
  are not supported at first; error.
- **Parameters table**: `estimate = 1` rows give `start = nominalValue`,
  `lower`/`upper` (PEtab bounds are on the linear scale, as qspfit's are),
  and `scale` (`lin` → `"linear"`, `log`/`log10` → `"log"`; equivalent for
  the optimizer). `estimate = 0` rows become fixed values in every
  condition. Priors (`objectivePriorType`, ...) ignored with a warning
  until there is a likelihood objective that can take them.
- **Measurements**: `observableParameters` and `noiseParameters` are
  per-row overrides of placeholders such as `observableParameter1_obsA`.
  Support numeric values and parameter ids; each distinct override set is
  handled inside the observable evaluation, not by splitting experiments.
- **Not supported at first, with clear errors:**
  - `preequilibrationConditionId` (simulate to steady state under one
    condition, then switch). Needs a steady-state solver
    (`rootSolve::runsteady`, a new `Suggests`) or a long simulation.
    Common in PEtab benchmark problems, so it is the first thing to add
    after the basic reader.
  - `time = inf` (steady-state measurements); same machinery.
  - Mapping tables and visualisation tables (ignore visualisation).
- **Test fixtures.** Use small problems from the PEtab benchmark
  collection (`Benchmark-Models-PEtab` on GitHub), e.g. a model without
  preequilibration. Copy one or two into `inst/extdata` (check the
  licence) and compare the objective at the published nominal parameters
  against the reported value. This also tests whether r2sbml converts
  those SBML files; expect some not to, and record which.

Effort: medium, larger with preequilibration.

### 6. Plain-data result objects (the output counterpart)

**Status: implemented** (`R/serialize.R`). `write_qspfit()` / `read_qspfit()`
serialise a `qspfit` to JSON and back via `jsonlite` (a new `Suggests`),
splitting the fit into data (estimates, se/vcov/ci, the spec, the data frame,
the observable / condition / error specs, a compact model descriptor) and the
re-derivable `objective` closure, which is rebuilt on reload with
`make_fit_objective()` rather than stored. The model itself is not stored, only
a pointer to its source (its file, and its code when built with
`keep_code = TRUE`); it is rebuilt on reload when reachable so `predict()` /
`plot()` work, otherwise the reloaded fit is data-only and `attach_model()`
supplies one. The round-trip test reproduces `coef()`, `vcov()`, `summary()`
and `fitted()`. (`fit$fixed` is now stored on the result, which this needed.)
Deferred: a standalone serialiser for `qsp_problem` and for raw simulation
results (both are covered in practice by the fit's data).

Make `qspfit` and simulation results serialisable to JSON (`jsonlite`) and
back, without the closures they hold today (`model$rhs`, the stored
`objective` function, environments). Then a fit is the same structured
thing whether built in R or returned by the website, and can be saved,
downloaded and reloaded. This is the output half of the structured format;
the input half is `qsp_problem` (§2).

- Split a `qspfit` into **data** (par, se, vcov, ci, steps, value, n_obs,
  df, the `data` frame, the parameter spec, the error/observable spec) and
  **re-derivable closures** (`objective`, the residual function), rebuilt on
  demand from the problem + estimates rather than stored.
- Round-trip test: `fromJSON(toJSON(fit))` reproduces `coef()`, `vcov()`,
  `summary()` and `fitted()`.
- Pairs naturally with `qsp_problem`, which is already the serialisable
  description of what was fitted.

Effort: small to medium — the work is deciding what is stored vs recomputed.

### 7. `write_petab(problem_or_fit, dir)`

**Status: implemented** (`R/write-petab.R`). Writes the YAML, the SBML model
(copied from the model's source file) and the four tables from a `qsp_problem`
or a `qspfit` (a fit's estimates become the nominal values; a problem's start
values do). PEtab is likelihood-based, so a least-squares observable is written
with a unit Gaussian noise and a non-unit measurement `weight` w as a per-row
noise standard deviation 1/sqrt(w) (`noiseParameter1_<id>`), which reproduces
the weighted SSR; a global `error = "log"` becomes `observableTransformation =
log`. The written problem round-trips through `read_petab()`, and a `petablint`
test validates it when the Python tool is installed (skipped otherwise). Needs
the suggested `yaml` package. Not represented, each reported not written: an
`.R`-only model (no SBML to copy — an error), dosing `events` in conditions, a
custom or `"relative"` residual, and priors.

Write the tables and YAML from a `qsp_problem` or `qspfit`, so a problem
built in R can be checked in AMICI/pyPESTO or COPASI. Validate the output
with the Python `petablint` in a test that is skipped when it is not
installed.

### Suggested order

1. `qsp_observable()` and the noise/likelihood objective (§1), before the
   sensitivity work's Jacobian code, since both rewrite the residual
   function.
2. `qsp_problem` (§2) with S7, folding in the existing data / condition /
   parameter checks; `qsp_fit(problem, ...)`.
3. Canonical data schema and aliases (§3), then `read_nonmem()` (§4).
4. `read_petab()` (§5) without preequilibration, then with it.
5. Plain-data result objects (§6).
6. Censoring (M3), `write_petab()` (§7), infusions.

### S7 or S3?

The open question was whether `qsp_fit(problem)` should dispatch on an S3
class or use a separate function. With `qsp_problem` and `qsp_observable`
now the two load-bearing structured objects, the sharper question is which
object system *defines* them. **Use S7 for the new containers; keep the
existing `qspfit` result class as S3 for now.**

Checked 2026-11-29.
[S7](https://cran.r-project.org/web/packages/S7/index.html) is on CRAN at
1.0.0 and is as light as a dependency gets: R (>= 3.5.0) and `Imports:
utils` only (`methods` is merely a `Suggests`), no packages added beyond
base R, pure R — so it also runs in webR for qspfit.org.

Why S7 for the containers:
- **Typed, validated properties are exactly the job.** `qsp_problem` and
  `qsp_observable` must be well-formed however they were built (by hand, by
  a reader, by the website). S7's `new_class(..., properties, validator)`
  runs the validator on construction *and* on every property change, so the
  one-place validation in §2 is enforced by the type, not by remembering to
  call `prepare_*()`.
- **It coexists with the S3 already here.** S7 objects carry an S3 class
  attribute, so base generics still find them, and S7 methods register on
  base/S3 generics (`method(print, qsp_problem) <- ...`). The existing S3
  `qspfit` methods in `methods.R` (print / summary / coef / vcov / fitted /
  residuals / predict / plot) keep working untouched; nothing converts at
  once.

Why not convert everything:
- The `qspfit` result class already has eight working S3 methods and no
  validation pain; rewriting it buys little today. Leave it S3 — revisit
  only if §6 (plain-data results) wants typed slots.

Dispatch for `qsp_fit()`: keep it an ordinary function and branch on the
first argument (`if (S7::S7_inherits(x, qsp_problem)) ...`) rather than
making `qsp_fit` an S7 generic. There is one problem type, so a generic adds
indirection without payoff; S7 generics stay available if a second problem
type ever appears.

Cost: one new `Imports: S7`, and two OO systems in the package. Both are
mild — S7 is built to sit alongside S3, and the dependency is featherweight.

### Open questions

- Is there a maintained R PEtab reader to reuse? I don't know of one; check
  CRAN and GitHub before writing the reader.
- Which input do the first real users have: PEtab files from systems
  biology, or NONMEM-style clinical data? That decides whether §4 or §5
  comes first.

## A website: qspfit.org

Scoped 2026-11-22. Goal: users go to qspfit.org, upload a model (an
r2sbml-style `.R` file, or SBML) and data, and simulate and fit it with no
R install. Checked against the code and the webR package repository; no
prototype yet.

### The constraint that decides the architecture

An uploaded `.R` model is code, and `qsp_model()` runs it. It parses the
file and `eval()`s every expression in `new.env(parent = baseenv())`, and
`massBalances` runs again on every right-hand-side call. `baseenv()` holds
`system()`, `file()`, `download.file()`, `Sys.getenv()` and the rest: I
checked that `system()` is reachable from such an environment. The
environment only keeps the model away from the user's global variables;
it is not a sandbox. Run on a server, an upload is remote code execution.
SBML uploads are safer but not safe either: r2sbml generates R from the
file's math and identifiers, and libSBML would parse untrusted XML in the
server process.

Two ways to handle this:

- **A. Run everything in the user's browser with webR (R compiled to
  WebAssembly).** The code runs in the visitor's own browser tab, inside
  the browser's sandbox, on their CPU. The site is static files, so there
  is no server-side code execution, no compute bill, no accounts and no
  uploaded data stored anywhere. That last point matters for pharma users
  with confidential models.
- **B. Run R on a server** (Shiny Server, or an API with a job queue),
  with every job in a disposable, locked-down container. This needs real
  security engineering and operations (see phase 5), and costs money in
  proportion to use.

**Recommendation: A for the whole first release; add B later only for jobs
too large for a browser** (big global sensitivity runs and virtual
populations), if users ask for it.

### What webR can already load

Checked against `repo.r-wasm.org/bin/emscripten/contrib/4.6/PACKAGES` on
2026-11-22. Available as WebAssembly builds:

- `deSolve` 1.42, `Rcpp`, `RcppArmadillo`, `RcppEnsmallen`, so qspfit's
  ensmallen optimizers should compile;
- `minqa`, `nloptr`, so all the R-side optimizers work;
- `lhs`, `spacefillr`, `mvtnorm`, `Deriv`, `yaml`, `future.apply`, for
  the sensitivity and PEtab plans above;
- `mrgsolve` 2.0.1, a possible compiled backend;
- `xml2`, so libxml2 exists as a WebAssembly library;
- `shiny`, `bslib`, `plotly`, `DT`, `ggplot2`, for the interface.

Not available, so they have to be built here: **`r2sbml`** (it bundles
libSBML and links libxml2 statically), `sundialr`, `rxode2` and qspfit
itself. Running in one browser tab also means no `mclapply`/forking, a
single thread, and a few times slower than native R. Plan for about
3x slower than the timings measured above.

### Phase 0: package changes (useful whatever the site does)

- **Validate `.R` models before running them.** Add an internal
  `check_model_code(exprs)` to `qsp_model()` that walks the parsed code
  and allows only what `convertReactions(format = "R")` emits:
  - top-level assignments to names;
  - `function` definitions;
  - `c()`, `list()`, `with()`, `as.list()`, `names()`, `[[`, `[`, `$`;
  - arithmetic and comparison operators, `exp`, `log`, `sqrt`, `abs`,
    `min`, `max`, `ifelse`, `if`, and whatever else r2sbml's SBML math
    mapping produces (list it from r2sbml's `getMath.cpp`).

  Reject everything else with an error naming the call. This is an
  allowlist, not a list of banned calls: a blocklist misses `get("sys" %+%
  "tem")`, `do.call`, `eval(parse(...))`, `::` and so on, so reject those
  constructs outright. Add a `trust = FALSE` argument that skips the check
  for hand-written models on the user's own machine. Test it on every
  r2sbml example model, which must pass, and on a set of hostile files,
  which must fail.

  - **The `R-reactions` layout (r2sbml 0.3.0) needs more than the `"R"`
    allowlist above.** Its generated `massBalances()` uses `matrix()` /
    `%*%` and, for each reaction, `eval(r2sbml_reactions[["id"]]$rate)` —
    i.e. `quote()`d rate expressions evaluated at run time. The allowlist as
    scoped here (written against `format = "R"` only) has neither `%*%`,
    `matrix()`, `quote()` nor `eval()`, and a blanket `eval` ban is what
    keeps `eval(parse(...))` out. Decide before writing the validator:
    either (a) allow `%*%`, `matrix()`, `quote()` and a *narrow* `eval()`
    that only evaluates a stored rate quote from `r2sbml_reactions`, or
    (b) have qspfit load the reactions/`r2sbml_S` as data and evaluate the
    rate quotes itself (preferred — no `eval` in the model file, and it is
    the same path `set_rate()` and `knockout` rebuild through below). On the website this guards against honest mistakes; in
  phase 5 it is one layer of defence, not the only one.
- **Read models from text as well as from files**:
  `qsp_model(text = ...)`, or a `connection`. In a browser the upload is a
  string or a file in webR's virtual file system, and the in-memory form
  makes that simpler.
- **Make the result objects plain data**: `qspfit` and simulation results
  that can be turned into JSON (`jsonlite`) and back, without the closures
  inside them (`model$rhs`, the environment). Then a fit can be saved,
  downloaded and reloaded, and the phase 5 server can return results to a
  JavaScript front end.
- **Progress and cancellation hooks in `qsp_fit()`**: a `callback`
  argument called every k objective evaluations with the iteration, the
  best objective and the parameters, which can return `FALSE` to stop.
  The interface needs this to show progress and offer a Stop button. The
  ensmallen methods run inside C++, so the callback has to be called from
  the objective that C++ already calls back into R; check that a stop
  request ends the C++ loop cleanly (an R condition caught in
  `ensmallen_optim.cpp`, or a flag that makes later evaluations return
  `fail_value`).
- **Interrupt-safe long runs**: no `Sys.sleep`, no `mclapply` when
  `parallel::detectCores()` reports one core or forking is unavailable.
  The batch function in phase 0 of the sensitivity plan already goes
  through `future.apply`, which falls back to sequential.
- **Reactions as data in the model.** The interface's reactions view
  (phase 2) needs this, and it is useful in plain R too. Checked
  2026-11-22:
  - `r2sbml::getReactionTable(getModel(f))` returns each reaction's ID,
    name, `Reversible` and `RateLaw` (e.g. `transport`, `TRUE`,
    `cytoplasm * KT * (Y1n - Y1c)` in `sbmlmutlicompartment.xml`), but
    no reactants, products or stoichiometry. `convertReactions.cpp`
    already reads the species references (`getReactant()`,
    `getProduct()`, `exposeRuleStoichiometry()`), so the information is
    there in C++, just not returned to R.
  - `convertReactions(format = "R")` writes an empty `## Reactions`
    section and copies every rate law into each ODE that uses it: in
    `sbmlsimple`, `veq_kon * E * S - veq_koff * ES` appears three times in
    `massBalances`. `qsp_model()` (`R/model.R`) therefore has no notion
    of a reaction.
  - Some models have no reactions at all: `sbmlsimple.xml` reports
    `reactions: 0` and is built from rules.

  Requests for **r2sbml** (copied to `../r2sbml/dev/qspfit-suggestions.md`,
  in the r2sbml repo) — **all three now shipped in r2sbml 0.3.0, on CRAN and
  GitHub. Re-checked 2026-11-29 with 0.3.0 installed:**
  1. **Done** (0.2.0). `getReactionStoichiometry(getModel(f))` returns a long
     table (reaction, species, role ∈ reactant/product/modifier,
     stoichiometry); `getReactionParameters()` returns the promoted local
     params; `getReactionTable()` gained a `Compartment` column.
  2. **Done** (released in 0.3.0). `convertReactions(f, out, format =
     "R-reactions")` writes the reactions as data: `r2sbml_reactions` (each
     with `eq`, `reversible`, `rate = quote(...)`), the stoichiometry matrix
     `r2sbml_S` (states × reactions, dimnamed), and a `massBalances()` that
     rebuilds the RHS as `S %*% rates` with per-species `/compartment`
     scaling. Plain `format = "R"` still emits the old inlined layout, so
     old-style files still load.
  3. **Done** (0.2.0, extended in 0.3.0). The editing API —
     `setParameterValue()`, `setRateLaw()`, `removeReaction()`,
     `setSpeciesIC()`, `setCompartmentSize()`, `copyModel()`, `writeSBML()`.
     0.3.0 adds `addReaction()`/`addSpecies()`/`addCompartment()`/
     `addParameter()`/`addRateRule()`/`addAssignmentRule()` (with matching
     `remove*`), so adding reactions works now, and the `reversible` flag in
     the data contract gives the on/off toggle (was removal-only before).

  Changes in **qspfit** (the r2sbml side is finished; this is now the whole
  of the remaining reactions work):
  - `qsp_model()` stores `model$reactions` (id, reactants, products,
    stoichiometry, reversible, rate expression, the parameters it uses)
    and the stoichiometry matrix, and builds the right-hand side itself
    from them. A changed rate law is one expression replaced and the
    right-hand side rebuilt, not code edited; every new expression goes
    through `check_model_code()`.
  - Helpers on top: `reactions(model)` (a table), `set_rate(model, id,
    expr)`, `qsp_simulate(model, knockout = "degradation")` (rate set to
    0), and reaction fluxes as optional outputs of `qsp_simulate()`.
  - Rule-only models get a rate-rule table in the same form (state,
    expression, parameters used), so the interface can show them the
    same way.

Effort: small to medium. The validator is the largest part and needs care.
The reactions work is now qspfit-only — the r2sbml half (requests 1–3) shipped
in 0.3.0 — so it is lighter than when first scoped.

### Phase 1: build the packages for WebAssembly

- Use `rwasm` (r-wasm/rwasm, run in the `ghcr.io/r-wasm/webr` Docker image)
  to build qspfit, r2sbml and, later, sundialr into a CRAN-like repository,
  and publish it under the site, e.g. `qspfit.org/repo/`.
- **r2sbml is the risk.** libSBML must cross-compile with Emscripten,
  against webR's libxml2. Its `Makevars` currently hard-codes absolute
  paths to a local `libsbml-install` and to `/usr/include/libxml2`, so it
  needs a `configure` that finds a libSBML built for the target (or builds
  the bundled source with `emcmake cmake`). Size: the native `r2sbml.so`
  is 6.6 MB after stripping, which is a large but tolerable one-off
  download. Fallbacks, in order:
  1. Accept only `.R` model files on the site at first, and tell users to
     convert SBML with r2sbml locally. Weakest UX, no new code.
  2. Convert SBML in the browser with `libsbmljs` (an existing Emscripten
     build of libSBML for JavaScript) and port r2sbml's code generation.
     Duplicates r2sbml; avoid.
  3. A small stateless server function that converts SBML to R and returns
     the code, running r2sbml in a locked-down container (phase 5
     measures, but no user code runs there, only libSBML on untrusted XML).
- Check the Fortran in deSolve (`lsoda`, `daspk`) behaves the same:
  compare a WebAssembly run of the test suite with native output. Run
  `testthat` inside webR in CI (webR runs under Node.js).
- CI: a GitHub Actions workflow that rebuilds the WebAssembly repository
  when qspfit or r2sbml is tagged, and runs the test suite in Node.

Effort: medium if libSBML compiles cleanly, large if it does not.
**Start with this**: a day spent trying `rwasm` on r2sbml tells you
whether the plan below holds.

### Phase 2: the web application (in-browser)

**Interface framework.** Two choices:

- **Shinylive**: write a normal Shiny app in R and export it with
  `shinylive::export()` into static files that run Shiny itself under
  webR. Fastest to build, all in R, and the code is reusable on a Shiny
  server in phase 5 unchanged. Downsides: first load downloads R and the
  packages (tens of MB; cached after the first visit), and a long fit
  freezes the interface unless it runs in chunks, because Shiny and the
  computation share one R process.
- **A JavaScript front end (React, Svelte or plain JS) calling webR
  directly**, with webR in a Web Worker. More work, but the UI stays
  responsive during a fit, can show progress from the callback, and can
  run a second webR worker for a second job.

Recommendation: **Shinylive for the first version**; move to a JavaScript
front end only if the frozen-UI problem bites, which it will for fits
longer than a few seconds. To soften it in Shinylive, run fits in steps
(e.g. `max_eval` chunks restarted from the best point) and update the plot
between steps.

**Pages and workflow:**

1. **Model.** Upload `.R` (or SBML, if phase 1 worked) or pick an example
   model (the r2sbml examples). Show the result of the validator, then
   the states, parameters, constants and outputs as editable tables, and
   whether it is an ODE or a DAE.
2. **Simulate.** Times, parameter and initial-condition overrides,
   doses (a table that becomes `events`), solver and tolerances. Plot
   states and outputs (plotly, log axes, choose variables); download CSV.
3. **Data.** Upload CSV in long or wide format (`prepare_data()`'s
   formats); show how it was parsed, which names match model variables,
   and which don't. Later, NONMEM-style and PEtab files once
   `read_nonmem()` / `read_petab()` exist.
4. **Fit.** Choose parameters to estimate with start, lower, upper and
   scale; the optimizer (`optimizers()`) and its controls; the error
   model. Show progress (objective against evaluations) and a Stop
   button. Results: the `summary()` table, observed against predicted,
   residuals, and the correlation matrix.
5. **Later pages**, as the package gains them: local sensitivity and
   identifiability, global sensitivity, virtual populations.

**Reproducibility:** every page has "Download R script", which writes the
qspfit calls for what the user did (model file, values, data, fit
settings), so the result can be reproduced in R and cited. Also "Save
session" and "Load session", as a JSON or zip file kept on the user's
machine. That is the persistence model: nothing stored on the server.

**Example gallery:** a few models with data that load in one click, for
first-time visitors and as end-to-end tests.

#### Reactions view

Reactions are the centre of a QSP model, so the Model step opens on a
table of reactions, not on the code or the parameter list. It depends on
the "reactions as data" work in phase 0.

```
┌ Reactions (4) ───────────────────────────────── [+ Add reaction] [⤓ SBML] ┐
│ on  ID              Equation            Rate law                    flux  │
│ ☑  production      X + Y1n → Y1n + …  nucleus·[k1]·X·Y1n          ▁▃▆█  │
│ ☑  transport       Y1n ⇌ Y1c          cytoplasm·[KT]·(Y1n − Y1c)  █▆▃▁  │
│ ☑  transformation  Y1c + Y2 → …       cytoplasm·[k2]·Y1c·Y2  ✎    ▂▄▅▅  │
│ ☐  degradation     Y2 → ∅             cytoplasm·[k3]·Y2           ────  │
├───────────────────────────────────────────────────────────────────────────┤
│ ▾ transformation                                                          │
│   Rate law  [ cytoplasm * k2 * Y1c * Y2                      ] ✓ valid    │
│   Parameters in this reaction                                             │
│     k2   [ 2500 ]  L/(mol·s)  ☑ estimate  [10, 1e5] log   shared: no      │
│   Species  Y1c (reactant, 1)  Y2 (reactant, 1)  … (product, 1)            │
│   Compartment volume  cytoplasm = 1 (constant)                            │
└───────────────────────────────────────────────────────────────────────────┘
```

- **Rows**: an on/off switch, the ID, the equation built from the
  stoichiometry (`→` or `⇌`), the rate law with its parameters as
  clickable chips, and a flux sparkline from the last simulation, so
  dominant and negligible reactions stand out.
- **Parameter chips** open a popover: value, units, estimate or fixed,
  bounds and scale. These are the same settings the Fit step uses, so
  parameters are chosen for estimation where they act. A parameter used
  in several reactions shows "×3", and editing it highlights every
  reaction it changes.
- **Expanding a row** opens the edit panel: the rate law in a code field
  with syntax highlighting, validated as the user types by
  `check_model_code()`. An unknown symbol offers "`k4` is not defined. Add
  it as a parameter?", and a disallowed function is underlined in red.
- **The on/off switch** is a knockout (rate set to 0). Rows that are off
  are greyed out and drawn dashed in plots and in the network diagram.
- **Edits are tracked** against the uploaded file: a ✎ mark on changed
  rows, undo, "Reset to original", and the changes in the R-script export
  as `set_rate()` / `knockout =` calls. Export the edited model as SBML or
  `.R`.
- **Links to the rest of the app**: the sidebar parameter list gets a
  "used in" column linking back to reactions; a read-only "Mass balances"
  tab shows the ODEs in terms of reaction names
  (`dY2/dt = +production − transformation − degradation`); fluxes can be
  picked as outputs in the Simulate step; a network diagram (species as
  nodes, reactions as edges, e.g. `visNetwork`) selects the table row
  when an edge is clicked.
- **Models without reactions** (`sbmlsimple`) show a "Rate rules" table in
  the same form (state, expression, parameter chips), with a note that the
  model defines no reactions.

Effort: medium. Mostly Shiny work; the package does the computation.

### Phase 3: hosting qspfit.org

- **Domain.** Register `qspfit.org` (check it is available; about
  $10–15 a year) with a registrar that supports DNSSEC.
- **Static hosting**: GitHub Pages, Cloudflare Pages or Netlify, all free
  at this scale, with HTTPS from Let's Encrypt or the host.
  - webR needs `SharedArrayBuffer` for its fastest communication channel,
    which needs the response headers
    `Cross-Origin-Opener-Policy: same-origin` and
    `Cross-Origin-Embedder-Policy: require-corp`. GitHub Pages cannot set
    headers (webR then falls back to a slower channel); Cloudflare Pages
    and Netlify can, through a `_headers` file. **So prefer Cloudflare
    Pages or Netlify.**
  - Serve the `.wasm` and `.data` files with long cache lifetimes and
    content hashes in the file names, so returning visitors load fast.
- **Site layout**:
  - `qspfit.org/`: landing page;
  - `/app/`: the application;
  - `/docs/`: the pkgdown reference and vignettes (pkgdown builds this from
    the package; add `_pkgdown.yml`);
  - `/repo/`: the WebAssembly package repository.
- **Deployment**: a GitHub Actions workflow builds pkgdown, the
  WebAssembly repository and the Shinylive export, and deploys on a tag.
  Keep the app pinned to a released package version, so the site changes
  only on purpose.
- **Privacy**: say plainly on the site that models and data never leave
  the browser. If analytics are wanted, use a cookieless, aggregate tool
  (Plausible, Cloudflare Web Analytics) so no cookie banner is needed.
  Check that the app makes no network requests after loading, except for
  package downloads from `/repo/`; a test can assert this.

Effort: small.

### Phase 4: testing and launch

- **End-to-end browser tests** (Playwright): load the app, load an
  example, simulate, fit, download the R script, and run the script in
  native R to check it gives the same estimates.
- **Browser support**: current Chrome, Firefox and Safari on desktop.
  Mobile Safari has tighter memory limits; warn on small screens rather
  than support them.
- **Performance budget**: measure first-load size and time to first
  simulation on an ordinary connection. Target under 20 s on first load
  and a couple of seconds on later loads.
- **Limits**: cap the work per run (states × times × evaluations) and show
  the estimated run time before a long fit, so a user does not freeze
  their tab without warning.
- **Licensing**: qspfit is GPL (>= 2) and r2sbml bundles libSBML (LGPL).
  Serving WebAssembly builds counts as distribution, so link the source of
  everything shipped (qspfit, r2sbml, the webR build) from the site.
- **Disclaimer**: research use, not validated for regulatory submissions.

Effort: small to medium.

### Phase 5 (later, optional): server-side computation

Only if users need runs too large for a browser. Same app (the Shinylive
code runs on a Shiny server), or a `plumber` API that the JavaScript
front end calls.

- **Job model**: the browser submits a job (model code, data, settings as
  JSON), gets an id, polls or listens on a WebSocket for progress, and
  downloads the result. A queue (Redis plus a worker pool, or a managed
  queue) and a results store with automatic deletion after, say, 7 days.
- **Isolation**: each job in a fresh container that:
  - runs under gVisor or a Firecracker microVM (plain Docker is not
    enough for hostile code);
  - has no network and a read-only root file system, writing only to a
    small scratch directory;
  - runs as an unprivileged user with a seccomp profile;
  - has CPU, memory, process-count and wall-clock limits, and is
    destroyed afterwards.

  Plus the phase 0 validator in front. Never run jobs on the machine that
  serves the site or holds any secrets. Services that already provide
  isolated per-job execution (Cloud Run jobs, Fly Machines, AWS Fargate
  with gVisor-backed runtimes) remove some of this work.
- **Abuse control**: accounts or at least sign-in (GitHub/ORCID), a
  per-user compute quota, rate limits, and limits on upload size.
- **Data handling**: if confidential pharma models are uploaded, users
  will ask about retention, encryption at rest, where the data is held
  and who can see it. Write a privacy policy before opening this tier.
- **Cost**: on the order of $5–50 a month idle for a small setup, plus
  compute per use; a quota keeps it bounded.
- **Parallelism**: here `future::plan(multisession)` and the compiled
  backend (mrgsolve/rxode2) pay off, which is what makes the tier worth
  running.

Effort: large, and ongoing (security updates, monitoring, costs).

### Suggested order

1. Try `rwasm` on qspfit and r2sbml (phase 1 risk check), a day or two.
2. Phase 0 package changes: validator, `text =` input, progress callback,
   serialisable results; reactions as data (the r2sbml requests first).
3. Shinylive app with the reactions view, simulate and fit (phase 2),
   example gallery, R script export.
4. Hosting on Cloudflare Pages or Netlify, pkgdown site, CI (phase 3);
   testing and launch (phase 4).
5. Add sensitivity and virtual-population pages as those package features
   land.
6. Server tier (phase 5) only on demand.

### Open questions

- Who is the audience: people who don't use R (then the UI must be
  complete and polished), or R users who want a quick look (then the
  "Download R script" path matters most)?
- Must SBML upload work on day one? If yes, the r2sbml WebAssembly build
  (or the conversion service, fallback 3) is on the critical path.
- Is there an institution or company behind the domain and the
  disclaimer, or is it a personal project? That affects the privacy
  policy and terms, and matters more once phase 5 stores user data.
