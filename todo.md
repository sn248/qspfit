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

## Observed data and experiment input: PEtab and NONMEM-style datasets

Scoped 2026-11-18 from reading `R/data.R` and `R/fit.R`, with no
prototype. `yaml` is installed (needed as `Suggests` for PEtab); TSV
tables can be read with `utils::read.delim`, so no other dependency is
needed.

Today `qsp_fit()` takes a long or wide data frame (`experiment`, `time`,
`name`, `value`, `weight`) and a `conditions` list keyed by experiment,
whose entries hold `values` overrides and `events`. The plan keeps that as
the internal format and adds two standard inputs that map onto it:

- **PEtab**, the systems-biology standard for parameter estimation with
  SBML models (AMICI/pyPESTO, Data2Dynamics, COPASI, dMod);
- **NONMEM-style event datasets** (`ID`, `TIME`, `DV`, `AMT`, `CMT`,
  `EVID`, ...), which pharmacometricians bring and which rxode2 and
  mrgsolve read natively.

| PEtab table | Maps to in qspfit |
| --- | --- |
| measurements (`observableId`, `simulationConditionId`, `time`, `measurement`, `noiseParameters`, `replicateId`) | `data` (`name`, `experiment`, `time`, `value`, and `weight` or noise) |
| conditions (`conditionId`, plus one column per parameter, species or compartment) | `conditions[[id]]$values` |
| observables (`observableFormula`, `observableTransformation`, `noiseFormula`, `noiseDistribution`) | **missing**: phase 1 below |
| parameters (`parameterScale`, `lowerBound`, `upperBound`, `nominalValue`, `estimate`) | `start`, `lower`, `upper`, `scale`, and fixed values |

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
  local sensitivity and identifiability will reuse (section 1 above) must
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

### 2. Data-frame conventions

- `prepare_data()` accepts PEtab column names as aliases:
  `observableId` → `name`, `simulationConditionId` → `experiment`,
  `measurement` → `value`.
- Keep `replicateId` and `datasetId` through to `fit$data`, so `plot()`
  can group by them.
- Later: censoring. A `lloq` column (or PEtab's `censoring` extension)
  handled by the M3 method (likelihood of being below the limit). Needs
  the likelihood objective from phase 1.

Effort: small.

### 3. `read_nonmem(df, cmt = ..., covariates = NULL)`

Returns `list(data, conditions)` ready for `qsp_fit()`, and later for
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

### 4. `read_petab(yaml)` returning a `qsp_problem`

`qsp_problem` holds `model`, `data`, `conditions`, `observables`, `start`,
`lower`, `upper`, `scale` and fixed values. `qsp_fit(problem, method = ...)`
fits it directly (dispatch on the first argument, or a
`qsp_fit_problem()` wrapper; decide when writing it).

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

### 5. `write_petab(problem_or_fit, dir)` (later)

Write the tables and YAML from a `qsp_problem` or `qspfit`, so a problem
built in R can be checked in AMICI/pyPESTO or COPASI. Validate the output
with the Python `petablint` in a test that is skipped when it is not
installed.

### Suggested order

1. Observables and noise models (phase 1), before the sensitivity work's
   Jacobian code, since both touch the residual function.
2. Data-frame aliases (phase 2) and `read_nonmem()` (phase 3).
3. `read_petab()` without preequilibration, then with it.
4. Censoring (M3), `write_petab()`, infusions.

### Open questions

- Is there a maintained R PEtab reader to reuse? I don't know of one;
  check CRAN and GitHub before writing the reader.
- Should `qsp_fit()` take a `qsp_problem` as its first argument (S3
  dispatch on `model`), or should there be a separate function? Dispatch is
  tidier but makes `qsp_fit()`'s signature harder to document.
- Which input do the first real users have: PEtab files from systems
  biology, or NONMEM-style clinical data? That decides whether phase 3 or
  4 comes first.
