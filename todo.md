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
  2e-7 (`rtol = 1e-10`, `ErrCon = TRUE`).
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
  (`ErrCon = TRUE`), with no step size `h` to tune. That matters on stiff
  models and on sensitivities near zero, where finite differences lose
  digits. It becomes faster only with an analytic `sensitivity` function
  (see below).

**Plan in qspfit:**

- `qsp_local_sens(..., method = c("auto", "cvodes", "fd"))`. `"auto"` picks
  CVODES when all of these hold:
  - sundialr is installed (`Suggests: sundialr (>= 0.2.1)`);
  - the model is an ODE;
  - every sensitivity is with respect to a parameter, not an initial
    condition;
  - the experiment has no `events`.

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

**Gaps in sundialr 0.2.1 to fix there** (found while prototyping, in
priority order):

1. **The help page gives the wrong column order.** `?cvodes` says the
   columns are y1 with respect to all parameters, then y2, and so on. The
   code (`src/cvodes.cpp`, `sens(iout+1, y_len*i+j+1)`, `i` over
   parameters) writes all states with respect to p1, then p2. Confirmed
   numerically against finite differences. Fix the docs; the behaviour is
   the sensible one.
2. **The default `ErrCon = 'F'` errors.** It is a character where Rcpp
   expects a logical, so `cvodes(t, y0, f, p)` with defaults fails with
   `Not compatible with requested type: [type=character; target=logical]`.
   Change the default to `FALSE` (and fix the `.cpp` default it is generated
   from).
3. **States are not returned.** cvodes fills `soln` but returns only `sens`,
   so the states need a second solve. Return
   `list(solution = soln, sensitivity = sens)`, or add the states as an
   attribute so existing callers keep working.
4. **No sensitivities with respect to initial conditions.** yS(0) is always
   zero. Add an argument naming which states' initial values are
   sensitivity parameters, with yS(0) = e_i for those. `qsp_fit()` already
   estimates initial conditions, so their sensitivities are needed for
   standard errors.
5. **No events or dosing with sensitivities.** `cvsolve()` has `Events` but
   no sensitivities. Dosing needs an integration restarted at each event
   that carries yS across. For a bolus into a state, the dose adds to y and
   leaves yS unchanged, unless the dose amount is itself a parameter. Uses
   `CVodeReInit` + `CVodeSensReInit`.
6. **IDAS is not exposed**, so DAE models (algebraic rules) have no
   sensitivity path and fall back to finite differences.
7. **Names are dropped** on `y` and `p` in the callbacks. That makes an
   adapter necessary for any by-name right-hand side. Optional: pass the
   names through.

Items 1–3 are small and block a clean integration; 4–5 decide whether
`"auto"` can choose CVODES for typical QSP fits. Until 4 and 5 are fixed,
finite differences remain the path for initial-condition and dosing
experiments.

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
   identifiability (0.1.0). Use finite differences first, then CVODES once
   sundialr bugs 1–3 are fixed. Fixing sundialr 4–5 widens where CVODES can
   be used.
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
