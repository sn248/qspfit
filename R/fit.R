#' Estimate QSP model parameters from observed data
#'
#' Fits parameters and/or initial conditions of a [qsp_model()] to observed
#' data by minimising a (weighted) sum of squared residuals with
#' gradient-free optimizers.
#'
#' @section Data:
#' `data` is a data frame in either of two layouts:
#' * **long**: columns `time`, `name` (a state or output of the model) and
#'   `value`, and optionally `weight` (multiplies the squared residual;
#'   default 1) and `experiment`;
#' * **wide**: a `time` column, optionally `experiment`, and one column per
#'   observed variable, named after it.
#'
#' Missing values are dropped. Observed variables may be states or the
#' assignment-rule outputs that r2sbml writes (see `model$outputs`).
#'
#' @section Experiments:
#' Data from several experiments (doses, cell lines, ...) can be fitted
#' together through an `experiment` column. `conditions` then describes each
#' experiment as a list, named by experiment, whose elements are lists with
#' an optional `values` entry (named parameter or initial-condition values
#' fixed for that experiment) and any further arguments for
#' [qsp_simulate()], such as `events` for dosing. Fixed `values` take
#' precedence over estimates of the same name.
#'
#' @section Parameter scales and bounds:
#' Each estimated quantity is optimised on a `"log"` (default) or `"linear"`
#' scale, centred on its start value. Bounds are enforced by projection: the
#' model is simulated at the nearest point within the bounds and the
#' objective is inflated by the squared distance outside them, so the
#' optimum always lies within bounds. On the log scale values must be
#' positive.
#'
#' @section Optimizers:
#' From 'ensmallen' (via 'RcppEnsmallen'):
#' * `"cmaes"`: covariance matrix adaptation evolution strategy. Controls:
#'   `lambda` (population, 0 = automatic), `max_iter`, `tolerance`,
#'   `step_size` (initial sigma on the internal scale, default 0.5). Do not
#'   rely on it alone: a known bug in 'ensmallen' (present in 3.11.2; see
#'   <https://github.com/mlpack/ensmallen/issues/472>) makes its step size
#'   diverge, so it often stops before reaching the optimum. Follow it with a
#'   local method, as the default does.
#' * `"sa"`: simulated annealing with an exponential schedule. Controls:
#'   `lambda` (cooling rate), `max_iter`, `init_temp`, `init_moves`,
#'   `move_ctrl_sweep`, `tolerance`, `max_tolerance_sweep`, `max_move_coef`,
#'   `init_move_coef`, `gain`.
#' * `"de"`: differential evolution. Controls: `pop_size`, `max_gen`,
#'   `crossover_rate`, `differential_weight`, `tolerance` (negative to
#'   disable stopping on a generation without improvement; the default).
#' * `"cne"`: conventional neuro-evolution. Controls: `pop_size`, `max_gen`,
#'   `mutation_prob`, `mutation_size`, `select_percent`, `tolerance`.
#' * `"pso"`: local-best particle swarm. Controls: `n_particles`,
#'   `max_iter`, `horizon`, `tolerance`, `exploitation`, `exploration`,
#'   and `init_range` (half-width of the initial box on the internal scale
#'   for quantities without finite bounds, default 3).
#' * `"spsa"`: simultaneous perturbation stochastic approximation, run on
#'   the logarithm of the objective so that its gains do not depend on the
#'   objective's scale. Controls: `alpha`, `gamma`, `step_size`, `eval_step_size`, `max_iter`,
#'   `tolerance`.
#'
#' From R:
#' * `"nelder-mead"`: [stats::optim()]. Controls: `max_eval`, `tolerance`.
#' * `"bobyqa"`: [minqa::bobyqa()] (needs \pkg{minqa}, two or more
#'   estimated quantities). Controls: `max_eval`, `rhobeg`, `rhoend`.
#' * `"sbplx"`: Subplex, [nloptr::sbplx()] (needs \pkg{nloptr}). Controls:
#'   `max_eval`, `tolerance`.
#'
#' Every method also accepts `max_eval`, a budget of objective evaluations
#' (0 = none for the ensmallen methods). It applies to each method in turn,
#' not to their total. Several methods can be given; they
#' run in turn, each starting from the best point of the one before, which
#' is a convenient way to follow a global search (`"cmaes"`, `"de"`,
#' `"pso"`) by a local polish (`"nelder-mead"`, `"bobyqa"`). With more than
#' one method, `control` may be a list of control lists named by method.
#'
#' @param model A `qsp_model` from [qsp_model()], or a [qsp_problem()]. When a
#'   `qsp_problem` is given it already carries the data, bounds, observables
#'   and conditions, so only `method`, `control`, `se`, `seed` and `trace`
#'   apply and the problem-defining arguments must be omitted.
#' @param data Observed data; see the Data section.
#' @param start Named numeric vector of start values for the quantities to
#'   estimate (parameters or initial conditions of states), or a character
#'   vector of their names to start from the model's own values.
#' @param lower,upper Bounds, as named numeric vectors (missing names are
#'   unbounded) or vectors in the order of `start`.
#' @param scale `"log"` or `"linear"`, either one value for all or a named
#'   vector.
#' @param method Optimizer(s), run in turn; see the Optimizers section. The
#'   default is a CMA-ES search followed by a Nelder-Mead polish.
#' @param control Optimizer settings; see the Optimizers section.
#' @param error Residual: `"ls"`, `sqrt(w) * (obs - pred)`; `"log"`,
#'   `sqrt(w) * (log(obs) - log(pred))`; `"relative"`,
#'   `sqrt(w) * (obs - pred) / obs`. Or a function `(obs, pred, data)`
#'   returning the residual vector.
#' @param observables Named list of [qsp_observable()]s, named by the `name`
#'   they predict in `data`. An observable maps the model's states and
#'   outputs to an observed quantity by a formula, e.g.
#'   `list(total = qsp_observable(~ ES + P))`, and may introduce extra
#'   parameters (such as a scale factor) that are estimated alongside the
#'   model's; give them start values in `start`. A `name` without an
#'   observable is predicted by the identically named state or output, so
#'   calls that do not use `observables` are unchanged. An observable may
#'   also set a `transform` (generalising `error = "log"`) and a `noise`
#'   model; when any observable has a noise model the objective becomes a
#'   -2 log-likelihood (with the noise parameters estimated) rather than a
#'   sum of squares, and `error` and `weight` do not apply.
#' @param conditions Per-experiment settings; see the Experiments section.
#' @param fixed Optional named numeric vector of parameters held fixed at the
#'   given values instead of estimated; see [qsp_problem()].
#' @param t0 Time of the initial conditions.
#' @param sim List of further arguments for [qsp_simulate()] used in every
#'   simulation, e.g. `list(method = "lsoda", rtol = 1e-8)`.
#' @param se If `TRUE`, compute standard errors from a finite-difference
#'   Jacobian of the residuals at the optimum.
#' @param seed Optional random seed, for reproducible stochastic optimizers.
#' @param trace If `TRUE`, report progress while optimizing.
#'
#' @return An object of class `qspfit`, with methods for [print()],
#'   [summary()], [coef()], [vcov()], [fitted()], [residuals()],
#'   [predict()] and [plot()]. Element `objective` is the objective as a
#'   function of a named vector on the natural scale, handy for profiling.
#'
#' @examples
#' sbml <- system.file("examples", "sbmlsimple.xml", package = "r2sbml")
#' model <- qsp_model(sbml)
#'
#' # Simulate data with known parameters, then perturb the start values.
#' truth <- c(veq_kon = 1e6, vcat_kcat = 0.1)
#' times <- seq(0, 50, by = 5)
#' sim <- qsp_simulate(model, times, values = truth)
#' obs <- data.frame(time = times, P = sim$P)
#'
#' fit <- qsp_fit(model, obs, start = c(veq_kon = 3e5, vcat_kcat = 0.3),
#'                method = c("cmaes", "nelder-mead"), seed = 1)
#' summary(fit)
#' @export
qsp_fit <- function(model, data, start, lower = NULL, upper = NULL,
                    scale = "log", method = c("cmaes", "nelder-mead"),
                    control = list(),
                    error = c("ls", "log", "relative"), observables = list(),
                    conditions = NULL, fixed = NULL, t0 = 0, sim = list(),
                    se = TRUE, seed = NULL, trace = FALSE) {
  call <- match.call()
  method <- match.arg(method, optimizers(), several.ok = TRUE)
  if (S7::S7_inherits(model, qsp_problem)) {
    forbidden <- c(data = !missing(data), start = !missing(start),
                   lower = !is.null(lower), upper = !is.null(upper),
                   observables = length(observables) > 0L,
                   conditions = !is.null(conditions),
                   fixed = !is.null(fixed))
    if (any(forbidden)) {
      stop("When `model` is a qsp_problem it already carries `",
           paste(names(forbidden)[forbidden], collapse = "`, `"),
           "`; set those in qsp_problem() instead.", call. = FALSE)
    }
    problem <- model
  } else {
    if (!is.function(error)) error <- match.arg(error)
    problem <- qsp_problem(model, data, start, lower = lower, upper = upper,
                           scale = scale, error = error,
                           observables = observables, conditions = conditions,
                           fixed = fixed, t0 = t0, sim = sim)
  }
  fit_problem(problem, method, control, se, seed, trace, call)
}

# The optimisation core, shared by both qsp_fit() entry points: given a
# validated qsp_problem, run the optimizer(s) and assemble the qspfit result.
fit_problem <- function(problem, method, control, se, seed, trace, call) {
  model <- problem@model
  data <- problem@data
  conditions <- problem@conditions
  observables <- problem@observables
  obs_pars <- problem@obs_pars
  spec <- problem@spec
  error <- problem@error
  t0 <- problem@t0
  sim <- problem@sim
  fixed <- problem@fixed
  if (!is.null(seed)) set.seed(seed)

  resid_fun <- make_residual_fun(model, data, conditions, error, t0, sim,
                                 observables, obs_pars, fixed)
  tracker <- make_objective(spec, resid_fun, trace = trace)

  steps <- list()
  z <- rep(0, nrow(spec))
  for (m in method) {
    ctrl <- method_control(control, m, method)
    t_start <- proc.time()[["elapsed"]]
    n_before <- tracker$n_eval()
    if (trace) message("qspfit: running ", m)
    run_optimizer(m, tracker$fn, z, spec, ctrl)
    z <- tracker$best_z()
    steps[[length(steps) + 1L]] <- data.frame(
      method = m, value = tracker$best_value(),
      n_eval = tracker$n_eval() - n_before,
      seconds = proc.time()[["elapsed"]] - t_start,
      stringsAsFactors = FALSE)
  }
  steps <- do.call(rbind, steps)

  theta <- clamp(z_to_theta(z, spec), spec)
  r <- resid_fun(theta)
  if (is.null(r)) {
    stop("The model could not be simulated at the best parameters found. ",
         "Check the start values, bounds and integrator settings.",
         call. = FALSE)
  }
  pred <- attr(r, "pred")
  data$pred <- pred
  data$residual <- as.numeric(r)

  n <- length(r)
  p <- nrow(spec)
  likelihood <- !is.null(attr(r, "logdet"))
  value <- objective_value(r)
  unc <- if (se) uncertainty(theta, spec, resid_fun, value, n, p, likelihood) else NULL

  structure(list(
    call = call,
    par = theta,
    start = spec$start,
    value = value,
    objective_type = if (likelihood) "-2 log-likelihood" else "SSR",
    n_obs = n,
    df = n - p,
    se = unc$se,
    vcov = unc$vcov,
    ci = unc$ci,
    spec = spec,
    method = method,
    steps = steps,
    n_eval = tracker$n_eval(),
    error = error,
    data = data,
    conditions = conditions,
    observables = observables,
    obs_pars = obs_pars,
    t0 = t0,
    sim = sim,
    fixed = fixed,
    model = model,
    objective = make_fit_objective(model, data, conditions, error, t0, sim,
                                   observables, obs_pars, fixed, spec)
  ), class = "qspfit")
}

# The objective as a function of a named vector on the natural scale: the
# `objective` element of a qspfit, handy for profiling and rebuilt on demand
# when a fit is reloaded from its plain-data form (see R/serialize.R). It holds
# no state beyond the residual function it closes over.
make_fit_objective <- function(model, data, conditions, error, t0, sim,
                               observables, obs_pars, fixed, spec) {
  resid_fun <- make_residual_fun(model, data, conditions, error, t0, sim,
                                 observables, obs_pars, fixed)
  function(values) {
    r <- resid_fun(values[spec$name])
    if (is.null(r)) NA_real_ else objective_value(r)
  }
}

optimizers <- function() {
  c("cmaes", "sa", "de", "cne", "pso", "spsa", "nelder-mead", "bobyqa",
    "sbplx")
}

ensmallen_methods <- function() c("cmaes", "sa", "de", "cne", "pso", "spsa")

`%||%` <- function(x, y) if (is.null(x)) y else x

# ---------------------------------------------------------------------------
# Parameters

param_spec <- function(model, start, lower, upper, scale, extra = character(0)) {
  if (is.character(start)) {
    vals <- c(model$parameters, model$init)
    missing_names <- setdiff(start, names(vals))
    if (length(missing_names)) {
      stop("Not a parameter or state of the model: ",
           paste(missing_names, collapse = ", "), call. = FALSE)
    }
    start <- vals[start]
  }
  if (!is.numeric(start) || is.null(names(start)) || any(names(start) == "")) {
    stop("`start` must be a named numeric vector or a character vector of ",
         "names.", call. = FALSE)
  }
  if (anyDuplicated(names(start))) {
    stop("`start` has duplicated names.", call. = FALSE)
  }
  # Model quantities are checked by apply_values; observable parameters
  # (`extra`) are allowed names but still need start values.
  model_names <- setdiff(names(start), extra)
  if (length(model_names)) apply_values(model, start[model_names])
  missing_extra <- setdiff(extra, names(start))
  if (length(missing_extra)) {
    stop("Observable parameter(s) need a start value in `start`: ",
         paste(missing_extra, collapse = ", "), call. = FALSE)
  }
  nm <- names(start)
  p <- length(start)

  scale <- expand_arg(scale, nm, "scale", NA_character_)
  if (any(is.na(scale))) scale[is.na(scale)] <- "log"
  if (!all(scale %in% c("log", "linear"))) {
    stop("`scale` must be \"log\" or \"linear\".", call. = FALSE)
  }
  lower <- expand_arg(lower, nm, "lower", NA_real_)
  upper <- expand_arg(upper, nm, "upper", NA_real_)
  lower[is.na(lower)] <- ifelse(scale[is.na(lower)] == "log", 0, -Inf)
  upper[is.na(upper)] <- Inf

  if (any(lower >= upper)) stop("Each lower bound must be below its upper bound.",
                                call. = FALSE)
  is_log <- scale == "log"
  if (any(is_log & start <= 0)) {
    stop("Start values must be positive on the log scale: ",
         paste(nm[is_log & start <= 0], collapse = ", "),
         ". Use scale = \"linear\" for these.", call. = FALSE)
  }
  if (any(start < lower | start > upper)) {
    stop("Start values outside their bounds: ",
         paste(nm[start < lower | start > upper], collapse = ", "),
         call. = FALSE)
  }
  if (any(is_log & lower < 0)) {
    stop("Lower bounds must be non-negative on the log scale: ",
         paste(nm[is_log & lower < 0], collapse = ", "), call. = FALSE)
  }

  g0 <- ifelse(is_log, log(start), start)
  # Width of one internal unit: one natural-log unit on the log scale;
  # on the linear scale a sixth of the bounded range, or half the start
  # value, or 1.
  width <- ifelse(is_log, 1,
                  ifelse(is.finite(lower) & is.finite(upper), (upper - lower) / 6,
                         ifelse(start != 0, abs(start) / 2, 1)))

  data.frame(name = nm, start = unname(start), lower = unname(lower),
             upper = unname(upper), scale = unname(scale), g0 = unname(g0),
             width = unname(width), stringsAsFactors = FALSE)
}

expand_arg <- function(x, nm, what, fill) {
  out <- stats::setNames(rep(fill, length(nm)), nm)
  if (is.null(x)) return(out)
  if (is.null(names(x))) {
    if (length(x) == 1L) {
      out[] <- x
    } else if (length(x) == length(nm)) {
      out[] <- x
    } else {
      stop("`", what, "` must be named, or of length 1 or length(start).",
           call. = FALSE)
    }
  } else {
    unknown <- setdiff(names(x), nm)
    if (length(unknown)) {
      stop("`", what, "` names quantities not in `start`: ",
           paste(unknown, collapse = ", "), call. = FALSE)
    }
    out[names(x)] <- x
  }
  out
}

g_to_theta <- function(g, spec) {
  stats::setNames(ifelse(spec$scale == "log", exp(g), g), spec$name)
}

theta_to_g <- function(theta, spec) {
  ifelse(spec$scale == "log", log(theta), theta)
}

z_to_theta <- function(z, spec) g_to_theta(spec$g0 + z * spec$width, spec)

clamp <- function(theta, spec) {
  stats::setNames(pmin(pmax(theta, spec$lower), spec$upper), spec$name)
}

# Internal-scale bounds, used to initialise particle swarms.
z_bounds <- function(spec, init_range = 3) {
  zl <- (suppressWarnings(theta_to_g(spec$lower, spec)) - spec$g0) / spec$width
  zu <- (theta_to_g(spec$upper, spec) - spec$g0) / spec$width
  zl[!is.finite(zl)] <- -init_range
  zu[!is.finite(zu)] <- init_range
  list(lower = zl, upper = zu)
}

# ---------------------------------------------------------------------------
# Objective

# Build the residual function. It returns a vector `r` whose sum of squares,
# plus the attribute `logdet` (0 unless a noise model is active), is the
# objective. The common case -- no noise model -- is plain (transformed,
# weighted) least squares and carries no `logdet`; a noise model switches the
# whole problem to the -2 log-likelihood `sum((rt / sigma)^2) + 2 sum(log
# sigma)`, with the standard deviations estimated alongside the parameters.
make_residual_fun <- function(model, data, conditions, error, t0, sim,
                              observables, obs_pars, fixed = numeric(0)) {
  experiments <- names(conditions)
  rows <- split(seq_len(nrow(data)), factor(data$experiment, levels = experiments))
  obs <- data$value
  w <- data$weight
  sqrt_w <- sqrt(w)
  obs_names <- data$name
  name_idx <- split(seq_len(nrow(data)), obs_names)

  # `error` as a custom function or "relative" is a whole-problem residual
  # that predates observables; it cannot be mixed with per-observable
  # transforms or noise models.
  special <- is.function(error) || identical(error, "relative")
  has_noise <- vapply(observables, function(o) !is.null(o@noise), logical(1))
  any_noise <- any(has_noise)
  if (special && (any(vapply(observables, function(o) o@transform != "lin",
                             logical(1))) || any_noise)) {
    stop("A custom or \"relative\" `error` cannot be combined with ",
         "per-observable transforms or noise models.", call. = FALSE)
  }
  if (any_noise) {
    if (!all(has_noise)) {
      stop("Give every observable a noise model, or none: mixing ",
           "noise-model and weight-based observables is not supported.",
           call. = FALSE)
    }
    if (any(w != 1)) {
      stop("A noise model supersedes `weight`; drop the weights or the ",
           "noise model.", call. = FALSE)
    }
  }

  # The transform for each observation: the observable's own, or the default
  # implied by `error` ("log" for error = \"log\", else linear).
  tau0 <- if (identical(error, "log")) "log" else "lin"
  obs_transform <- vapply(obs_names, function(nm) observables[[nm]]@transform,
                          character(1))
  eff_transform <- ifelse(obs_transform == "lin", tau0, obs_transform)
  tf_groups <- split(seq_along(eff_transform), eff_transform)
  needs_pos <- eff_transform %in% c("log", "log10")

  if (!special && any(needs_pos & obs <= 0)) {
    stop("log / log10 observables need positive observations.", call. = FALSE)
  }
  if (identical(error, "relative") && any(obs[w > 0] == 0)) {
    stop("error = \"relative\" needs non-zero observations.", call. = FALSE)
  }

  function(theta) {
    # Fixed parameters are not estimated; fold them in so model quantities are
    # simulated with them and fixed observable parameters are available to the
    # observables, exactly as the estimated ones are.
    if (length(fixed)) theta <- c(theta, fixed)
    # Observable (and noise) parameters are estimated but are not model
    # quantities, so they are evaluated in the observable, not simulated.
    opv <- theta[intersect(obs_pars, names(theta))]
    pred <- numeric(nrow(data))
    for (ex in experiments) {
      idx <- rows[[ex]]
      cond <- conditions[[ex]]
      values <- theta
      if (!is.null(cond$values)) values[names(cond$values)] <- cond$values
      sim_values <- values[setdiff(names(values), obs_pars)]
      times <- sort(unique(c(t0, data$time[idx])))
      args <- c(list(model = model, times = times, values = sim_values),
                cond[setdiff(names(cond), "values")], sim)
      # A failed integration is not an error here, only a bad point: its
      # warnings and the integrator's console messages are suppressed.
      out <- NULL
      utils::capture.output(out <- tryCatch(
        withCallingHandlers(do.call(qsp_simulate, args),
                            warning = function(w) invokeRestart("muffleWarning")),
        error = function(e) NULL))
      if (is.null(out) || nrow(out) < length(times)) return(NULL)
      tpos <- match(data$time[idx], out$time)
      for (nm in unique(data$name[idx])) {
        these <- data$name[idx] == nm
        pred[idx[these]] <-
          eval_observable(observables[[nm]], out[tpos[these], , drop = FALSE],
                          opv)
      }
    }
    if (any(!is.finite(pred))) return(NULL)

    if (special) {
      r <- if (is.function(error)) {
        error(obs, pred, data)
      } else { # relative
        res <- numeric(length(obs))
        pos <- w > 0
        res[pos] <- sqrt_w[pos] * (obs[pos] - pred[pos]) / obs[pos]
        res
      }
      if (any(!is.finite(r))) return(NULL)
      attr(r, "pred") <- pred
      return(r)
    }

    # Residuals on each observable's transform scale.
    if (any(needs_pos & pred <= 0)) return(NULL)
    t_obs <- obs
    t_pred <- pred
    for (tf in names(tf_groups)) {
      if (tf == "lin") next
      k <- tf_groups[[tf]]
      t_obs[k] <- apply_transform(obs[k], tf)
      t_pred[k] <- apply_transform(pred[k], tf)
    }
    rt <- t_obs - t_pred

    if (!any_noise) { # weighted least squares (the common case)
      r <- sqrt_w * rt
      if (any(!is.finite(r))) return(NULL)
      attr(r, "pred") <- pred
      return(r)
    }

    # Likelihood: the standard deviation of each observation from its noise
    # model, so the objective is the -2 log-likelihood.
    sigma <- numeric(length(obs))
    for (nm in names(name_idx)) {
      k <- name_idx[[nm]]
      sigma[k] <- eval_noise(observables[[nm]], pred[k], opv)
    }
    if (any(!is.finite(sigma)) || any(sigma <= 0)) return(NULL)
    r <- rt / sigma
    if (any(!is.finite(r))) return(NULL)
    attr(r, "pred") <- pred
    attr(r, "logdet") <- sum(2 * log(sigma))
    r
  }
}

# The objective for a residual vector from make_residual_fun(): the sum of
# squares, plus the log-variance term when a noise model is active.
objective_value <- function(r) sum(r^2) + (attr(r, "logdet") %||% 0)

# Objective on the internal scale, tracking the best point seen.
make_objective <- function(spec, resid_fun, fail_value = 1e100, trace = FALSE) {
  n_eval <- 0
  best_value <- Inf
  best_z <- rep(0, nrow(spec))
  g_lower <- suppressWarnings(theta_to_g(spec$lower, spec))
  g_upper <- theta_to_g(spec$upper, spec)

  fn <- function(z) {
    n_eval <<- n_eval + 1
    g <- spec$g0 + z * spec$width
    g_in <- pmin(pmax(g, g_lower), g_upper)
    viol <- sum(((g - g_in) / spec$width)^2)
    theta <- g_to_theta(g_in, spec)
    r <- resid_fun(theta)
    value <- if (is.null(r)) fail_value else objective_value(r)
    if (viol > 0 && value < fail_value) {
      # Penalise leaving the box. The multiplicative form keeps a sum of
      # squares scale-free; a likelihood objective can be negative, so add.
      value <- if (is.null(attr(r, "logdet"))) (value + 1) * (1 + viol) - 1
               else value + viol * (abs(value) + 1)
    }
    if (!is.finite(value)) value <- fail_value
    if (value < best_value) {
      best_value <<- value
      best_z <<- (g_in - spec$g0) / spec$width
      if (trace) message(sprintf("  eval %6d  objective %.6g", n_eval, value))
    }
    value
  }
  list(fn = fn,
       n_eval = function() n_eval,
       best_value = function() best_value,
       best_z = function() best_z)
}

# ---------------------------------------------------------------------------
# Optimizers

method_control <- function(control, m, methods) {
  if (length(control) && !is.null(names(control)) &&
      all(names(control) %in% optimizers()) &&
      all(vapply(control, is.list, logical(1)))) {
    control[[m]] %||% list()
  } else {
    control
  }
}

run_optimizer <- function(m, fn, z0, spec, ctrl) {
  p <- length(z0)
  if (m %in% ensmallen_methods()) {
    b <- z_bounds(spec, ctrl$init_range %||% 3)
    ctrl$init_range <- NULL
    if (m == "spsa") {
      # SPSA steps along a finite-difference gradient, so its gains depend
      # on the scale of the objective. Its logarithm has the same minimum
      # and makes the default gains scale-free; it also keeps the penalty
      # of a failed simulation from producing an enormous step.
      f <- fn
      fn <- function(z) log(f(z) + 1e-300)
      ctrl$fail_value <- log(1e100)
    }
    .ens_optim(fn, z0, m, ctrl, b$lower, b$upper)
  } else if (m == "nelder-mead") {
    if (p == 1L) {
      # Nelder-Mead is unreliable in one dimension; use Brent on a wide box.
      stats::optimize(function(z) fn(z), interval = c(-10, 10),
                      tol = ctrl$tolerance %||% 1e-8)
    } else {
      stats::optim(z0, fn, method = "Nelder-Mead",
                   control = list(maxit = ctrl$max_eval %||% 2000,
                                  reltol = ctrl$tolerance %||% 1e-10))
    }
  } else if (m == "bobyqa") {
    if (!requireNamespace("minqa", quietly = TRUE)) {
      stop("method = \"bobyqa\" needs the minqa package.", call. = FALSE)
    }
    if (p < 2L) stop("method = \"bobyqa\" needs two or more estimated ",
                     "quantities.", call. = FALSE)
    minqa::bobyqa(z0, fn, control = list(
      rhobeg = ctrl$rhobeg %||% 0.5, rhoend = ctrl$rhoend %||% 1e-8,
      maxfun = ctrl$max_eval %||% 5000, iprint = 0))
  } else if (m == "sbplx") {
    if (!requireNamespace("nloptr", quietly = TRUE)) {
      stop("method = \"sbplx\" needs the nloptr package.", call. = FALSE)
    }
    nloptr::sbplx(z0, fn, control = list(
      maxeval = ctrl$max_eval %||% 5000, xtol_rel = ctrl$tolerance %||% 1e-8))
  }
}

# ---------------------------------------------------------------------------
# Standard errors

uncertainty <- function(theta, spec, resid_fun, value, n, p,
                        likelihood = FALSE) {
  na <- stats::setNames(rep(NA_real_, p), spec$name)
  empty <- list(se = na, vcov = NULL,
                ci = cbind(lower = na, upper = na))
  if (n <= p) {
    warning("No standard errors: as many parameters as observations.",
            call. = FALSE)
    return(empty)
  }
  failed <- function() {
    warning("No standard errors: the model failed to simulate near the ",
            "optimum.", call. = FALSE)
    empty
  }
  g <- theta_to_g(theta, spec)

  if (!likelihood) {
    # Gauss-Newton covariance from the residual Jacobian (least squares).
    h <- ifelse(spec$scale == "log", 1e-4,
                1e-4 * ifelse(theta != 0, abs(theta), spec$width))
    J <- matrix(NA_real_, n, p)
    for (j in seq_len(p)) {
      gp <- g; gp[j] <- g[j] + h[j]
      gm <- g; gm[j] <- g[j] - h[j]
      rp <- resid_fun(g_to_theta(gp, spec))
      rm <- resid_fun(g_to_theta(gm, spec))
      if (is.null(rp) || is.null(rm)) return(failed())
      J[, j] <- (rp - rm) / (2 * h[j])
    }
    s2 <- value / (n - p)
    cov_g <- tryCatch(s2 * solve(crossprod(J)), error = function(e) NULL)
  } else {
    # The objective is a -2 log-likelihood, so Gauss-Newton on the residuals
    # no longer holds. Use a finite-difference Hessian of the objective; the
    # observed information is H / 2, hence the covariance is 2 H^-1. A larger
    # step than for the Jacobian, since second differences are noisier on an
    # ODE objective.
    h <- ifelse(spec$scale == "log", 1e-3,
                1e-3 * ifelse(theta != 0, abs(theta), spec$width))
    obj_g <- function(gv) {
      rr <- resid_fun(g_to_theta(gv, spec))
      if (is.null(rr)) NA_real_ else objective_value(rr)
    }
    H <- fd_hessian(obj_g, g, h)
    if (any(!is.finite(H))) return(failed())
    cov_g <- tryCatch(2 * solve(H), error = function(e) NULL)
  }

  if (is.null(cov_g) || any(!is.finite(diag(cov_g))) || any(diag(cov_g) < 0)) {
    warning("No standard errors: the information matrix is singular, so ",
            "some parameters are not identifiable from these data.",
            call. = FALSE)
    return(empty)
  }
  # Delta method back to the natural scale.
  d <- ifelse(spec$scale == "log", theta, 1)
  vc <- cov_g * outer(d, d)
  dimnames(vc) <- list(spec$name, spec$name)
  se_g <- sqrt(diag(cov_g))
  q <- if (likelihood) stats::qnorm(0.975) else stats::qt(0.975, n - p)
  ci <- cbind(lower = g_to_theta(g - q * se_g, spec),
              upper = g_to_theta(g + q * se_g, spec))
  rownames(ci) <- spec$name
  list(se = stats::setNames(sqrt(diag(vc)), spec$name), vcov = vc, ci = ci)
}

# Symmetric finite-difference Hessian of a scalar function `f` at `g`, with
# per-coordinate step `h`. Returns a matrix of NA if `f` is non-finite at any
# point used (e.g. the model failed to simulate).
fd_hessian <- function(f, g, h) {
  p <- length(g)
  H <- matrix(NA_real_, p, p)
  f0 <- f(g)
  if (!is.finite(f0)) return(H)
  bump <- function(i, si, j = NULL, sj = NULL) {
    gv <- g; gv[i] <- gv[i] + si * h[i]
    if (!is.null(j)) gv[j] <- gv[j] + sj * h[j]
    f(gv)
  }
  for (i in seq_len(p)) {
    H[i, i] <- (bump(i, 1) - 2 * f0 + bump(i, -1)) / (h[i]^2)
    for (j in seq_len(p)) {
      if (j <= i) next
      H[i, j] <- H[j, i] <-
        (bump(i, 1, j, 1) - bump(i, 1, j, -1) -
           bump(i, -1, j, 1) + bump(i, -1, j, -1)) / (4 * h[i] * h[j])
    }
  }
  H
}
