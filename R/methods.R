#' Methods for fitted QSP models
#'
#' @param object,x A `qspfit` from [qsp_fit()].
#' @param ... Unused, or passed on to [qsp_simulate()] by `predict()`.
#' @return
#' * `print()` returns `x`, invisibly.
#' * `summary()` returns a `summary.qspfit` object: a list with the estimates,
#'   standard errors and 95% confidence intervals (`table`), the objective
#'   `value` and `objective_type`, the residual SD (`sigma`) for a
#'   least-squares fit or `aic` and `bic` for a likelihood fit, the optimizer
#'   `steps`, and the correlation matrix of the estimates (`cor`).
#' * `coef()` returns a named numeric vector of estimates.
#' * `vcov()` returns the covariance matrix of the estimates, or `NULL` if
#'   standard errors were not computed.
#' * `fitted()` and `residuals()` return numeric vectors with one element per
#'   row of the fitted data.
#' * `predict()` returns a data frame as from [qsp_simulate()], with one added
#'   column per observable.
#' * `plot()` is called for its side effect, one panel of observations and
#'   fitted curve per experiment and observable, and returns `x`, invisibly.
#' @name qspfit-methods
NULL

#' @rdname qspfit-methods
#' @export
print.qspfit <- function(x, ...) {
  cat("<qspfit>  ", paste(x$method, collapse = " -> "), "\n", sep = "")
  cat("  objective:   ", format(x$value, digits = 6), " (", x$n_obs,
      " observations, ", length(x$par), " estimated, ", x$n_eval,
      " evaluations)\n", sep = "")
  cat("  estimates:\n")
  print(signif(x$par, 5))
  invisible(x)
}

#' @rdname qspfit-methods
#' @export
summary.qspfit <- function(object, ...) {
  tab <- data.frame(
    start = object$start,
    estimate = unname(object$par),
    se = unname(object$se),
    rse_pct = unname(100 * object$se / abs(object$par)),
    lower_95 = unname(object$ci[, "lower"]),
    upper_95 = unname(object$ci[, "upper"]),
    scale = object$spec$scale,
    row.names = names(object$par))
  type <- object$objective_type %||% "SSR"
  lik <- identical(type, "-2 log-likelihood")
  k <- nrow(tab)
  structure(list(table = tab, value = object$value, objective_type = type,
                 n_obs = object$n_obs, df = object$df,
                 sigma = if (!lik) sqrt(object$value / max(object$df, 1)) else NA_real_,
                 aic = if (lik) object$value + 2 * k else NA_real_,
                 bic = if (lik) object$value + log(object$n_obs) * k else NA_real_,
                 steps = object$steps, error = object$error,
                 cor = if (!is.null(object$vcov)) stats::cov2cor(object$vcov)),
            class = "summary.qspfit")
}

#' @export
print.summary.qspfit <- function(x, ...) {
  err <- if (is.function(x$error)) "custom" else x$error
  cat("QSP model fit (residual: ", err, ")\n\n", sep = "")
  print(signif(x$table[, 1:6], 4))
  if (identical(x$objective_type, "-2 log-likelihood")) {
    cat("\nObjective (-2 log-likelihood):", format(x$value, digits = 6),
        " | AIC:", format(x$aic, digits = 6),
        " | BIC:", format(x$bic, digits = 6), "\n")
  } else {
    cat("\nObjective (SSR):", format(x$value, digits = 6),
        " | residual SD:", format(x$sigma, digits = 4),
        "on", x$df, "degrees of freedom\n")
  }
  cat("\nOptimizer steps:\n")
  print(x$steps, row.names = FALSE)
  if (!is.null(x$cor) && nrow(x$cor) > 1L) {
    cat("\nCorrelation of estimates:\n")
    print(round(x$cor, 3))
  }
  invisible(x)
}

#' @rdname qspfit-methods
#' @export
coef.qspfit <- function(object, ...) object$par

#' @rdname qspfit-methods
#' @export
vcov.qspfit <- function(object, ...) object$vcov

#' @rdname qspfit-methods
#' @export
fitted.qspfit <- function(object, ...) object$data$pred

#' @rdname qspfit-methods
#' @export
residuals.qspfit <- function(object, ...) object$data$residual

#' @rdname qspfit-methods
#' @param times Output times for `predict()`; by default a fine grid over
#'   the observations.
#' @param experiment For `predict()`, which experiment's conditions to
#'   simulate; by default the first.
#' @export
predict.qspfit <- function(object, times = NULL, experiment = NULL, ...) {
  if (is.null(object$model)) {
    stop("This fit has no model attached, so it cannot be simulated ",
         "(it was probably reloaded from JSON without one). Attach a model ",
         "with attach_model(fit, qsp_model(...)).", call. = FALSE)
  }
  if (is.null(experiment)) experiment <- names(object$conditions)[1L]
  cond <- object$conditions[[experiment]]
  if (is.null(cond)) stop("Unknown experiment: ", experiment, call. = FALSE)
  if (is.null(times)) {
    tmax <- max(object$data$time[object$data$experiment == experiment])
    times <- seq(object$t0, tmax, length.out = 201)
  }
  values <- object$par
  # Observable parameters (e.g. an assay gain) are not model quantities, so
  # they are evaluated in the observable, not passed to the simulator.
  values <- values[setdiff(names(values), object$obs_pars)]
  if (!is.null(cond$values)) values[names(cond$values)] <- cond$values
  args <- c(list(model = object$model, times = times, values = values),
            cond[setdiff(names(cond), "values")], object$sim, list(...))
  sim <- do.call(qsp_simulate, args)
  add_observable_columns(sim, object)
}

# Append one column per observed `name` to a simulation data frame, holding
# that observable's prediction: `s[[nm]]` then works for composite or
# transformed observables (e.g. `total = ~ ES + P`), not just states and
# outputs. Identity observables reproduce the existing column.
add_observable_columns <- function(sim, object) {
  observables <- object$observables
  if (is.null(observables)) return(sim)
  opv <- object$par[intersect(object$obs_pars, names(object$par))]
  for (nm in names(observables)) {
    sim[[nm]] <- eval_observable(observables[[nm]], sim, opv)
  }
  sim
}

#' @rdname qspfit-methods
#' @param log Passed to [graphics::plot()], e.g. `"y"`.
#' @export
plot.qspfit <- function(x, log = "", ...) {
  d <- x$data
  panels <- unique(d[, c("experiment", "name")])
  n <- nrow(panels)
  nc <- ceiling(sqrt(n))
  op <- graphics::par(mfrow = c(ceiling(n / nc), nc), mar = c(4, 4, 2, 1))
  on.exit(graphics::par(op))
  sims <- lapply(unique(panels$experiment),
                 function(ex) stats::predict(x, experiment = ex))
  names(sims) <- unique(panels$experiment)
  multi <- length(sims) > 1L
  for (i in seq_len(n)) {
    ex <- panels$experiment[i]
    nm <- panels$name[i]
    di <- d[d$experiment == ex & d$name == nm, ]
    s <- sims[[ex]]
    yl <- range(c(di$value, s[[nm]]), finite = TRUE)
    if (grepl("y", log)) yl[1] <- max(yl[1], min(di$value[di$value > 0]))
    graphics::plot(di$time, di$value, log = log, ylim = yl,
                   xlim = range(c(s$time, di$time)), xlab = "time",
                   ylab = nm, main = if (multi) paste0(nm, " (", ex, ")") else nm,
                   pch = 16, ...)
    graphics::lines(s$time, s[[nm]], col = "steelblue", lwd = 2)
  }
  invisible(x)
}
