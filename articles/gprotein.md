# Fitting the yeast G protein cycle

This vignette fits a published systems-biology model to experimental
data with `qspfit`, reproducing a classic parameter-estimation example:
the yeast heterotrimeric **G protein cycle** of Yi, Kitano and Simon
(2003). It shows the whole path — read an SBML model, map a model output
to a measured quantity with an *observable*, and estimate a rate
constant — and along the way demonstrates a **composite observable**,
where the measured quantity is a function of several model states.

The worked example mirrors the MathWorks SimBiology tutorial on this
model; the numbers below line up with the values that tutorial reports.

## The model

The model describes the activation cycle of a heterotrimeric G protein
in the yeast pheromone response: ligand (`L`) binds receptor (`R`) to
form `RL`, which catalyses activation of the G protein (`G`) into its
active form (`Ga`) plus the `Gbg` dimer; `Ga` then deactivates to `Gd`,
which re-associates with `Gbg` to regenerate `G`. The SBML file is
bundled with the package (BioModels `BIOMD0000000072`, released under
CC0).

``` r

library(qspfit)

sbml <- system.file("extdata", "Yi2003_GproteinCycle.xml", package = "qspfit")
model <- qsp_model(sbml)

names(model$init)        # species
#> [1] "L"   "R"   "G"   "Gbg" "Gd"  "Ga"  "RL"
names(model$parameters)  # rate constants (local reaction parameters)
#> [1] "reaction_0_k2" "reaction_0_k1" "reaction_1_v"  "reaction_2_k1"
#> [5] "reaction_3_k1" "reaction_4_k1" "reaction_5_k1" "reaction_6_k1"
```

`r2sbml` disambiguates the per-reaction rate constants by reaction, so
the G protein deactivation rate `kGd` — the `Ga -> Gd` reaction we will
estimate — is named `reaction_6_k1` (nominal value 0.11).

## Baseline simulation

Simulating from the published parameters reproduces the characteristic
pulse of G protein activation: `Ga` rises within ~30 s, then decays as
the system adapts.

``` r

times <- seq(0, 600, by = 5)
sim <- qsp_simulate(model, times)

plot(sim$time, sim$Ga, type = "l", lwd = 2, col = "steelblue",
     xlab = "time (s)", ylab = "active G protein, Ga (molecules)",
     main = "Baseline G protein activation")
```

![](gprotein_files/figure-html/simulate-1.png)

## The experimental data

The measurements are the fraction of active G protein over time, from
Fig. 5 of Yi et al. (2003) — nine time points from 0 to 600 s.

``` r

gdata <- data.frame(
  time   = c(0, 10, 30, 60, 110, 210, 300, 450, 600),
  GaFrac = c(0, 0.35, 0.40, 0.36, 0.39, 0.33, 0.24, 0.17, 0.20)
)
gdata
#>   time GaFrac
#> 1    0   0.00
#> 2   10   0.35
#> 3   30   0.40
#> 4   60   0.36
#> 5  110   0.39
#> 6  210   0.33
#> 7  300   0.24
#> 8  450   0.17
#> 9  600   0.20
```

The measured quantity, `GaFrac`, is not a single model state: it is the
*fraction* of G protein in the active form,

``` math
\mathrm{GaFrac} = \frac{\mathrm{Ga}}{\mathrm{Ga} + \mathrm{G} + \mathrm{Gd}}.
```

In `qspfit` that mapping is a **composite observable** — a one-sided
formula over the model’s states:

``` r

observables <- list(
  GaFrac = qsp_observable(~ Ga / (Ga + G + Gd))
)
```

Because `GaFrac` is an observable and not a model variable, the data
column can carry its own name;
[`qsp_fit()`](https://sn248.github.io/qspfit/reference/qsp_fit.md)
evaluates the formula on the simulation to form the prediction.

## Estimating the deactivation rate

We estimate the single rate constant `kGd` (`reaction_6_k1`) from a
deliberately off starting value, minimising the least-squares difference
between the observed and predicted active fraction.

``` r

fit <- qsp_fit(model, gdata,
               start = c(reaction_6_k1 = 0.05),
               observables = observables,
               method = c("cmaes", "nelder-mead"),
               error = "ls", scale = "log", seed = 1)

summary(fit)
#> $table
#>               start  estimate          se  rse_pct  lower_95 upper_95 scale
#> reaction_6_k1  0.05 0.1217039 0.008119651 6.671642 0.1043492 0.141945   log
#> 
#> $value
#> [1] 0.01110159
#> 
#> $objective_type
#> [1] "SSR"
#> 
#> $n_obs
#> [1] 9
#> 
#> $df
#> [1] 8
#> 
#> $sigma
#> [1] 0.03725183
#> 
#> $aic
#> [1] NA
#> 
#> $bic
#> [1] NA
#> 
#> $steps
#>        method      value n_eval seconds
#> 1       cmaes 0.01110171    370   5.219
#> 2 nelder-mead 0.01110159     30   0.400
#> 
#> $error
#> [1] "ls"
#> 
#> $cor
#>               reaction_6_k1
#> reaction_6_k1             1
#> 
#> attr(,"class")
#> [1] "summary.qspfit"
```

The estimate is close to 0.1217 s⁻¹, matching the SimBiology tutorial’s
reported `kGd` of 0.1214. (The standard error differs slightly between
tools because of how each scales the covariance matrix.)

## Fit versus data

[`plot()`](https://rdrr.io/r/graphics/plot.default.html) overlays the
fitted prediction on the observations. Since `GaFrac` is a composite
observable, `qspfit` evaluates it on the fitted simulation
automatically.

``` r

plot(fit)
```

![](gprotein_files/figure-html/plot-fit-1.png)

## A structured problem (optional)

The same fit can be packaged as a validated `qsp_problem` — the
container the PEtab reader and the website build on — and then fitted.
This separates *defining* the problem from *solving* it:

``` r

prob <- qsp_problem(model, gdata,
                    start = c(reaction_6_k1 = 0.05),
                    observables = observables, error = "ls")
prob
#> <qsp_problem>
#>   data:        9 observations of 1 quantity(ies) over 1 experiment(s)
#>   observables: GaFrac
#>   estimated:   1 model + 0 observable parameter(s)
#>   parameters:  reaction_6_k1
#>   residual:    ls

fit2 <- qsp_fit(prob, method = c("cmaes", "nelder-mead"), seed = 1)
coef(fit2)
#> reaction_6_k1 
#>     0.1217039
```

## Notes

- The SimBiology tutorial also demonstrates a four-parameter fit (`kGa`,
  `kRs`, `kRD1`, `kGd`), which it notes is “for illustrative purposes
  only” and may not be biologically meaningful; the same can be done
  here by estimating those reaction parameters together.
- Model: BioModels `BIOMD0000000072` (CC0). Data: Fig. 5 of Yi T.-M.,
  Kitano H., Simon M. I. (2003), *A quantitative characterization of the
  yeast heterotrimeric G protein cycle*, PNAS 100(19):10764–10769.
