# Reproducing published results from BioModels

This vignette takes three curated models from
[BioModels](https://www.biomodels.org) and checks a published result for
each.

| Model | BioModels entry | What is reproduced |
|----|----|----|
| STAT5 dimerization, Boehm et al. (2014) | `BIOMD0000000591` | Parameter estimates, refitted to the original data |
| EGF-Akt-S6 signalling, Fujita et al. (2010) | `BIOMD0000000262` | Dose response in the original data, without refitting |
| Beta-cell mass and diabetes, Topp et al. (2000) | `BIOMD0000000341` | Two stable steady states separated by a saddle |

BioModels supplies the model but rarely the measurements. For the first
two models the data come from the [PEtab benchmark
collection](https://github.com/PEtab-dev/petab-benchmark-problems). All
files are bundled with `qspfit`, so nothing is downloaded here.

``` r

library(qspfit)
extdata <- function(f) system.file("extdata", f, package = "qspfit")
```

## STAT5 dimerization: recovering published estimates

Boehm et al. measured STAT5A and STAT5B in BaF3 cells for four hours
after stimulation with erythropoietin. Phosphorylated STAT5 forms homo-
and heterodimers, which enter the nucleus and return at different rates.
The original study estimated six rate constants from three measured
percentages.

``` r

stat5 <- qsp_model(extdata("Boehm2014_STAT5.xml"))
stat5_data <- read.csv(extdata("Boehm2014_STAT5_data.csv"))

# The measured quantities are outputs of the BioModels file, under other names.
outputs <- c(pSTAT5A_rel = "pAFull", pSTAT5B_rel = "pBFull",
             rSTAT5A_rel = "rAFull")
stat5_data$name <- unname(outputs[stat5_data$observable])
table(stat5_data$observable)
#> 
#> pSTAT5A_rel pSTAT5B_rel rSTAT5A_rel 
#>          16          16          16
```

### Check the model before fitting

The `reference` column holds the benchmark’s simulation at its
best-known fit. The BioModels file stores nearly the same parameter
values, so simulating it should give the same curves.

``` r

at_data <- function(sim, data) {
  sim <- sim[match(data$time, sim$time), ]
  mapply(function(i, nm) sim[[nm]][i], seq_len(nrow(data)), data$name)
}
# Negative log-likelihood, with each observable's SD at its best value
nll <- function(pred, data) {
  s2 <- ave((data$value - pred)^2, data$name)
  sum(log(2 * pi * s2) + 1) / 2
}
times <- sort(unique(stat5_data$time))

as_stored <- at_data(qsp_simulate(stat5, times), stat5_data)
max(abs(as_stored - stat5_data$reference))
#> [1] 13.08666
c(reference = nll(stat5_data$reference, stat5_data),
  as_stored = nll(as_stored, stat5_data))
#> reference as_stored 
#>  138.2220  156.2587
```

It does not: some predictions are off by 13 percentage points. The cause
is compartment volume. The benchmark model multiplies every rate by the
volume of the compartment it happens in. The BioModels file has an extra
division by the cytoplasm volume (1.4) in the phosphorylation rates, and
no volume in the transport rates. The same numbers therefore mean
different things in the two files. The conversion is a constant factor
for each parameter:

``` r

cyt <- stat5$constants[["cyt"]]
nuc <- stat5$constants[["nuc"]]
to_biomodels <- c(Epo_degradation_BaF3 = 1,
                  k_phos       = cyt, k_imp_homo = cyt, k_imp_hetero = cyt,
                  k_exp_homo   = nuc, k_exp_hetero = nuc)
published <- stat5$parameters[names(to_biomodels)]

converted <- at_data(
  qsp_simulate(stat5, times, values = published * to_biomodels), stat5_data)
max(abs(converted - stat5_data$reference))
#> [1] 0.002286727
nll(converted, stat5_data)
#> [1] 138.2219
```

The curves now agree, and so does the likelihood. Skipping this check
would not have made the fit fail. It would have returned a good fit
whose `k_phos` was 40% away from the published value, with no sign of
why.

### Refit from a distant start

The start values below are round numbers, between about 3 and 1400 times
away from the published ones (here, the values stored in the BioModels
entry). Each observable has its own unknown standard deviation, so the
objective is a likelihood with nine estimated quantities.

``` r

observables <- list(
  pAFull = qsp_observable(~ pAFull, noise = ~ sd_pA),
  pBFull = qsp_observable(~ pBFull, noise = ~ sd_pB),
  rAFull = qsp_observable(~ rAFull, noise = ~ sd_rA)
)
start <- c(Epo_degradation_BaF3 = 0.1, k_phos = 1000, k_imp_homo = 100,
           k_imp_hetero = 0.1, k_exp_homo = 1e-3, k_exp_hetero = 1e-3)
sds <- c(sd_pA = 10, sd_pB = 10, sd_rA = 10)

fit <- qsp_fit(
  stat5, stat5_data[c("time", "name", "value")],
  start = c(start, sds),
  lower = c(1e-5 * to_biomodels, sds / 100),   # the benchmark's rate bounds
  upper = c(1e5 * to_biomodels, sds * 10),
  observables = observables,
  method = c("bobyqa", "sbplx"),
  control = list(bobyqa = list(max_eval = 810), sbplx = list(max_eval = 500)),
  sim = list(method = "bdf", atol = 1e-6),     # the model is stiff
  se = FALSE
)
fit$steps
#>   method    value n_eval seconds
#> 1 bobyqa 188.7659    812   8.571
#> 2  sbplx 188.2284    502   4.264
```

``` r

estimate <- coef(fit)[names(to_biomodels)] / to_biomodels
data.frame(start     = signif(start / to_biomodels, 3),
           estimate  = signif(estimate, 4),
           published = signif(published, 4),
           ratio     = round(estimate / published, 3))
#>                         start  estimate published ratio
#> Epo_degradation_BaF3 1.00e-01 2.721e-02 2.698e-02 1.009
#> k_phos               7.14e+02 1.578e+04 1.577e+04 1.001
#> k_imp_homo           7.14e+01 9.219e+04 9.681e+04 0.952
#> k_imp_hetero         7.14e-02 1.626e-02 1.637e-02 0.993
#> k_exp_homo           2.22e-03 6.214e-03 6.172e-03 1.007
#> k_exp_hetero         2.22e-03 1.001e-05 1.001e-05 1.000

# qsp_fit() leaves out the constant term n * log(2 * pi)
c(refit     = (fit$value + nrow(stat5_data) * log(2 * pi)) / 2,
  reference = nll(stat5_data$reference, stat5_data))
#>     refit reference 
#>  138.2232  138.2220
```

Four of the six constants and the likelihood match the published fit.
The other two need care:

- **`k_imp_homo` is not determined by the data.** Homodimers enter the
  nucleus so fast that any large value gives the same curves. The
  published value, near 10⁵, is one of many that fit equally well.
- **`k_exp_hetero` sits on its lower bound.** The data say only that
  heterodimers leave the nucleus very slowly.

This is also why `se = FALSE`: curvature-based standard errors mean
little for a parameter on a bound or one that the data do not determine.

``` r

grid <- seq(0, 240, by = 1)
curve <- qsp_simulate(stat5, grid, values = coef(fit)[names(to_biomodels)])
old <- par(mfrow = c(1, 3), mar = c(4, 4, 2, 1))
for (o in names(outputs)) {
  d <- stat5_data[stat5_data$observable == o, ]
  plot(d$time, d$value, pch = 19, ylim = c(0, 100), main = o,
       xlab = "time (min)", ylab = "%")
  lines(grid, curve[[outputs[[o]]]], lwd = 2, col = "steelblue")
  lines(d$time, d$reference, lty = 2, col = "firebrick")
}
legend("topright", c("refit", "reference"), lty = 1:2,
       col = c("steelblue", "firebrick"), bty = "n")
```

![](reproducing-results_files/figure-html/stat5-plot-1.png)

``` r

par(old)
```

The reference line is drawn only between measurement times, so it looks
angular where the response is fast.

### Use more than one optimizer run

This likelihood has false minima. From the same start, `"sbplx"` alone
stopped at a visibly worse fit. The default CMA-ES followed by `"sbplx"`
was more reliable, reaching the published optimum for each of three
seeds, but took several times as long:

``` r

qsp_fit(..., method = c("cmaes", "sbplx"), seed = 1)
```

For a new problem there is no published answer to compare with, so run
several seeds or starts and check that they agree.

## EGF-Akt-S6: a dose response without refitting

Fujita et al. stimulated PC12 cells with EGF and followed three proteins
in sequence: the receptor (EGFR), Akt and S6. Their counterintuitive
finding was that weak, sustained receptor phosphorylation activates S6
more than strong, transient phosphorylation does.

Here the stored parameters are left alone. Each constant EGF dose is
simulated and compared with the original measurements.

``` r

akt <- qsp_model(extdata("Fujita2010_AktSignalling.xml"))
akt_data <- read.csv(extdata("Fujita2010_AktSignalling_data.csv"))
akt_data$name <- sub("_tot$", "_total", akt_data$observable)

doses <- sort(unique(akt_data$egf))
simulate_dose <- function(dose, times) {
  # A constant dose; the file's default protocol is a ramp.
  qsp_simulate(akt, times, values = c(EGF_conc_step = dose,
                                      EGF_conc_impulse = 0,
                                      EGF_conc_ramp = 0))
}
akt_data$pred <- NA_real_
for (dose in doses) {
  k <- akt_data$egf == dose
  sim <- simulate_dose(dose, sort(unique(akt_data$time[k])))
  akt_data$pred[k] <- at_data(sim, akt_data[k, ])
}
```

The highest level reached at any measured time, for each dose (ng/mL):

``` r

peaks <- function(column, protein) {
  k <- akt_data$name == protein
  round(tapply(akt_data[[column]][k], akt_data$egf[k], max), 2)
}
rbind("pEGFR measured" = peaks("value", "pEGFR_total"),
      "pEGFR model"    = peaks("pred", "pEGFR_total"),
      "pS6 measured"   = peaks("value", "pS6_total"),
      "pS6 model"      = peaks("pred", "pS6_total"))
#>                 0.1  0.3    1    3   10   30
#> pEGFR measured 0.01 0.04 0.13 0.49 0.91 0.96
#> pEGFR model    0.03 0.07 0.22 0.51 0.87 0.96
#> pS6 measured   0.45 0.86 1.00 0.93 0.75 0.62
#> pS6 model      0.49 0.78 1.02 0.85 0.66 0.59
```

The finding is there in both the data and the model. Receptor
phosphorylation keeps rising with dose, while S6 phosphorylation peaks
at 1 ng/mL and then falls.

``` r

cols <- hcl.colors(length(doses), "viridis", rev = TRUE)
grid <- seq(0, 3600, by = 20)
curves <- lapply(doses, simulate_dose, times = grid)
old <- par(mfrow = c(2, 2), mar = c(4, 4, 2, 1))
for (p in c("pEGFR_total", "pAkt_total", "pS6_total")) {
  plot(NA, xlim = c(0, 60), ylim = c(0, 1.4), main = p,
       xlab = "time (min)", ylab = "relative level")
  for (i in seq_along(doses)) {
    d <- akt_data[akt_data$name == p & akt_data$egf == doses[i], ]
    points(d$time / 60, d$value, pch = 19, col = cols[i])
    lines(grid / 60, curves[[i]][[p]], lwd = 2, col = cols[i])
  }
}
plot.new()
legend("center", paste(doses, "ng/mL"), title = "EGF", col = cols, lwd = 2,
       pch = 19, bty = "n")
```

![](reproducing-results_files/figure-html/akt-plot-1.png)

``` r

par(old)
```

The agreement is not perfect. As a summary, the share of the variance in
the data that the model explains is:

``` r

sapply(split(akt_data, akt_data$name), function(d)
  round(1 - sum((d$value - d$pred)^2) / sum((d$value - mean(d$value))^2), 2))
#>  pAkt_total pEGFR_total   pS6_total 
#>        0.96        0.87        0.96
```

## Beta-cell mass: two stable states

Not every published result is a fit. Topp et al. modelled glucose (`G`,
mg/dL), insulin (`I`, µU/mL) and beta-cell mass (`B`, mg). They reported
two stable steady states, one healthy and one diabetic, separated by a
saddle point.

At a steady state with beta cells present, the beta-cell equation
$`-d_0 + r_1 G - r_2 G^2 = 0`$ fixes glucose, and the other two
equations then give insulin and beta-cell mass. Without beta cells, only
glucose remains.

``` r

topp <- qsp_model(extdata("Topp2000_BetaCellMass.xml"))

steady <- with(as.list(topp$parameters), {
  G <- sort(Re(polyroot(c(-d0, r1, -r2))))
  I <- (R0 / G - Eg0) / si
  B <- k * I * (alpha + G^2) / (sigma * G^2)
  rbind(healthy  = c(G = G[1], I = I[1], B = B[1]),
        saddle   = c(G[2], I[2], B[2]),
        diabetic = c(R0 / Eg0, 0, 0))
})
round(steady, 2)
#>            G    I      B
#> healthy  100 10.0 300.00
#> saddle   250  2.8  36.96
#> diabetic 600  0.0   0.00
```

The simulation should agree. Starting close to the saddle, slightly more
or slightly less beta-cell mass should decide the outcome:

``` r

days <- seq(0, 600, by = 2)
from_saddle <- function(mass) {
  qsp_simulate(topp, days, values = c(steady["saddle", c("G", "I")],
                                      B = mass * steady[["saddle", "B"]]))
}
more <- from_saddle(1.05)
less <- from_saddle(0.95)
round(rbind("5% more" = tail(more, 1), "5% less" = tail(less, 1)), 2)
#>         time      G    I      B
#> 5% more  600 100.04 9.99 299.67
#> 5% less  600 600.00 0.00   0.00
```

``` r

old <- par(mfrow = c(1, 2), mar = c(4, 4, 2, 1))
for (v in c("G", "B")) {
  plot(days, more[[v]], type = "l", lwd = 2, col = "steelblue",
       ylim = range(0, more[[v]], less[[v]]), xlab = "time (days)",
       ylab = c(G = "glucose (mg/dL)", B = "beta-cell mass (mg)")[[v]])
  lines(days, less[[v]], lwd = 2, col = "firebrick")
  abline(h = steady[, v], lty = 3, col = "grey50")
}
legend("right", c("5% more", "5% less"), lwd = 2,
       col = c("steelblue", "firebrick"), bty = "n")
```

![](reproducing-results_files/figure-html/topp-plot-1.png)

``` r

par(old)
```

A 10% difference in starting beta-cell mass separates recovery from
diabetes. The dotted lines are the steady states calculated above.

## What was and was not reproduced

- **STAT5:** the published optimum was recovered from a distant start,
  once the volume conventions were reconciled. Two constants are only
  loosely constrained by the data.
- **EGF-Akt-S6:** the stored parameters reproduce the reported dose
  response. They were not re-estimated.
- **Beta-cell mass:** the steady-state structure described in the paper
  was reproduced. The numerical values come from the model’s equations
  and were not compared with a table in the paper.

Curated models are a good starting point, but compare a simulation with
a known result before fitting. Check compartment volumes, units and the
default dosing protocol first.

## References

- Boehm M. E. *et al.* (2014), *Identification of isoform-specific
  dynamics in phosphorylation-dependent STAT5 dimerization by
  quantitative mass spectrometry and mathematical modeling*, J. Proteome
  Res. <https://doi.org/10.1021/pr5006923>
- Fujita K. A. *et al.* (2010), *Decoupling of receptor and downstream
  signals in the Akt pathway by its low-pass filter characteristics*,
  Sci. Signal. 3(132):ra56. <https://doi.org/10.1126/scisignal.2000810>
- Topp B. *et al.* (2000), *A model of beta-cell mass, insulin, and
  glucose kinetics: pathways to diabetes*, J. Theor. Biol.
  206(4):605-619. <https://doi.org/10.1006/jtbi.2000.2150>
- Schmiester L. *et al.* (2021), *PEtab – Interoperable specification of
  parameter estimation problems in systems biology*, PLOS Comput. Biol.
  17(1). <https://doi.org/10.1371/journal.pcbi.1008646>
