# Reproducing a blood coagulation QSP model

This vignette shows that `qspfit` can load and simulate a large,
published Quantitative Systems Pharmacology model unchanged, and
reproduce its signature output. The model is the human **blood
coagulation network** of Nayak et al. (2015) — a 65-species, 62-reaction
mechanistic model of the extrinsic and intrinsic coagulation pathways,
culminating in thrombin generation.

Unlike the small `gprotein` example, nothing here is hand-written: the
model comes straight from BioModels as SBML (exported from SimBiology),
and `r2sbml` converts it — 65 species, 62 mass-action reactions, 17
initial assignments and the derived output — directly into something
[`qsp_simulate()`](https://sn248.github.io/qspfit/reference/qsp_simulate.md)
runs.

## Loading the model

``` r

library(qspfit)

sbml <- system.file("extdata", "Nayak2015_BloodCoagulation.xml",
                    package = "qspfit")
model <- qsp_model(sbml)

length(model$init)        # species (state variables)
#> [1] 65
length(model$parameters)  # rate constants and other parameters
#> [1] 106
```

The coagulation factors are all present as states — tissue factor
(`TF`), the zymogens and their activated forms (`VII`/`VIIa`, `X`/`Xa`,
`IX`/`IXa`, `II`/`IIa`, …), and the complexes between them:

``` r

intersect(c("TF", "VII", "VIIa", "X", "Xa", "IX", "IXa", "II", "IIa"),
          names(model$init))
#> [1] "TF"   "VII"  "VIIa" "X"    "Xa"   "IX"   "IXa"  "II"   "IIa"
```

Here `IIa` is **thrombin**, the central effector of the network.
Physiological starting amounts were set by the model’s initial
assignments:

``` r

round(model$init[c("TF", "VII", "X", "II")], 3)
#>      TF     VII       X      II 
#>   0.001   5.833  93.333 816.660
```

The model also carries one derived output — the *measurable* thrombin,
free thrombin plus thrombin captured by α2-macroglobulin, which is what
a thrombin generation assay records. It is exposed through
`model$outputs` (with the identifier SimBiology assigned it):

``` r

total_thrombin <- model$outputs
total_thrombin
#> [1] "mw85e2714d_e6e5_47d5_9ffc_d90573faebe1"
```

## Baseline thrombin generation

Simulating from the tissue-factor–initiated resting state reproduces the
characteristic thrombin-generation curve: a lag phase while the
extrinsic pathway primes, a sharp burst of thrombin, then decline as
inhibitors take over.

``` r

times <- seq(0, 1500, by = 10)
sim <- qsp_simulate(model, times)

plot(sim$time / 60, sim[[total_thrombin]], type = "l", lwd = 2,
     col = "firebrick", xlab = "time (min)",
     ylab = "thrombin (nM)", main = "Baseline thrombin generation")
lines(sim$time / 60, sim$IIa, lwd = 2, col = "steelblue", lty = 2)
legend("topright", c("measurable thrombin (free + bound)", "free thrombin (IIa)"),
       col = c("firebrick", "steelblue"), lwd = 2, lty = c(1, 2), bty = "n")
```

![](coagulation_files/figure-html/simulate-1.png)

The curve has the shape and scale reported for this model: essentially
no thrombin for the first few minutes, a burst peaking in the
tens-to-low-hundreds of nanomolar, then a return toward baseline.

The standard thrombin-generation summary metrics fall straight out of
the simulated curve:

``` r

thr <- sim[[total_thrombin]]
onset <- sim$time[which(thr > 1)[1]] / 60          # first time above 1 nM
peak  <- max(thr)
ttp   <- sim$time[which.max(thr)] / 60              # time to peak
data.frame(
  metric = c("lag time (min)", "peak thrombin (nM)", "time to peak (min)"),
  value  = round(c(onset, peak, ttp), 2)
)
#>               metric  value
#> 1     lag time (min)   4.83
#> 2 peak thrombin (nM) 145.42
#> 3 time to peak (min)  12.67
```

## Notes

- This is a reproduction of the baseline (resting,
  tissue-factor–initiated) scenario only. The original paper also
  calibrates the model against in-house thrombin-generation and aPTT
  data and explores therapies and factor deficiencies; that data is not
  part of the BioModels entry.
- The model loads and simulates without modification — a useful check
  that `qspfit`/`r2sbml` handle a realistically sized QSP model (many
  species, mass- action kinetics, initial assignments and a derived
  output), not only small textbook systems.
- Model: BioModels
  [`BIOMD0000000611`](https://www.biomodels.org/BIOMD0000000611) (CC0).
  Reference: Nayak S. *et al.* (2015), *Using a Systems Pharmacology
  Model of the Blood Coagulation Network to Predict the Effects of
  Various Therapies on Biomarkers*, CPT:PSP 4(7):396–405.
