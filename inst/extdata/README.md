# Bundled example data

## Yi2003_GproteinCycle.xml

The SBML model of the yeast heterotrimeric G protein cycle from:

> Tau-Mu Yi, Hiroaki Kitano, Melvin I. Simon (2003). A quantitative
> characterization of the yeast heterotrimeric G protein cycle.
> *PNAS* **100**(19): 10764–10769. <https://doi.org/10.1073/pnas.1834247100>

Obtained from the BioModels database, model
[`BIOMD0000000072`](https://www.biomodels.org/BIOMD0000000072)
("Yi2003_GproteinCycle"), which is released into the public domain under the
[CC0 1.0 Public Domain Dedication](https://creativecommons.org/publicdomain/zero/1.0/).
The file is bundled unmodified.

Used by the `gprotein` vignette. The nine experimental measurements of the
active-G-protein fraction in that vignette are the values from Fig. 5 of the
Yi et al. (2003) paper above. The worked example is inspired by the MathWorks
SimBiology tutorial "Parameter Scanning, Parameter Estimation, and Sensitivity
Analysis in the Yeast Heterotrimeric G Protein Cycle"; no MATLAB assets are
reproduced here.

## Nayak2015_BloodCoagulation.xml

The SBML model of the human blood coagulation network from:

> Satyaprakash Nayak, Dongwoo Lee, Sucharita Patel-Hett, et al. (2015). Using a
> Systems Pharmacology Model of the Blood Coagulation Network to Predict the
> Effects of Various Therapies on Biomarkers. *CPT: Pharmacometrics & Systems
> Pharmacology* **4**(7): 396–405. <https://doi.org/10.1002/psp4.50>

Obtained from the BioModels database, model
[`BIOMD0000000611`](https://www.biomodels.org/BIOMD0000000611)
("Nayak2015"), released into the public domain under the
[CC0 1.0 Public Domain Dedication](https://creativecommons.org/publicdomain/zero/1.0/).
The BioModels SBML export (SBML L2V4) is bundled unmodified. Used by the
`coagulation` vignette, which reproduces the baseline thrombin-generation
curve.

## Files used by the `reproducing-results` vignette

Three more SBML models from the BioModels database, bundled unmodified under
the same CC0 1.0 terms:

| File | Entry | Publication |
| --- | --- | --- |
| `Boehm2014_STAT5.xml` | `BIOMD0000000591` | <https://doi.org/10.1021/pr5006923> |
| `Fujita2010_AktSignalling.xml` | `BIOMD0000000262` | <https://doi.org/10.1126/scisignal.2000810> |
| `Topp2000_BetaCellMass.xml` | `BIOMD0000000341` | <https://doi.org/10.1006/jtbi.2000.2150> |

`Boehm2014_STAT5_data.csv` and `Fujita2010_AktSignalling_data.csv` hold the
measurements from those two publications, reshaped from the PEtab benchmark
collection (problems `Boehm_JProteomeRes2014` and `Fujita_SciSignal2010`,
<https://github.com/PEtab-dev/petab-benchmark-problems>, commit `4990095`;
BSD 3-Clause, copyright (c) 2020 Benchmarking-Initiative; full licence text in
`LICENSE-petab-benchmark.txt`). The `reference`
column of the first is the collection's own simulation of its best-known fit.
