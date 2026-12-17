# Load a QSP model from SBML or from r2sbml-generated code

Reads a model into a `qsp_model` object that
[`qsp_simulate()`](https://sn248.github.io/qspfit/reference/qsp_simulate.md)
and [`qsp_fit()`](https://sn248.github.io/qspfit/reference/qsp_fit.md)
can use. An SBML file (`.xml` or `.sbml`) is converted to 'deSolve' code
with
[`r2sbml::convertReactions()`](https://sn248.github.io/r2sbml/reference/convertReactions.html)
first; an `.R` file is taken to be code that
`convertReactions(format = "R")` already wrote.

## Usage

``` r
qsp_model(file, keep_code = FALSE)
```

## Arguments

- file:

  Path to an SBML file or to an r2sbml-generated `.R` file.

- keep_code:

  If `TRUE`, keep the generated code in the returned object (element
  `code`), for inspection.

## Value

An object of class `qsp_model`: a list with the state vector `init`, the
parameter vector `parameters`, the `constants`, the names of the extra
`outputs` (assignment-rule variables), whether the model is a `dae`, and
the functions needed to simulate it.

## Details

The generated code is evaluated in an environment of its own, isolated
from the global environment, and its
[`library()`](https://rdrr.io/r/base/library.html) calls are skipped. It
must define `massBalances`, and normally defines `InitialAmounts` (the
state vector) and `parameters`. Every other numeric scalar it defines,
such as a compartment volume, is kept as a constant that `massBalances`
reads from that environment.

Models with algebraic rules are written by r2sbml as a residual function
for [`deSolve::daspk()`](https://rdrr.io/pkg/deSolve/man/daspk.html);
these are detected and simulated as DAEs. On every simulation `daspk`
solves for the states fixed by algebraic rules and for the initial
derivatives (`estini = 1`), so the initial values stay consistent when
parameters or initial conditions change.

## Examples

``` r
sbml <- system.file("examples", "sbmlsimple.xml", package = "r2sbml")
model <- qsp_model(sbml)
model
#> $file
#> [1] "/home/runner/work/_temp/Library/r2sbml/examples/sbmlsimple.xml"
#> 
#> $init
#>     E     S     P    ES 
#> 5e-07 1e-06 0e+00 0e+00 
#> 
#> $parameters
#>  veq_koff   veq_kon vcat_kcat 
#>     2e-01     1e+06     1e-01 
#> 
#> $constants
#>  comp 
#> 1e-14 
#> 
#> $dae
#> [1] FALSE
#> 
#> $rhs
#> function (time, states, params) 
#> {
#>     E = states[["E"]]
#>     S = states[["S"]]
#>     P = states[["P"]]
#>     ES = states[["ES"]]
#>     veq_koff = params[["veq_koff"]]
#>     veq_kon = params[["veq_kon"]]
#>     vcat_kcat = params[["vcat_kcat"]]
#>     dE_dt = -1 * (comp * (veq_kon * E * S - veq_koff * ES)/comp) + 
#>         comp * vcat_kcat * ES/comp
#>     dS_dt = -1 * (comp * (veq_kon * E * S - veq_koff * ES)/comp)
#>     dP_dt = comp * vcat_kcat * ES/comp
#>     dES_dt = comp * (veq_kon * E * S - veq_koff * ES)/comp + 
#>         -1 * (comp * vcat_kcat * ES/comp)
#>     MassBalances <- c(dE_dt, dS_dt, dP_dt, dES_dt)
#>     return(list(MassBalances))
#> }
#> <environment: 0x60c0de7210c0>
#> 
#> $dy_expr
#> NULL
#> 
#> $env
#> <environment: 0x60c0de7210c0>
#> 
#> $outputs
#> character(0)
#> 
#> $code
#> NULL
#> 
#> attr(,"class")
#> [1] "qsp_model"
```
