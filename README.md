# PDMPSamplersR

**PDMPSamplersR** is an R interface to the [PDMPSamplers.jl](https://github.com/vandenman/PDMPSamplers.jl) Julia package, enabling Bayesian inference using Piecewise Deterministic Markov Processes (PDMPs) from within R.

## Status

:warning: **This package is under active development. Expect breaking changes and limited support.**

## Installation

`PDMPSamplersR` is only available from GitHub (for now).
You can install it using:

```r
remotes::install_github("vandenman/PDMPSamplersR")
# or if you use renv:
# renv::install("vandenman/PDMPSamplersR")
```

## Usage

After installation, use the [shared documentation](https://vandenman.github.io/PDMPSamplers.jl/dev/r)
for setup, sampling, and results. Its [worked examples](https://vandenman.github.io/PDMPSamplers.jl/dev/examples/stan-workflows)
show the same workflows in R and Julia. The [R function reference](https://vandenman.github.io/PDMPSamplers.jl/dev/r/reference)
contains the help pages, also available locally with
`?PDMPSamplersR::pdmp_model` and `?PDMPSamplersR::pdmp_sample`.

## References

- [PDMPSamplers.jl GitHub Repository](https://github.com/vandenman/PDMPSamplers.jl)

