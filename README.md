# EpiSewer <picture><source media="(prefers-color-scheme: dark)" srcset="docs/src/assets/logo-dark.svg"><img src="docs/src/assets/logo.svg" width="150" alt="EpiSewer logo" align="right"></picture>

<!-- badges:start -->
| **Documentation** | **Build Status** | **Code Quality** | **License & DOI** | **Downloads** |
|:-----------------:|:----------------:|:----------------:|:-----------------:|:-------------:|
| [![Stable](https://img.shields.io/badge/docs-stable-blue.svg)](https://samabbott.co.uk/EpiSewer.jl/stable/) [![Dev](https://img.shields.io/badge/docs-dev-blue.svg)](https://samabbott.co.uk/EpiSewer.jl/dev/) | [![Test](https://github.com/seabbs/EpiSewer.jl/actions/workflows/test.yaml/badge.svg?branch=main)](https://github.com/seabbs/EpiSewer.jl/actions/workflows/test.yaml) [![codecov](https://codecov.io/gh/seabbs/EpiSewer.jl/graph/badge.svg)](https://codecov.io/gh/seabbs/EpiSewer.jl) [![AD](https://github.com/seabbs/EpiSewer.jl/actions/workflows/ad.yaml/badge.svg?branch=main)](https://github.com/seabbs/EpiSewer.jl/actions/workflows/ad.yaml) | [![code style: runic](https://img.shields.io/badge/code_style-%E1%9A%B1%E1%9A%A2%E1%9A%BE%E1%9B%81%E1%9A%B2-black)](https://github.com/fredrikekre/Runic.jl) [![Aqua QA](https://raw.githubusercontent.com/JuliaTesting/Aqua.jl/master/badge.svg)](https://github.com/JuliaTesting/Aqua.jl) [![JET](https://img.shields.io/badge/%E2%9C%88%EF%B8%8F%20tested%20with%20-%20JET.jl%20-%20red)](https://github.com/aviatesk/JET.jl) | [![License: MIT](https://img.shields.io/badge/License-MIT-yellow.svg)](https://opensource.org/licenses/MIT) | [![Downloads](https://img.shields.io/badge/dynamic/json?url=http%3A%2F%2Fjuliapkgstats.com%2Fapi%2Fv1%2Ftotal_downloads%2FEpiSewer&query=total_requests&label=Downloads)](https://juliapkgstats.com/pkg/EpiSewer) [![Downloads](https://img.shields.io/badge/dynamic/json?url=http%3A%2F%2Fjuliapkgstats.com%2Fapi%2Fv1%2Fmonthly_downloads%2FEpiSewer&query=total_requests&suffix=%2Fmonth&label=Downloads)](https://juliapkgstats.com/pkg/EpiSewer) |

| ForwardDiff | ReverseDiff (tape) | ReverseDiff (compiled) | Enzyme forward | Enzyme reverse | Mooncake reverse | Mooncake forward |
|:---:|:---:|:---:|:---:|:---:|:---:|:---:|
| [![cov ForwardDiff](https://codecov.io/gh/seabbs/EpiSewer.jl/graph/badge.svg?flag=ad-forwarddiff)](https://app.codecov.io/gh/seabbs/EpiSewer.jl?flags%5B0%5D=ad-forwarddiff) | [![cov ReverseDiff](https://codecov.io/gh/seabbs/EpiSewer.jl/graph/badge.svg?flag=ad-reversediff)](https://app.codecov.io/gh/seabbs/EpiSewer.jl?flags%5B0%5D=ad-reversediff) | [![cov ReverseDiff compiled](https://codecov.io/gh/seabbs/EpiSewer.jl/graph/badge.svg?flag=ad-reversediff-compiled)](https://app.codecov.io/gh/seabbs/EpiSewer.jl?flags%5B0%5D=ad-reversediff-compiled) | [![cov Enzyme forward](https://codecov.io/gh/seabbs/EpiSewer.jl/graph/badge.svg?flag=ad-enzyme-forward)](https://app.codecov.io/gh/seabbs/EpiSewer.jl?flags%5B0%5D=ad-enzyme-forward) | [![cov Enzyme reverse](https://codecov.io/gh/seabbs/EpiSewer.jl/graph/badge.svg?flag=ad-enzyme-reverse)](https://app.codecov.io/gh/seabbs/EpiSewer.jl?flags%5B0%5D=ad-enzyme-reverse) | [![cov Mooncake reverse](https://codecov.io/gh/seabbs/EpiSewer.jl/graph/badge.svg?flag=ad-mooncake-reverse)](https://app.codecov.io/gh/seabbs/EpiSewer.jl?flags%5B0%5D=ad-mooncake-reverse) | [![cov Mooncake forward](https://codecov.io/gh/seabbs/EpiSewer.jl/graph/badge.svg?flag=ad-mooncake-forward)](https://app.codecov.io/gh/seabbs/EpiSewer.jl?flags%5B0%5D=ad-mooncake-forward) |
<!-- badges:end -->

Estimate how fast a pathogen spreads from its concentration in wastewater.

## Why EpiSewer?

- Follow transmission without depending on who comes forward for a test, so the estimate goes on when testing falls away.
- Change one step of the model by passing another option, and leave the rest as it is.
- Look at what a model expects before fitting it, as it is an ordinary Julia object.
- Fit the same model with Wren, Turing or an optimiser.
- Use the samples you have: days with none, and samples in which nothing was detected, need no filling in.

### Derived from EpiSewer

This package follows the [EpiSewer](https://github.com/adrian-lison/EpiSewer) R package by Adrian Lison and colleagues, with its options, names and defaults.
The model is described in:

> Lison et al. (2026), Real-Time Estimation of Pathogen Transmission Dynamics from Wastewater, *Nature Communications*, [doi:10.1038/s41467-026-75380-3](https://doi.org/10.1038/s41467-026-75380-3)

The tests compare the log density with that of EpiSewer's own Stan model.

You supply how people shed, as a distribution or as daily shares.
Unlike EpiSewer, this package does not estimate it.

## Installation

With Julia 1.13 or later:

```julia
using Pkg
Pkg.add(url = "https://github.com/seabbs/EpiSewer.jl")
```

With Julia 1.12, clone the repository:

```sh
git clone https://github.com/seabbs/EpiSewer.jl
```

Then, from the folder that holds the clone, instantiate its environment:

```julia
using Pkg
Pkg.activate("EpiSewer.jl")
Pkg.instantiate()
```

## Getting started

### Data

A model needs the concentration on each day, `missing` where there was no sample, and the flow on every day.
The example data are daily SARS-CoV-2 (N1 gene) concentrations in gene copies per mL and flows in mL per day at the Zurich treatment plant, provided by EAWAG to the public domain.
Here only the samples from Mondays and Thursdays are used.

```julia
using EpiSewer, CensoredDistributions, Distributions
using Dates: dayabbr

zurich = EpiSewer.example_data()
(; date, concentration) = zurich.measurements
sampled = dayabbr.(date) .∈ Ref(("Mon", "Thu"))
data = sewer_data(ifelse.(sampled, concentration, missing), zurich.flows.flow)
length(data.samples)
```

### Assumptions

The samples cannot say how long people take to infect others, how they shed, or how much one person sheds in total.
You supply these, usually from the literature.
The values here are those of EpiSewer's own example.

```julia
assumptions = sewer_assumptions(;
    generation_dist = Gamma(0.694, 2.88) + 1,
    shedding_dist = Gamma(0.929639, 7.241397),
    incubation_dist = Gamma(8.5, 0.4),
    load_per_case = 1.1e11
)
```

Shedding is counted from symptoms here, so `incubation_dist` is the time from infection to symptoms.

### Model

```julia
model = sewer_model(data, assumptions)
```

Each step has an option with the name it has in EpiSewer, and the defaults are the same.
To change one, pass another, as in `sewer_model(data, assumptions; R = EpiSewer.R_estimate_rw())`.

### Fit

DistributionsInference turns the model into one that [Wren](https://github.com/JuliaBayes/Wren.jl) can sample:

```julia
using DistributionsInference: from_inference, to_wren
using Wren, StableRNGs
using Enzyme: Enzyme

posterior = to_wren(model, data.samples)
adtype = AutoEnzyme(; mode = Enzyme.Reverse)
chain = Wren.nuts(
    StableRNG(1), posterior, 250, 1; adtype, initial_stepsize = 0.01,
    reduce_copies = false, progress = false
)
draws = from_inference(model, chain; each = true)
R = [EpiSewer.expected_series(model, draw).R for draw in draws]
```

Each draw gives a series of the reproduction number, and the band holds 90% of them:

```julia
using AlgebraOfGraphics, CairoMakie, Statistics

shown = eachindex(date)
at(p) = [quantile([r[end - length(date) + t] for r in R], p) for t in shown]
band = (; day = date, low = at(0.05), high = at(0.95))
draw(
    AlgebraOfGraphics.data(band) * visual(Band, alpha = 0.4) *
        mapping(:day, :low, :high) + mapping([1]) * visual(HLines);
    axis = (xlabel = "Date", ylabel = "Reproduction number")
)
```

## Related packages

- [Wastewater.jl](https://github.com/EpiAware/Wastewater.jl): the load of one person, its variation and outliers.
- [PolymeraseChainReaction.jl](https://github.com/EpiAware/PolymeraseChainReaction.jl): the error of the laboratory and its limit of detection.
- [ReproductionNumber.jl](https://github.com/EpiAware/ReproductionNumber.jl): infections around the renewal equation.
- [ComposableTimeSeries.jl](https://github.com/EpiAware/ComposableTimeSeries.jl): how the reproduction number changes.
- [DistributionsInference.jl](https://github.com/EpiAware/DistributionsInference.jl): fitting with Wren, Turing or an optimiser.

## Where to learn more

- [GitHub Repository](https://github.com/seabbs/EpiSewer.jl)
- [Documentation](https://samabbott.co.uk/EpiSewer.jl/stable/)

<!-- standard-sections:start -->
<!-- MANAGED by EpiAwarePackageTools.scaffold — do not edit between the
     markers. These standard sections are re-rendered on every update;
     edit the package-owned sections outside them, or CITATION.cff. -->

## Contributing

We welcome contributions and new contributors!
Please open an issue or pull request on [GitHub](https://github.com/seabbs/EpiSewer.jl).
This package follows [ColPrac](https://github.com/SciML/ColPrac) and is formatted with [Runic](https://github.com/fredrikekre/Runic.jl).

## How to cite

If you use EpiSewer in your work, please cite it.
Citation metadata lives in `CITATION.cff` in the repository root, which GitHub renders as a "Cite this repository" button on the [repository page](https://github.com/seabbs/EpiSewer.jl).

## Code of conduct

Please note that the EpiSewer project is released with a [Contributor Code of Conduct](https://github.com/EpiAware/.github/blob/main/CODE_OF_CONDUCT.md).
By contributing, you agree to abide by its terms.
<!-- standard-sections:end -->
