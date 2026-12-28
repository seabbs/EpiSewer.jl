@doc raw"""
Estimate transmission from pathogen concentrations in wastewater.

A Julia version of the [EpiSewer](https://github.com/adrian-lison/EpiSewer) R
package by Adrian Lison and colleagues (Lison et al., 2026,
[doi:10.1038/s41467-026-75380-3](https://doi.org/10.1038/s41467-026-75380-3)),
built from EpiAware packages.
[`sewer_model`](@ref) is where to start.

# Examples

```julia
using EpiSewer
data = sewer_data(concentration, flow)
assumptions = sewer_assumptions(;
    generation_dist, shedding_dist, incubation_dist, load_per_case
)
model = sewer_model(data, assumptions)
```
"""
module EpiSewer

using CSV: CSV
using ComposableRecurrences: Convolution, Recurrence, delay_lags, delay_masses
using ComposableTimeSeries: HSGP, simulate
using DataFrames: DataFrame
using Dates: Date
using Distributions: Distributions, AbstractMvNormal, Distribution, Normal,
    UnivariateDistribution, logpdf, mean, median, product_distribution, std,
    truncated
using DocStringExtensions: @template, DOCSTRING, EXPORTS, IMPORTS, TYPEDEF,
    TYPEDFIELDS, TYPEDSIGNATURES
import DistributionsInference: estimated_rows, extra_logprior, parameter_rows,
    reconstruct_rows
using FillArrays: Fill
using KernelFunctions: Matern32Kernel
using LogExpFunctions: log1pexp
using PolymeraseChainReaction: detection, measured_concentration
using ReproductionNumber: InfectionNoise, RenewalSeries
using Wastewater: calibrated_load, outlier_load, total_load

# Standard docstring templates (kit convention).
include("docstrings.jl")

export sewer_data, sewer_assumptions, sewer_model
public Part, Given, SewerModel, example_data, expected_series, loglik
public seeding_prior
public R_estimate_gp
public seeding_estimate_rw
public infection_noise_estimate, infection_noise_none
public load_per_case_calibrate, load_variation_estimate, load_variation_none
public outliers_estimate, outliers_none
public noise_estimate, LOD_none, LOD_assume

include("data.jl")
include("part.jl")
include("infections.jl")
include("shedding.jl")
include("sampling.jl")
include("measurements.jl")
include("model.jl")

end
