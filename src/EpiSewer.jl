@doc raw"""
Estimate how fast a pathogen spreads from its concentration in wastewater.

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
using ComposableRecurrences: Convolution, Primary, Recurrence, TimeVarying,
    delay_lags, delay_masses
using ComposableTimeSeries: Changepoints, ETS, HSGP, RandomWalk, Spline,
    WhiteNoise, chain, changepoint_timing, simulate
using DataFrames: DataFrame
using Dates: Date, Day, dayofweek
using Distributions: Distributions, AbstractMvNormal, Beta, Dirichlet,
    Distribution, Gamma, GeneralizedPareto, NegativeBinomial, Normal, Uniform,
    UnivariateDistribution, cdf, logpdf, mean, median, product_distribution,
    quantile, std, truncated
using DocStringExtensions: @template, DOCSTRING, EXPORTS, IMPORTS, TYPEDEF,
    TYPEDFIELDS, TYPEDSIGNATURES
import DistributionsInference: default_loglik, estimated_rows, extra_logprior,
    parameter_rows, reconstruct_rows
using FillArrays: Fill
using KernelFunctions: Matern32Kernel
using LogExpFunctions: log1pexp, logistic, logit
using PolymeraseChainReaction: PolymeraseChainReaction, detection, digital_pcr,
    digital_pcr_cv, measured_concentration
using Random: AbstractRNG, default_rng
using ReparameterisedDistributions: reparameterise
using ReproductionNumber: GrowthRate, InfectionNoise, RenewalSeries,
    growth_rate
using Wastewater: calibrated_load, outlier_load, total_load

# Standard docstring templates (kit convention).
include("docstrings.jl")

export sewer_data, sewer_assumptions, sewer_model
public Part, Choice, Given, SewerModel, example_data, expected_series
public seeding_prior
public R_estimate_gp, R_estimate_ets, R_estimate_rw, R_estimate_splines
public R_estimate_smooth_derivative, R_estimate_piecewise
public R_estimate_changepoint_splines
public seeding_estimate_rw, seeding_estimate_constant, seeding_estimate_growth
public infection_noise_estimate, infection_noise_none
public load_per_case_calibrate, load_variation_estimate, load_variation_none
public outliers_estimate, outliers_none
public sample_effects_estimate_matrix, sample_effects_estimate_weekday
public sample_effects_none
public concentrations_observe, concentrations_observe_partitions
public noise_estimate, noise_estimate_constant_var, noise_estimate_dPCR
public noise_estimate_dPCR_params
public LOD_none, LOD_assume, LOD_estimate_dPCR
public cases_observe, cases_none
public forecast

include("data.jl")
include("rows.jl")
include("part.jl")
include("infections.jl")
include("shedding.jl")
include("sampling.jl")
include("measurements.jl")
include("cases.jl")
include("model.jl")
include("forecast.jl")

end
