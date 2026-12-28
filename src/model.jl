@doc raw"""
    sewer_data(concentration, flow)

The samples and the flow of a series.

# Arguments

- `concentration`: the measured concentration on every day, `missing` on days
  with no sample.
- `flow`: the flow on every day, in the volume the concentration is given for.

# Examples

```jldoctest
julia> using EpiSewer

julia> data = EpiSewer.sewer_data([310.0, missing, 420.0], fill(1.5e11, 3));

julia> data.days
2-element Vector{Int64}:
 1
 3
```
"""
function sewer_data(concentration, flow)
    length(concentration) == length(flow) || throw(
        DimensionMismatch(
            "sewer_data needs the flow of every day, got $(length(flow)) " *
                "flows and $(length(concentration)) days"
        )
    )
    all(x -> !ismissing(x) && x > 0 && isfinite(x), flow) || throw(
        ArgumentError("the flow must be known and above 0 on every day")
    )
    days = findall(!ismissing, concentration)
    return (;
        concentration, flow = float.(collect(skipmissing(flow))), days,
        samples = float.(collect(skipmissing(concentration))),
    )
end

@doc raw"""
    sewer_assumptions(; keywords...)

What has to be assumed, as the samples cannot say it.

You supply all of these, for example from published studies.
Nothing here estimates how a person sheds.

Give each delay as one probability for each day, or as a distribution in days.
A distribution is turned into days by double interval censoring, which needs
CensoredDistributions loaded, and the last 0.1% is left out.
EpiSewer does this for the generation time, but takes plain differences for
shedding and incubation, as if everyone were infected at midnight; to match it
exactly, give the daily probabilities it uses.

# Keyword Arguments

- `generation_dist`: the probability of each generation time, from 1 day on.
- `shedding_dist`: the share of a person's load shed on each day, from day 0
  on.
- `incubation_dist`: the probability of each delay from infection to the day
  `shedding_dist` counts from, from 0 days on; `[1.0]` when it counts from
  infection.
- `load_per_case`: the load that an average person sheds in total, such as
  [`load_per_case_calibrate`](@ref EpiSewer.load_per_case_calibrate) gives.
- `residence_dist`: the probability of each number of days in the sewer, from
  0 on; `[1.0]` by default, for the same day.

# Examples

```jldoctest
julia> using EpiSewer

julia> assumptions = sewer_assumptions(;
           generation_dist = [0.2, 0.5, 0.3], shedding_dist = [0.3, 0.4, 0.3],
           incubation_dist = [1.0], load_per_case = 1.0e11
       );

julia> assumptions.residence_dist
1-element Vector{Float64}:
 1.0
```
"""
function sewer_assumptions(;
        generation_dist, shedding_dist, incubation_dist, load_per_case,
        residence_dist = [1.0]
    )
    delays = (;
        generation_dist = _after_day_0(generation_dist),
        shedding_dist = _daily(shedding_dist),
        incubation_dist = _daily(incubation_dist),
        residence_dist = _daily(residence_dist),
    )
    for (name, delay) in pairs(delays)
        all(>=(0), delay) && isapprox(sum(delay), 1; atol = 1.0e-2) || throw(
            ArgumentError(
                "$name must hold one probability for each day, 0 or more " *
                    "and adding up to 1"
            )
        )
    end
    load_per_case > 0 && isfinite(load_per_case) || throw(
        ArgumentError(
            "load_per_case is the load of one person and must be above 0"
        )
    )
    return (; delays..., load_per_case = float(load_per_case))
end

_daily(delay::AbstractVector) = delay
function _daily(delay::Distribution)
    masses = delay_masses(delay, delay_lags(delay))
    return masses ./ sum(masses)
end
# Nobody infects others on day 0, as in EpiSewer.
_after_day_0(delay::AbstractVector) = delay
function _after_day_0(delay::Distribution)
    masses = _daily(delay)[2:end]
    return masses ./ sum(masses)
end

@doc raw"""
A wastewater model: the choices, the data they need, and a value for each
parameter.

[`sewer_model`](@ref) builds one.
It is an ordinary object, with no probabilistic programming in it.
DistributionsInference fits it, with `to_logdensity`, `to_wren` or
`to_turing`, and gives back the values, which
[`expected_series`](@ref EpiSewer.expected_series) takes.

It holds the `parts`, one for each choice, their `priors`, `values` to start
from, the `infection_noise`, and the `data`.

# Examples

```julia
model = sewer_model(data, assumptions)
model.priors.noise
```
"""
struct SewerModel{P <: NamedTuple, S <: NamedTuple, V <: NamedTuple, N, D}
    "The choices, each a [`Part`](@ref EpiSewer.Part)."
    parts::P
    "The priors, by choice and parameter."
    priors::S
    "Values to start from, in the same shape."
    values::V
    "The law of a day's infections, or `nothing`."
    infection_noise::N
    "The delays, the flow and the sampled days."
    data::D
end

@doc raw"""
    sewer_model(data, assumptions; keywords...)

Build a wastewater model from the data, the assumptions and a choice for each
step.

The defaults are those of EpiSewer.
A choice that needs the length of the series is a function of it, so pass the
option itself, or a function to change its settings:

```julia
sewer_model(data, assumptions; R = days -> R_estimate_gp(days; intercept = 0.9))
```

# Arguments

- `data`: from [`sewer_data`](@ref).
- `assumptions`: from [`sewer_assumptions`](@ref).

# Keyword Arguments

- `R`: the reproduction number.
- `seeding`: the infections before the renewal equation starts.
- `infection_noise`: how infections vary around the renewal equation.
- `load_variation`: how people differ in what they shed.
- `outliers`: extra loads that infections do not explain.
- `noise`: the error of the laboratory.

# Examples

```julia
model = sewer_model(data, assumptions)
part = to_wren(model, data.samples; loglik = EpiSewer.loglik(model))
```
"""
function sewer_model(
        data, assumptions; R = R_estimate_gp, seeding = seeding_estimate_rw,
        infection_noise = infection_noise_estimate(),
        load_variation = load_variation_estimate,
        outliers = outliers_estimate, noise = noise_estimate()
    )
    (; generation_dist, shedding_dist, incubation_dist, residence_dist) =
        assumptions
    T, G = length(data.flow), length(generation_dist)
    S, L, D = length.((shedding_dist, incubation_dist, residence_dist)) .- 1
    # Infections run from the first day that can reach the first sample.
    n = T + S + L + D
    first_prior = seeding_prior(
        data.concentration, data.flow, assumptions.load_per_case
    )
    parts = (;
        R = R(n - G), seeding = seeding(G, first_prior),
        load_variation = load_variation(n - L), outliers = outliers(T), noise,
    )
    priors = map(part -> part.priors, parts)
    values = _start(priors)
    if infection_noise !== nothing
        start = fill(exp(first_prior.μ), n)
        priors = (; priors..., infections = Given(start, (0.0, Inf)))
        values = (; values..., infections = start)
    end
    delays = (;
        generation = generation_dist,
        incubation = Convolution(incubation_dist; lags = 0:L),
        shedding = Convolution(shedding_dist; lags = 0:S),
        residence = Convolution(residence_dist; lags = 0:D), G, L, S, D,
    )
    scale = (;
        load = assumptions.load_per_case ./ data.flow,
        extra = assumptions.load_per_case / median(data.flow),
    )
    return SewerModel(
        parts, priors, values, infection_noise,
        (; delays, scale, data.days)
    )
end

function Base.show(io::IO, model::SewerModel)
    print(io, "SewerModel with ", join(keys(model.parts), ", "))
    return nothing
end

@doc raw"""
    expected_series(model, values = model.values)

What the model expects on each day: the reproduction number `R`, the
infections, the load in people, and the concentration.

The first three start before the first sample, as infections then still reach
the sewer.

# Arguments

- `model`: from [`sewer_model`](@ref).
- `values`: a value for each parameter, such as one draw of a fit from
  `from_inference`.

# Examples

```julia
series = EpiSewer.expected_series(model)
series.R
```
"""
function expected_series(model::SewerModel, values = model.values)
    (; parts, infection_noise) = model
    (; delays, scale) = model.data
    R = parts.R(values.R)
    seeds = parts.seeding(values.seeding, R)
    infections = _infections(infection_noise, values, delays, R, seeds)
    (; L, S, D) = delays
    shedding = delays.incubation(infections; start = L + 1)
    load = parts.load_variation(values.load_variation, shedding)
    sewer = delays.residence(
        delays.shedding(load; start = S + 1); start = D + 1
    )
    extra = parts.outliers(values.outliers)
    concentration = scale.load .* sewer .+ scale.extra .* extra
    return (; R, seeds, infections, load, concentration)
end

# With noise the infections are parameters, and without it they follow.
_infections(noise, values, delays, R, seeds) = values.infections
function _infections(::Nothing, values, delays, R, seeds)
    return [seeds; Recurrence(delays.generation)(R; history = seeds)]
end

@doc raw"""
    loglik(model)

The log likelihood of a model, as a function of the parameter values and the
samples.

# Arguments

- `model`: from [`sewer_model`](@ref).

# Examples

```julia
problem = to_logdensity(model, data.samples; loglik = EpiSewer.loglik(model))
```
"""
loglik(model::SewerModel) = LogLikelihood(model)

struct LogLikelihood{M <: SewerModel} <: Function
    model::M
end
function (l::LogLikelihood)(values, samples)
    (; concentration) = expected_series(l.model, values)
    laws = l.model.parts.noise(values.noise, concentration[l.model.data.days])
    return sum(logpdf.(laws, samples))
end

# The infections given the reproduction number and the first days.
_infection_logpdf(::Nothing, model, values) = false
function _infection_logpdf(noise, model, values)
    (; delays) = model.data
    (; infections) = values
    R = model.parts.R(values.R)
    seeds = model.parts.seeding(values.seeding, R)
    history = infections[1:delays.G]
    rest = infections[(delays.G + 1):end]
    series = RenewalSeries(delays.generation, R; history, noise)
    return sum(logpdf.(noise.(seeds), history)) + logpdf(series, rest)
end

# --- DistributionsInference --------------------------------------------------

parameter_rows(model::SewerModel) =
    _rows!(NamedTuple[], "", model.priors, model.values)
estimated_rows(model::SewerModel) = parameter_rows(model)

# The values alone, as a model rebuilt at every step would hold constant arrays
# beside estimated numbers, which Enzyme refuses.
reconstruct_rows(model::SewerModel, x::AbstractVector) =
    first(_take(model.priors, model.values, x, 1))

function extra_logprior(model::SewerModel, values::NamedTuple, x, state)
    chosen = NamedTuple{keys(model.parts)}(values)
    return _extra(model.parts, chosen) +
        _infection_logpdf(model.infection_noise, model, values)
end
