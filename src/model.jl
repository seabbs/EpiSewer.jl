@doc raw"""
    sewer_data(concentration, flow; cases = nothing)

The samples and the flow of a series, and the reported cases if there are any.

# Arguments

- `concentration`: the measured concentration on every day, `missing` on days
  with no sample.
  Where samples were measured more than once, a matrix with a row for each day
  and a column for each replicate.
  Counts of positive partitions go here too.
- `flow`: the flow on every day, in the volume the concentration is given for.

# Keyword Arguments

- `cases`: the cases reported on every day, `missing` where there is no count.
  They end on the last day of the series and may start before its first.
  Pass [`cases_observe`](@ref EpiSewer.cases_observe) to [`sewer_model`](@ref)
  to fit them.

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
function sewer_data(concentration, flow; cases = nothing)
    size(concentration, 1) == length(flow) || throw(
        DimensionMismatch(
            "sewer_data needs the flow of every day, got $(length(flow)) " *
                "flows and $(size(concentration, 1)) days"
        )
    )
    all(x -> !ismissing(x) && x > 0 && isfinite(x), flow) || throw(
        ArgumentError("the flow must be known and above 0 on every day")
    )
    taken = findall(!ismissing, concentration)
    return (;
        flow = float.(collect(skipmissing(flow))),
        days = [first(Tuple(index)) for index in taken],
        samples = [concentration[index] for index in taken],
        _case_data(cases, length(flow))...,
    )
end

_case_data(::Nothing, days) = (;)
function _case_data(cases, days)
    length(cases) >= days || throw(
        DimensionMismatch(
            "cases need an entry for each of the $days days, `missing` " *
                "where there is no count, got $(length(cases))"
        )
    )
    counted = findall(!ismissing, cases)
    isempty(counted) && throw(ArgumentError("there is no count in cases"))
    counts = [cases[day] for day in counted]
    all(count -> count >= 0 && isinteger(count), counts) || throw(
        ArgumentError("cases must be whole numbers, 0 or more; round them")
    )
    return (;
        cases = Int.(counts), case_days = counted,
        case_series_days = length(cases),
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

It holds the `parts`, one for each step, their `priors`, `values` to start
from, and the `data`.

# Examples

```julia
model = sewer_model(data, assumptions)
model.priors.noise
```
"""
struct SewerModel{P <: NamedTuple, S <: NamedTuple, V <: NamedTuple, D}
    "The steps, each a [`Part`](@ref EpiSewer.Part)."
    parts::P
    "The priors, by step and parameter."
    priors::S
    "Values to start from, in the same shape."
    values::V
    "The delays, the flow and the sampled days."
    data::D
end

@doc raw"""
    sewer_model(data, assumptions; keywords...)

Build a wastewater model from the data, the assumptions and a choice for each
step.

The defaults are those of EpiSewer.

# Arguments

- `data`: from [`sewer_data`](@ref).
- `assumptions`: from [`sewer_assumptions`](@ref).

# Keyword Arguments

- `R`: the reproduction number.
- `seeding`: the infections before the renewal equation starts.
- `infection_noise`: how infections vary around the renewal equation.
- `load_variation`: how people differ in what they shed.
- `sample_effects`: what the day of a sample does to its concentration.
- `outliers`: extra loads that infections do not explain.
- `concentrations`: what the samples are.
- `noise`: the error of the laboratory.
- `LOD`: its limit of detection.
- `cases`: how infections are reported as cases, to fit them too.
- `horizon`: the most days that [`forecast`](@ref EpiSewer.forecast) can go
  past the last one.

# Examples

```julia
model = sewer_model(
    data, assumptions; R = EpiSewer.R_estimate_rw(),
    noise = EpiSewer.noise_estimate(cv = 0.3)
)
```
"""
function sewer_model(
        data, assumptions; R = R_estimate_gp(),
        seeding = seeding_estimate_rw(),
        infection_noise = infection_noise_estimate(),
        load_variation = load_variation_estimate(),
        sample_effects = sample_effects_none(), outliers = outliers_estimate(),
        concentrations = concentrations_observe(), noise = noise_estimate(),
        LOD = LOD_none(), cases = cases_none(), horizon = 0
    )
    isempty(data.samples) && throw(ArgumentError("there is no sample to fit"))
    horizon isa Integer && horizon >= 0 || throw(
        ArgumentError("horizon must be a whole number of days, 0 or more")
    )
    choices = (;
        R, seeding, infection_noise, load_variation, sample_effects, outliers,
        concentrations, noise, LOD, cases,
    )
    series = _series(data, assumptions, choices, horizon)
    parts = map(choice -> choice(series), choices)
    priors = map(part -> part.priors, parts)
    values = _start(priors)
    if parts.infection_noise(values.infection_noise) !== nothing
        infections = fill(exp(median(series.start)), series.total_days)
        priors = (; priors..., infections = Given(infections, (0.0, Inf)))
        values = (; values..., infections)
    end
    (; generation_dist, shedding_dist, incubation_dist, residence_dist) =
        assumptions
    lags(delay) = 0:(length(delay) - 1)
    delays = (;
        generation = generation_dist,
        incubation = Convolution(incubation_dist; lags = lags(incubation_dist)),
        shedding = Convolution(shedding_dist; lags = lags(shedding_dist)),
        residence = Convolution(residence_dist; lags = lags(residence_dist)),
        starts = length.((incubation_dist, shedding_dist, residence_dist)),
    )
    scale = (;
        load = assumptions.load_per_case ./ data.flow,
        extra = assumptions.load_per_case / median(data.flow),
    )
    return SewerModel(
        parts, priors, values,
        (;
            delays, scale, data.days, series.earlier, horizon,
            assumptions.load_per_case,
        )
    )
end

# The lengths and the data that a choice needs; see `Choice`.
function _series(data, assumptions, choices, horizon)
    (; generation_dist, shedding_dist, incubation_dist, residence_dist) =
        assumptions
    days, G = length(data.flow), length(generation_dist)
    S, L, D = length.((shedding_dist, incubation_dist, residence_dist)) .- 1
    # Infections run from the first day that can reach the first sample or case.
    earlier = max(0, _case_days_before(choices.cases, data) - S - D)
    total_days = days + S + L + D + earlier
    seeding_days = G
    if get(choices.seeding.settings, :extend, false)
        seeding_days += max(0, _first_detected(data) - 1 - G)
    end
    delay = zeros(S + L + D + 1)
    for i in 0:L, j in 0:S, k in 0:D
        delay[i + j + k + 1] += incubation_dist[i + 1] *
            shedding_dist[j + 1] * residence_dist[k + 1]
    end
    # EpiSewer sums with rounding error, so 90% itself counts as more.
    late(shares) = findfirst(>(0.9 - 1.0e-9), cumsum(shares) ./ sum(shares))
    total = get(choices.concentrations.settings, :total_partitions, nothing)
    _check_noise(choices.noise, choices.LOD, total)
    total === nothing || length(total) == length(data.samples) || throw(
        DimensionMismatch(
            "total_partitions needs one number for each of the " *
                "$(length(data.samples)) samples, got $(length(total))"
        )
    )
    return (;
        days, horizon, load_days = days + S + D, earlier, total_days,
        seeding_days,
        R_days = total_days - seeding_days, partial_days = late(delay) - 1,
        partial_generation = late(generation_dist),
        start = _start_prior(data, assumptions, choices, total), data,
        assumptions, total_partitions = total,
        sample = indexin(data.days, unique(data.days)),
    )
end

# Refuse the pairs of options in which one would be ignored.
function _check_noise(noise, LOD, total)
    params = noise.name === :noise_estimate_dPCR_params
    total === nothing ||
        (haskey(noise.settings, :volume_scaled) && !params) || throw(
        ArgumentError("partitions need `noise = noise_estimate_dPCR()`")
    )
    LOD.name === :LOD_assume && noise.name === :noise_estimate_dPCR && throw(
        ArgumentError(
            "noise_estimate_dPCR works out from the partitions how often " *
                "nothing is detected, so LOD_assume has no effect; use " *
                "`LOD = LOD_estimate_dPCR()`"
        )
    )
    plain = noise.name in (:noise_estimate, :noise_estimate_constant_var)
    LOD.name === :LOD_estimate_dPCR && plain && throw(
        ArgumentError(
            "LOD_estimate_dPCR needs the partitions, which $(noise.name) " *
                "does not have; use `noise = noise_estimate_dPCR_params()`, " *
                "or `LOD = LOD_assume(limit)`"
        )
    )
    return nothing
end

# The first sampled day from which three samples in a row are detected.
function _first_detected(data)
    days = sort(unique(data.days))
    found = [any(>(0), data.samples[data.days .== day]) for day in days]
    run = findfirst(i -> all(found[i:(i + 2)]), 1:(length(days) - 2))
    return run === nothing ? 1 : days[run]
end

function _start_prior(data, assumptions, choices, total)
    samples = data.samples
    if total !== nothing
        volume = choices.noise.settings.volume_scaled
        volume = volume isa Distribution ? median(volume) : volume
        samples = -log1p.(-samples ./ total) ./ volume
    end
    concentration = Vector{Union{Missing, Float64}}(missing, length(data.flow))
    for day in unique(data.days)
        concentration[day] = mean(samples[data.days .== day])
    end
    (; composite_window) = choices.concentrations.settings
    return seeding_prior(
        concentration, data.flow, assumptions.load_per_case; composite_window
    )
end

function Base.show(io::IO, model::SewerModel)
    print(io, "SewerModel with ", join(keys(model.parts), ", "))
    return nothing
end

@doc raw"""
    expected_series(model, values = model.values)

What the model expects on each day: the reproduction number `R`, the
infections, the load in people, the concentration, and the `cases` when it has
them.

All end on the last day.
The first three start before the first sample, as infections then still reach
the sewer.

With `infection_noise_estimate`, the default, infections are parameters.
Before a fit they start at the same number on every day, whatever `R` and the
seeding are, so the load and the concentration do not follow `R` either.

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
    (; parts) = model
    (; delays, scale, earlier) = model.data
    R = parts.R(values.R)
    seeds = parts.seeding(values.seeding, R)
    noise = parts.infection_noise(values.infection_noise)
    infections = _infections(noise, values, delays, R, seeds)
    incubation, shedding, residence = delays.starts
    ill = delays.incubation(infections; start = incubation)
    load = parts.load_variation(values.load_variation, _late(ill, earlier))
    sewer = delays.residence(
        delays.shedding(load; start = shedding); start = residence
    )
    effects = parts.sample_effects(values.sample_effects)
    extra = parts.outliers(values.outliers)
    concentration = scale.load .* sewer .* effects .+ scale.extra .* extra
    cases = parts.cases(values.cases, ill)
    series = (; R, seeds, infections, load, concentration)
    return cases === nothing ? series : (; series..., cases)
end

# Without the days that only the cases need.
_late(ill, earlier) = earlier == 0 ? ill : ill[(earlier + 1):end]

# With noise the infections are parameters, and without it they follow.
_infections(noise, values, delays, R, seeds) = values.infections
function _infections(::Nothing, values, delays, R, seeds)
    return [seeds; Recurrence(delays.generation)(R; history = seeds)]
end

# How DistributionsInference scores a model, from its values and the samples.
default_loglik(model::SewerModel) = LogLikelihood(model)

struct LogLikelihood{M <: SewerModel} <: Function
    model::M
end
function (l::LogLikelihood)(values, observed)
    (; parts, data) = l.model
    expected = expected_series(l.model, values)
    mixed = parts.concentrations(values.concentrations, expected.concentration)
    measured = parts.noise(values.noise, mixed[data.days])
    LOD = parts.LOD(values.LOD, measured)
    return _score(measured, LOD, _samples(observed)) +
        _score_cases(get(expected, :cases, nothing), values.cases, observed)
end
_samples(samples) = samples
_samples(data::NamedTuple) = data.samples

# The infections given the reproduction number and the first days.
_infection_logpdf(::Nothing, model, values) = false
function _infection_logpdf(noise, model, values)
    (; generation) = model.data.delays
    (; infections) = values
    R = model.parts.R(values.R)
    seeds = model.parts.seeding(values.seeding, R)
    history = infections[1:length(seeds)]
    rest = infections[(length(seeds) + 1):end]
    series = RenewalSeries(generation, R; history, noise)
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
    noise = model.parts.infection_noise(values.infection_noise)
    return _extra(model.parts, chosen) +
        _infection_logpdf(noise, model, values)
end
