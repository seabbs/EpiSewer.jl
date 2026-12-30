# --- What a forecast needs ----------------------------------------------------
#
# These know nothing of `sewer_model` or its options, which only call them.

# Shrink the change on day `i` of a path that goes on from `start` to
# `damping^i` of itself, so that it levels off.
_dampen(path, start, damping) = start .+
    cumsum(damping .^ eachindex(path) .* diff([start; path]))

# Infections on the days of `R`, which follow those in `history`.
_infections_ahead(rng, generation, R, history, noise) =
    rand(rng, RenewalSeries(generation, R; history, noise))
_infections_ahead(rng, generation, R, history, ::Nothing) =
    Recurrence(generation)(R; history)

# --- The forecast ------------------------------------------------------------

@doc raw"""
    forecast([rng], model, values, flow; damping = 0.95)

Draw what may happen after the last day of the data: the reproduction number
`R`, the infections, the load in people and the concentration, on each day of
`flow`.

It goes on from one set of values, so call it with each draw of a fit.
The concentration is the one expected in the sewer, before the error of the
laboratory and without outliers.
Reported cases are not forecast.

How `R` goes on depends on its option, as in EpiSewer:

- `R_estimate_gp` and `R_estimate_splines` follow their own path.
- `R_estimate_ets` and `R_estimate_rw` take new random steps.
- `R_estimate_changepoint_splines` keeps its last trend.
- `R_estimate_piecewise` and `R_estimate_smooth_derivative` keep the last value.

# Arguments

- `rng`: the random number generator, the default one if left out.
- `model`: from [`sewer_model`](@ref), with a `horizon` of at least the days to
  forecast.
- `values`: a value for each parameter, such as one draw of a fit from
  `from_inference`.
- `flow`: the flow on each day to forecast, in the unit of the data.

# Keyword Arguments

- `damping`: how much of the change in `R` is left on each day ahead: the change
  on day `i` is multiplied by `damping^i`.
  At 1 nothing is damped, and at 0 `R` keeps its last value.

# Examples

```jldoctest
julia> using EpiSewer

julia> data = sewer_data(fill(300.0, 30), fill(1.0e11, 30));

julia> assumptions = sewer_assumptions(;
           generation_dist = [0.2, 0.5, 0.3], shedding_dist = [0.5, 0.5],
           incubation_dist = [1.0], load_per_case = 1.0e11
       );

julia> model = sewer_model(data, assumptions; horizon = 7);

julia> ahead = EpiSewer.forecast(model, model.values, fill(1.0e11, 7));

julia> length(ahead.concentration)
7
```
"""
forecast(model::SewerModel, values, flow; damping = 0.95) =
    forecast(default_rng(), model, values, flow; damping)
function forecast(
        rng::AbstractRNG, model::SewerModel, values, flow; damping = 0.95
    )
    (; parts) = model
    (; delays, horizon, load_per_case) = model.data
    n = length(flow)
    n >= 1 || throw(ArgumentError("flow has no day to forecast"))
    n <= horizon || throw(
        ArgumentError(
            "the model has a horizon of $horizon days and `flow` has $n; " *
                "build it with `sewer_model(data, assumptions; horizon = $n)`"
        )
    )
    all(>(0), flow) ||
        throw(ArgumentError("the flow must be above 0 on every day"))
    0 <= damping <= 1 ||
        throw(ArgumentError("damping must be from 0 to 1, got $damping"))
    past = expected_series(model, values)
    path = parts.R.ahead(rng, values.R, past.R, n)
    R = _dampen(path, last(past.R), damping)
    noise = parts.infection_noise(values.infection_noise)
    infections = _infections_ahead(
        rng, delays.generation, R, past.infections, noise
    )
    incubation, shedding, residence = delays.starts
    ill = delays.incubation([past.infections; infections]; start = incubation)
    load = parts.load_variation.ahead(
        rng, values.load_variation, last(ill, n)
    )
    shed = delays.shedding([past.load; load]; start = shedding)
    sewer = last(delays.residence(shed; start = residence), n)
    effects = parts.sample_effects.ahead(values.sample_effects, n)
    concentration = load_per_case ./ flow .* sewer .* effects
    return (; R, infections, load, concentration)
end
