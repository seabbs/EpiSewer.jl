_positive(mean, sd) = truncated(Normal(mean, sd); lower = 0)
# EpiSewer's Lomax prior, which is mostly near 0 and now and then large.
_lomax(shape, scale) = GeneralizedPareto(0, scale / shape, 1 / shape)
_each(prior::Distribution, n) = product_distribution(Fill(prior, n))
_each(value, n) = fill(value, n)
_normals(n) = _each(Normal(), n)

# EpiSewer's link for the reproduction number: above 0, and close to `x` for
# `x` above about 1.
_softplus(x, k) = log1pexp(k * x) / k
_link(x) = _softplus(x, 4)

@doc raw"""
    R_estimate_gp(; keywords...)

Estimate the reproduction number with two Gaussian processes, one for slow and
one for fast changes.

This is EpiSewer's default.
Each process is an `HSGP` from ComposableTimeSeries with a Matérn 3/2 kernel,
and their sum passes through a softplus that keeps it above 0.

# Keyword Arguments

A number is fixed, and a distribution is a prior.

- `intercept`: the value the processes vary around.
- `length_scale` and `long_length_scale`: how quickly each process changes, in
  days.
- `magnitude` and `long_magnitude`: how far each process goes.
- `boundary`: how far beyond the series the approximation reaches, as a
  multiple of half its length.
- `basis_factor`: how many basis functions each process has.
  With ``c`` the `boundary`, ``n`` the days and ``\ell`` a short length scale,
  the 2.3% quantile of its prior, it is
  ``\lceil 3.42 \, c \, (n - 1) / (2 \ell) \rceil``.
  This is EpiSewer's rule, and 3.42 is the factor that Riutort-Mayol et al.
  (2023) recommend for this kernel.

# Examples

```jldoctest
julia> using EpiSewer

julia> EpiSewer.R_estimate_gp(magnitude = 0.1).settings.magnitude
0.1
```
"""
function R_estimate_gp(;
        intercept = 1.0, length_scale = truncated(Normal(21, 3.5), 0, 31.5),
        long_length_scale = truncated(Normal(84, 7), 0, 105),
        magnitude = _positive(0.125, 0.025),
        long_magnitude = _positive(0.25, 0.05), boundary = 3.0,
        basis_factor = 3.42
    )
    return Choice(
        :R_estimate_gp; intercept, length_scale, long_length_scale,
        magnitude, long_magnitude, boundary, basis_factor
    ) do series
        n = series.R_days
        function process(ℓ, σ)
            m = ceil(
                Int, basis_factor * boundary * (n - 1) / 2 / max(1, _short(ℓ))
            )
            gp = HSGP(Matern32Kernel(); m, n, c = boundary)
            return gp, (; ℓ, σ, β = _normals(m))
        end
        long, long_priors = process(long_length_scale, long_magnitude)
        short, short_priors = process(length_scale, magnitude)
        priors = (; intercept, long = long_priors, short = short_priors)
        return Part(priors) do θ
            slow = simulate(long, θ.long, nothing)
            fast = simulate(short, θ.short, nothing)
            _link.(θ.intercept .+ slow .+ fast)
        end
    end
end
_short(prior::Distribution) = quantile(prior, 0.0228)
_short(value) = value

# --- Steps that vary over time -----------------------------------------------

# The standard deviation of the step to each day: a base, and changes in it
# that ramp between `changes` days apart, or one change throughout for a series
# too short for that.
function _step_sds(series, changes)
    n, G = series.R_days, series.seeding_days
    recent = n - series.partial_days - series.partial_generation
    if iszero(changes) || recent - changes <= G
        return ones(n, 1)
    end
    knots = reverse(recent:(-changes):ceil(Int, G + changes / 2))
    nodes = unique([1; G; knots; n])
    ramps = [
        _ramp(day, nodes, k) for day in 1:n, k in 2:(length(nodes) - 1)
    ]
    return ramps
end
# 1 at one node, 0 at the others, and straight lines between.
function _ramp(day, nodes, k)
    day <= nodes[k] &&
        return max(0.0, (day - nodes[k - 1]) / (nodes[k] - nodes[k - 1]))
    return max(0.0, (nodes[k + 1] - day) / (nodes[k + 1] - nodes[k]))
end

const _SUDDEN = _lomax(0.5, 1.0e-4)

@doc raw"""
    R_estimate_ets(; keywords...)

Estimate the reproduction number by exponential smoothing with a damped trend.

This is an `ETS` from ComposableTimeSeries.

# Keyword Arguments

A number is fixed, and a distribution is a prior.

- `start` and `trend`: the value and the trend on the first day.
- `sd`: the standard deviation of a day's step.
- `sd_change`: what changes in the transmission add to it.
- `sd_change_distance`: the days between those changes.
- `smooth` and `trend_smooth`: how fast the level and the trend follow, from 0
  to 1.
- `dampen`: the share of the trend that is kept each day.

# Examples

```jldoctest
julia> using EpiSewer

julia> EpiSewer.R_estimate_ets(dampen = 0.8).settings.dampen
0.8
```
"""
function R_estimate_ets(;
        start = Normal(1, 0.8), trend = Normal(0, 0.1),
        sd = _positive(0, 0.025), sd_change = _SUDDEN,
        sd_change_distance = 182, smooth = Beta(49.5, 49.5),
        trend_smooth = Beta(49.5, 49.5), dampen = 0.9
    )
    return Choice(
        :R_estimate_ets; start, trend, sd, sd_change, sd_change_distance,
        smooth, trend_smooth, dampen
    ) do series
        ramps = _step_sds(series, sd_change_distance)
        priors = (;
            start, trend, smooth, trend_smooth, dampen, sd,
            sd_change = _each(sd_change, size(ramps, 2)),
            z = _normals(series.R_days - 1),
        )
        return Part(priors) do θ
            steps = (θ.sd .+ ramps * θ.sd_change)[2:end] .* θ.z
            ets = (;
                α = θ.smooth, β = θ.smooth * θ.trend_smooth, φ = θ.dampen,
                σ = one(θ.sd),
            )
            history = reshape([θ.start, θ.trend], 2, 1)
            later = simulate(ETS(:A, :Ad, :N), ets, steps; history)
            _link.([θ.start; later])
        end
    end
end

@doc raw"""
    R_estimate_rw(; keywords...)

Estimate the reproduction number as a random walk.

This is a `RandomWalk` from ComposableTimeSeries.

# Keyword Arguments

A number is fixed, and a distribution is a prior.

- `start`: the value on the first day.
- `sd`: the standard deviation of a day's step.
- `sd_change`: what changes in the transmission add to it.
- `sd_change_distance`: the days between those changes.

# Examples

```jldoctest
julia> using EpiSewer

julia> EpiSewer.R_estimate_rw(start = 1.0).settings.start
1.0
```
"""
function R_estimate_rw(;
        start = Normal(1, 0.8), sd = _positive(0, 0.025), sd_change = _SUDDEN,
        sd_change_distance = 182
    )
    return Choice(
        :R_estimate_rw; start, sd, sd_change, sd_change_distance
    ) do series
        ramps = _step_sds(series, sd_change_distance)
        priors = (;
            start, sd, sd_change = _each(sd_change, size(ramps, 2)),
            z = _normals(series.R_days - 1),
        )
        return Part(priors) do θ
            steps = (θ.sd .+ ramps * θ.sd_change)[2:end] .* θ.z
            walk = simulate(
                RandomWalk(), (; σ = one(θ.sd)), steps; history = [θ.start]
            )
            _link.([θ.start; walk])
        end
    end
end

# --- Splines -----------------------------------------------------------------

# A cubic spline on days 1 to `n` through the coefficients of its basis, with
# R's knots and boundary. The first coefficient is of a basis R leaves out.
struct CubicSpline{B}
    block::B
    days::UnitRange{Int}
end
function CubicSpline(n, knots, (low, high))
    block = Spline(high - low + 1; knots = knots .- low .+ 1)
    return CubicSpline(chain(WhiteNoise(), block), (2 - low):(n - low + 1))
end
(spline::CubicSpline)(coefficients) =
    simulate(spline.block, (; σ = 1.0), coefficients)[spline.days]

# EpiSewer's knots: `every` days apart until the recent days, then closer.
function _knots(series, every; hold)
    n, late = series.R_days, max(series.partial_days, 3)
    spacing = fld(late, 3) .+ [0, late % 3 > 1, late % 3 > 0]
    recent = n .- cumsum(spacing)
    first_informed = last(recent) - series.partial_generation
    first_informed >= 1 || throw(
        ArgumentError(
            "the series is too short for splines; add an earlier day"
        )
    )
    ahead = hold ? [n, n + 1, n + 2, n + 3] : [n, n + 3]
    knots = [reverse(first_informed:(-every):1); reverse(recent); ahead]
    return knots, (0, n + 4)
end

# The days that the step to each coefficient covers, as shares of a day.
function _coefficient_days(knots, (low, high), n)
    lead = knots[1] .- (2:-1:0) .* (knots[1] - low)
    ends = [lead; knots[2:end]; high]
    days = zeros(length(ends) - 1, n)
    for i in axes(days, 1)
        from, to = ends[i] + 1, ends[i + 1]
        days[i, clamp(from, 1, n):clamp(to, 1, n)] .= 1
        from < 1 && (days[i, 1] += min(1, to) - from)
        to > n && (days[i, n] += to - max(n, from))
    end
    return days
end

@doc raw"""
    R_estimate_splines(; keywords...)

Estimate the reproduction number with two cubic splines, one for slow and one
for fast changes.

These are `Spline`s from ComposableTimeSeries with EpiSewer's knots, which are
closer together in the last days.

# Keyword Arguments

A number is fixed, and a distribution is a prior.

- `start`: the value on the first day.
- `slow_sd` and `fast_sd`: the standard deviation of a day's step of each.
- `slow_distance` and `fast_distance`: the days between their knots.

# Examples

```jldoctest
julia> using EpiSewer

julia> EpiSewer.R_estimate_splines(fast_distance = 10).settings.fast_distance
10
```
"""
function R_estimate_splines(;
        start = Normal(1, 0.8), slow_sd = _lomax(1, 1.0e-2),
        fast_sd = _positive(0, 0.05), slow_distance = 28, fast_distance = 7
    )
    return Choice(
        :R_estimate_splines; start, slow_sd, fast_sd, slow_distance,
        fast_distance
    ) do series
        n = series.R_days
        ramps = _step_sds(series, slow_distance)
        knots, ends = _knots(series, slow_distance; hold = true)
        slow = CubicSpline(n, knots, ends)
        slow_days = _coefficient_days(knots, ends, n)
        # The last four coefficients keep the value of the one before them, and
        # a step on days with no variation is 0.
        moving = [
            i for i in 1:(size(slow_days, 1) - 4)
                if any(>(0), slow_days[i:i, :] * ramps)
        ]
        # Which steps come before each coefficient, with R's first left out.
        reach = [
            Float64(moving[j] <= min(i, size(slow_days, 1) - 2) - 2)
                for i in 1:(size(slow_days, 1) + 2), j in eachindex(moving)
        ]
        knots, ends = _knots(series, fast_distance; hold = false)
        fast = CubicSpline(n, knots, ends)
        fast_days = vec(sum(_coefficient_days(knots, ends, n); dims = 2))
        priors = (;
            start, slow_sd = _each(slow_sd, size(ramps, 2)), fast_sd,
            slow = _normals(size(slow_days, 1)),
            fast = _normals(length(fast_days)),
        )
        used, root_days = slow_days[moving, :], sqrt.(fast_days)
        return Part(priors) do θ
            sds = sqrt.(used * abs2.(ramps * θ.slow_sd))
            slow_path = slow(reach * (sds .* θ.slow[moving]))
            steps = θ.fast_sd .* root_days .* θ.fast
            fast_path = fast([0; 0; cumsum(steps)])
            _link.(θ.start .+ slow_path .+ fast_path)
        end
    end
end

@doc raw"""
    R_estimate_smooth_derivative(; keywords...)

Estimate the reproduction number by its trend, a cubic spline.

# Keyword Arguments

A number is fixed, and a distribution is a prior.

- `start`: the value before the first day.
- `trend_variance`: the variance of each coefficient of the trend.
- `knot_distance`: the days between knots.

# Examples

```jldoctest
julia> using EpiSewer

julia> EpiSewer.R_estimate_smooth_derivative(start = 1.0).settings.start
1.0
```
"""
function R_estimate_smooth_derivative(;
        start = Normal(1, 0.8), trend_variance = _lomax(5, 5.0e-3),
        knot_distance = 14
    )
    return Choice(
        :R_estimate_smooth_derivative; start, trend_variance, knot_distance
    ) do series
        n = series.R_days
        knots = reverse((n - knot_distance):(-knot_distance):1)
        trend = CubicSpline(n, knots, (-1, n))
        m = length(knots) + 1
        priors = (;
            start, trend_variance = _each(trend_variance, m), z = _normals(m),
        )
        return Part(priors) do θ
            steps = trend([0; 0; sqrt.(θ.trend_variance) .* θ.z; 0])
            _link.(θ.start .+ cumsum(steps))
        end
    end
end

# --- Changepoints ------------------------------------------------------------

@doc raw"""
    changepoint_timing(every, min_distance; strictness)

The weights of the Dirichlet prior on when, in a window of `every` steps, each
change happens: one vector for the first window, and one for the others.

They are EpiSewer's, chosen so that each step of the window is as likely as any
other to be the first by which half of the change has happened, after a change
in the window before has been given `min_distance` steps.

# Arguments

- `every`: the steps in a window.
- `min_distance`: the fewest steps between two changes.

# Keyword Arguments

- `strictness`: the sum of the weights over the steps; smaller values make
  changes more sudden.

# Examples

```jldoctest
julia> using EpiSewer

julia> first_window, others = EpiSewer.changepoint_timing(14, 7; strictness = 1);

julia> sum(first_window) ≈ sum(others) ≈ 14
true
```
"""
function changepoint_timing(every, min_distance; strictness)
    total = strictness * every
    first_window = _timing(total, every, day -> 1.0)
    others = _timing(
        total, every, function (day)
            day < min_distance || return 1.0
            before = sum(first_window[1:(every - min_distance + day)])
            return cdf(Beta(total - before, before), 0.5)
        end
    )
    return first_window, others
end
function _timing(total, n, allowed)
    weights, used = zeros(n), 0.0
    for day in 1:(n - 1)
        share = allowed(day)
        short(w) = cdf(Beta(total - used - w, used + w), 0.5) * share - day / n
        weights[day] = find_zero(short, (1.0e-6, total - used - 1.0e-6))
        used += weights[day]
    end
    weights[n] = total - used
    return weights
end

# One parameter for each window, with the weights held by value: Enzyme refuses
# a `Dirichlet` whose weights are in an array that is not differentiated.
function _timing_prior(windows, (first_window, others))
    names = ntuple(w -> Symbol(:window, w), windows)
    priors = ntuple(windows) do w
        weights = w == 1 ? first_window : others
        return Dirichlet(SVector{length(weights)}(weights))
    end
    return NamedTuple{names}(priors)
end
_delay(θ) = reduce(hcat, collect(values(θ.delay)))

@doc raw"""
    R_estimate_piecewise(; keywords...)

Estimate a reproduction number that is constant between changepoints.

This is a random walk through `Changepoints` from ComposableTimeSeries.
Each change can be spread over some days, so the days around one are less
certain than the interval of any single day suggests.

# Keyword Arguments

A number is fixed, and a distribution is a prior.

- `start`: the value on the first day.
- `change_sd`: the standard deviation of a change.
- `max_distance` and `min_distance`: the most and the fewest days between two
  changes.
- `strictness`: how sudden changes are; smaller values make them more so.
- `timing`: the weights of the prior on the day of each change, by default from
  [`changepoint_timing`](@ref EpiSewer.changepoint_timing).

# Examples

```jldoctest
julia> using EpiSewer

julia> EpiSewer.R_estimate_piecewise(max_distance = 21).settings.max_distance
21
```
"""
function R_estimate_piecewise(;
        start = Normal(1, 0.8), change_sd = _SUDDEN, max_distance = 14,
        min_distance = 7, strictness = 1,
        timing = changepoint_timing(max_distance, min_distance; strictness)
    )
    return Choice(
        :R_estimate_piecewise; start, change_sd, max_distance, min_distance,
        strictness
    ) do series
        n = series.R_days - min_distance - 1
        changes = Changepoints(n; every = max_distance, min_distance)
        block = chain(RandomWalk(), changes)
        windows = (n - 1) ÷ max_distance
        priors = (;
            start, change_sd = _each(change_sd, windows),
            z = _normals(windows), delay = _timing_prior(windows, timing),
        )
        return Part(priors) do θ
            held = simulate(
                block, (; σ = one(θ.start), delay = _delay(θ)),
                [θ.start; θ.change_sd .* θ.z]
            )
            _link.([held; fill(held[end], min_distance + 1)])
        end
    end
end

@doc raw"""
    R_estimate_changepoint_splines(; keywords...)

Estimate a reproduction number whose trend is constant between changepoints,
smoothed by a cubic spline.

# Keyword Arguments

A number is fixed, and a distribution is a prior.

- `start`: the value before the first day.
- `trend_sd`: the standard deviation of a trend.
- `max_distance` and `min_distance`: the most and the fewest days between two
  changes of the trend.
- `knot_distance`: the days between knots of the spline.
- `strictness`: how sudden changes are; smaller values make them more so.
- `timing`: the weights of the prior on when each change happens, by default
  from [`changepoint_timing`](@ref EpiSewer.changepoint_timing).

# Examples

```jldoctest
julia> using EpiSewer

julia> EpiSewer.R_estimate_changepoint_splines(start = 1.0).settings.start
1.0
```
"""
function R_estimate_changepoint_splines(;
        start = Normal(1, 0.8), trend_sd = _lomax(50, 1), max_distance = 15,
        min_distance = 6, knot_distance = 3, strictness = 0.5,
        timing = changepoint_timing(
            fld(max_distance, knot_distance), cld(min_distance, knot_distance);
            strictness
        )
    )
    return Choice(
        :R_estimate_changepoint_splines; start, trend_sd, max_distance,
        min_distance, knot_distance, strictness
    ) do series
        n = series.R_days
        knots = reverse((n - knot_distance):(-knot_distance):1)
        curve = CubicSpline(n, knots, (-3, n))
        every = fld(max_distance, knot_distance)
        steps = count(<=(n - min_distance), knots) - 1
        changes = Changepoints(
            steps; every, min_distance = cld(min_distance, knot_distance)
        )
        block = chain(WhiteNoise(), changes)
        windows = (steps - 1) ÷ every
        held_on = length(knots) - steps
        priors = (;
            start, trend_sd = _each(trend_sd, windows), z = _normals(windows),
            delay = _timing_prior(windows, timing),
        )
        # Two trends closer than 0.01 are as good as the same in EpiSewer, and
        # two values closer than 0.05 are in `Changepoints`.
        scale = 5
        return Part(priors) do θ
            trends = θ.trend_sd .* θ.z
            held = simulate(
                block, (; σ = one(θ.start), delay = _delay(θ)),
                [zero(θ.start); scale .* trends]
            ) ./ scale
            path = cumsum([held; fill(held[end], held_on)])
            last_trend = trends[end]
            coefficients = [
                [zero(path[1]), path[1]]; path;
                path[end] .+ last_trend .* [2 / 3, 1]
            ]
            _link.(θ.start .+ curve(coefficients))
        end
    end
end

# --- Seeding -----------------------------------------------------------------

@doc raw"""
    seeding_estimate_rw(; keywords...)

Estimate the infections before the renewal equation starts as a random walk on
the log scale.

This is EpiSewer's default.

# Keyword Arguments

- `start`: the prior on the log of the infections on the first day, by default
  [`seeding_prior`](@ref EpiSewer.seeding_prior).
- `sd`: the standard deviation of a day's step, or a prior for it.
- `extend`: whether to start the renewal equation only once three samples in a
  row are detected.

# Examples

```jldoctest
julia> using EpiSewer

julia> EpiSewer.seeding_estimate_rw(sd = 0.05).settings.sd
0.05
```
"""
function seeding_estimate_rw(;
        start = nothing, sd = _positive(0.05, 0.025), extend = true
    )
    return Choice(:seeding_estimate_rw; start, sd, extend) do series
        priors = (;
            start = something(start, series.start), sd,
            steps = Given(zeros(series.seeding_days - 1)),
        )
        build(θ, R) = exp.(cumsum([θ.start; θ.steps]))
        return Part(build, priors, _steps_logpdf)
    end
end
_steps_logpdf(θ) = sum(logpdf.(Normal(zero(θ.sd), θ.sd), θ.steps))

@doc raw"""
    seeding_estimate_constant(; keywords...)

Estimate the infections before the renewal equation starts as the same on every
day.

# Keyword Arguments

- `start`: the prior on the log of the infections on each day, by default
  [`seeding_prior`](@ref EpiSewer.seeding_prior).
- `extend`: whether to start the renewal equation only once three samples in a
  row are detected.

# Examples

```jldoctest
julia> using EpiSewer

julia> EpiSewer.seeding_estimate_constant(extend = false).settings.extend
false
```
"""
function seeding_estimate_constant(; start = nothing, extend = true)
    return Choice(:seeding_estimate_constant; start, extend) do series
        n = series.seeding_days
        priors = (; start = something(start, series.start))
        return Part((θ, R) -> fill(exp(θ.start), n), priors)
    end
end

@doc raw"""
    seeding_estimate_growth(; keywords...)

Estimate the infections before the renewal equation starts by their growth
rate, which ends at the one that the first reproduction number implies.

The growth rate is `growth_rate` from ReproductionNumber.

# Keyword Arguments

- `start`: the prior on the log of the infections on the first day, by default
  [`seeding_prior`](@ref EpiSewer.seeding_prior).
- `sd`: the standard deviation of a day's change in the growth rate, or a prior
  for it.
- `extend`: whether to start the renewal equation only once three samples in a
  row are detected.

# Examples

```jldoctest
julia> using EpiSewer

julia> EpiSewer.seeding_estimate_growth(sd = 0.01).settings.sd
0.01
```
"""
function seeding_estimate_growth(;
        start = nothing, sd = _positive(0, 0.01), extend = true
    )
    return Choice(:seeding_estimate_growth; start, sd, extend) do series
        growth = GrowthRate(Recurrence(series.assumptions.generation_dist))
        priors = (;
            start = something(start, series.start), sd,
            steps = Given(zeros(series.seeding_days - 1)),
        )
        # The steps go back in time from the first reproduction number.
        function build(θ, R)
            rates = cumsum([growth_rate(growth, first(R)); θ.steps])
            return exp.(cumsum([θ.start; reverse(rates)[1:(end - 1)]]))
        end
        return Part(build, priors, _steps_logpdf)
    end
end

@doc raw"""
    seeding_prior(concentration, flow, load_per_case; composite_window = 1)

A prior on the log of the infections on the first day, from the samples of the
first week.

The median is the mean concentration times the mean flow over the load of one
person, and values ten times lower and higher are two standard deviations away.
This is EpiSewer's rule.

# Arguments

- `concentration`: the concentration on every day, `missing` with no sample.
- `flow`: the flow on every day.
- `load_per_case`: the load of one person.

# Keyword Arguments

- `composite_window`: the days that each sample is mixed from; the week starts
  with the first of them.

# Examples

```jldoctest
julia> using EpiSewer

julia> prior = EpiSewer.seeding_prior([310.0, missing, 420.0], fill(1.5e11, 3), 1.0e11);

julia> round(exp(prior.μ))
548.0
```
"""
function seeding_prior(
        concentration, flow, load_per_case; composite_window = 1
    )
    first_sample = findfirst(!ismissing, concentration)
    first_sample === nothing && throw(
        ArgumentError(
            "there is no sample to work out the first infections from"
        )
    )
    start = max(1, first_sample - composite_window + 1)
    week = start:min(start + 6, length(concentration))
    infections = 0.1 + mean(skipmissing(concentration[week])) *
        mean(flow[week]) / load_per_case
    return Normal(log(infections), log(10) / 2)
end

# --- Infection noise ---------------------------------------------------------

@doc raw"""
    infection_noise_estimate(; overdispersion = 0.1)

Let the infections of each day vary around the renewal equation.

This is EpiSewer's default, and is `InfectionNoise` from ReproductionNumber.

# Keyword Arguments

- `overdispersion`: how much more than a Poisson count the infections vary, or
  a prior for it.

# Examples

```jldoctest
julia> using EpiSewer

julia> EpiSewer.infection_noise_estimate(overdispersion = 0.2)
infection_noise_estimate(overdispersion = 0.2)
```
"""
function infection_noise_estimate(; overdispersion = 0.1)
    return Choice(:infection_noise_estimate; overdispersion) do series
        return Part((; overdispersion)) do θ
            InfectionNoise(; θ.overdispersion)
        end
    end
end

@doc raw"""
    infection_noise_none()

Let infections follow the renewal equation exactly.

# Examples

```jldoctest
julia> using EpiSewer

julia> EpiSewer.infection_noise_none()
infection_noise_none()
```
"""
infection_noise_none() =
    Choice(series -> Part(Returns(nothing), (;)), :infection_noise_none)
