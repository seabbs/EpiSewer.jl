# R over time in EpiSewer's other options, as plain functions of our blocks.
# Each takes its parameters and gives the path before the link.
using ComposableTimeSeries: Changepoints, Differencing, ETS, RandomWalk, Spline,
    WhiteNoise, chain, simulate

# Straight lines between knots, 0 at both ends: a step size that changes slowly.
ramp(n, knots, x) =
    simulate(chain(WhiteNoise(), Spline(n; knots, degree = 1)), (; σ = 1.0), [0; x; 0])
# A cubic curve through coefficients.
curve(n, knots, x) =
    simulate(chain(WhiteNoise(), Spline(n; knots)), (; σ = 1.0), x)

random_walk(θ, n, knots) = [
    θ.start; simulate(
        chain(WhiteNoise(), Differencing(1)),
        (; σ = (θ.sd .+ ramp(n, knots, θ.sd_change))[2:end]), θ.z;
        history = [θ.start]
    )
]

exponential_smoothing(θ, sd) = [
    θ.start; simulate(
        ETS(:A, :Ad, :N),
        (;
            α = θ.smooth, β = θ.smooth * θ.trend_smooth, φ = θ.dampen,
            σ = 1.0,
        ), sd .* θ.z;
        history = reshape([θ.start, θ.trend], 2, 1)
    )
]

smooth_steps(θ, n, knots) = θ.start .+
    cumsum(curve(n, [-1; knots], [0; 0; sqrt.(θ.trend_variance) .* θ.z; 0]))

function piecewise(θ, n; every, min_distance)
    changes = Changepoints(n - min_distance - 1; every, min_distance)
    held = simulate(
        chain(RandomWalk(), changes), (; σ = 1.0, θ.delay),
        [θ.start; θ.change_sd .* θ.z]
    )
    return [held; fill(held[end], min_distance + 1)]
end

# A slow and a fast curve. Coefficients move by a step for the days between
# their knots, and the slow ones hold still over the last days.
function two_curves(θ, n; slow_knots, fast_knots, changes)
    daily = ramp(n, changes, θ.slow_sd)
    moving = [0; filter(<(n), slow_knots)]
    slow_sd = [
        sqrt(sum(abs2, daily[(moving[i] + 1):moving[i + 1]]))
            for i in 1:(length(moving) - 1)
    ]
    slow_steps = [0; slow_sd .* θ.slow[eachindex(slow_sd) .+ 1]; zeros(5)]
    gaps = diff([fast_knots; n + 4])
    fast_steps = θ.fast_sd .* sqrt.([1; 1; gaps]) .* θ.fast
    # The curve runs from day 0 to day n + 4, as `Spline` takes no knot at its
    # first step.
    walk(knots, steps) =
        curve(n + 5, knots .+ 1, [0; 0; cumsum(steps)])[2:(n + 1)]
    return θ.start .+ walk(slow_knots, slow_steps) .+
        walk(fast_knots, fast_steps)
end

function piecewise_trend(θ, n; every, min_distance, gap)
    knots = reverse((n - gap):(-gap):1)
    steps = count(<=(n - min_distance), knots) - 1
    changes = Changepoints(
        steps; every = fld(every, gap), min_distance = cld(min_distance, gap)
    )
    trends = θ.trend_sd .* θ.z
    trend = simulate(
        chain(WhiteNoise(), changes), (; σ = 1.0, θ.delay), [0; 5 .* trends]
    ) ./ 5
    path = cumsum([trend; fill(trend[end], length(knots) - steps)])
    x = [[0, path[1]]; path; path[end] .+ trends[end] .* [2 / 3, 1]]
    return θ.start .+ curve(n, [-3; knots], x)
end
