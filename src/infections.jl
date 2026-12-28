_positive(mean, sd) = truncated(Normal(mean, sd); lower = 0)

# EpiSewer's `softplus_link`: above 0, and close to `x` for `x` above about 1.
_softplus(x, k) = log1pexp(k * x) / k

struct GaussianProcesses{B <: NamedTuple, K}
    blocks::B
    sharpness::K
end
function (gp::GaussianProcesses)(θ)
    long = simulate(gp.blocks.long, θ.long, nothing)
    short = simulate(gp.blocks.short, θ.short, nothing)
    return _softplus.(θ.intercept .+ long .+ short, gp.sharpness)
end

@doc raw"""
    R_estimate_gp(days; keywords...)

Estimate the reproduction number with two Gaussian processes, one for slow and
one for fast changes.

This is EpiSewer's default.
Each process is an `HSGP` from ComposableTimeSeries with a Matérn 3/2 kernel,
and their sum passes through a softplus that keeps it above 0.

# Arguments

- `days`: the number of days with a reproduction number.
  [`sewer_model`](@ref) supplies it.

# Keyword Arguments

- `intercept`: the value the processes vary around.
- `length_scale` and `long_length_scale`: the mean and standard deviation, in
  days, of the prior on how quickly each process changes.
- `magnitude` and `long_magnitude`: the same for how far each one goes.
- `sharpness`: how sharply the softplus bends near 0.
- `boundary`: how far beyond the series the approximation reaches, as a
  multiple of half its length.

# Examples

```jldoctest
julia> using EpiSewer

julia> R = EpiSewer.R_estimate_gp(80);

julia> keys(R.priors)
(:intercept, :long, :short)
```
"""
function R_estimate_gp(
        days; intercept = 1.0, length_scale = (21.0, 3.5),
        long_length_scale = (84.0, 7.0), magnitude = (0.125, 0.025),
        long_magnitude = (0.25, 0.05), sharpness = 4.0, boundary = 3.0
    )
    long, long_priors = _process(
        days, long_length_scale, long_magnitude, boundary
    )
    short, short_priors = _process(days, length_scale, magnitude, boundary)
    return Part(
        GaussianProcesses((; long, short), sharpness),
        (; intercept, long = long_priors, short = short_priors)
    )
end

# One process with EpiSewer's rule for the number of basis functions, which is
# enough for the shortest length scale that is likely.
function _process(days, length_scale, magnitude, boundary)
    mean, sd = length_scale
    shortest = max(1, mean - 2sd)
    m = ceil(Int, 3.42 * boundary * (days - 1) / 2 / shortest)
    gp = HSGP(Matern32Kernel(); m, n = days, c = boundary)
    priors = (;
        ℓ = truncated(Normal(mean, sd), 0, mean + 3sd),
        σ = _positive(magnitude...), β = product_distribution(_normals(m)),
    )
    return gp, priors
end
_normals(n) = fill(Normal(), n)

# --- Seeding -----------------------------------------------------------------

struct SeedingWalk end
(::SeedingWalk)(θ, R) = exp.(cumsum([θ.start; θ.steps]))
_steps_logpdf(θ) = sum(logpdf.(Normal(zero(θ.sd), θ.sd), θ.steps))

@doc raw"""
    seeding_estimate_rw(days, start; sd)

Estimate the infections before the renewal equation starts as a random walk on
the log scale.

This is EpiSewer's default.

# Arguments

- `days`: the number of seeding days, which is the longest generation time.
- `start`: the prior on the log of the infections on the first day.
  [`sewer_model`](@ref) supplies both.

# Keyword Arguments

- `sd`: the standard deviation of a day's step, or a prior for it; by default a
  normal with mean 0.05 and standard deviation 0.025, above 0.

# Examples

```jldoctest
julia> using EpiSewer, Distributions

julia> seeding = EpiSewer.seeding_estimate_rw(6, Normal(5.0, 1.0); sd = 0.05);

julia> length(seeding.priors.steps.value)
5
```
"""
function seeding_estimate_rw(days, start; sd = _positive(0.05, 0.025))
    priors = (; start, sd, steps = Given(zeros(days - 1)))
    return Part(SeedingWalk(), priors, _steps_logpdf)
end

@doc raw"""
    seeding_prior(concentration, flow, load_per_case)

A prior on the log of the infections on the first day, from the samples of the
first week.

The median is the mean concentration times the mean flow over the load of one
person, and values ten times lower and higher are two standard deviations away.
This is EpiSewer's rule.

# Arguments

- `concentration`: the concentration on every day, `missing` with no sample.
- `flow`: the flow on every day.
- `load_per_case`: the load of one person.

# Examples

```jldoctest
julia> using EpiSewer

julia> prior = EpiSewer.seeding_prior([310.0, missing, 420.0], fill(1.5e11, 3), 1.0e11);

julia> round(exp(prior.μ))
548.0
```
"""
function seeding_prior(concentration, flow, load_per_case)
    start = findfirst(!ismissing, concentration)
    start === nothing && throw(
        ArgumentError(
            "there is no sample to work out the first infections from"
        )
    )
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

- `overdispersion`: how much more than a Poisson count the infections vary.

# Examples

```jldoctest
julia> using EpiSewer

julia> EpiSewer.infection_noise_estimate(overdispersion = 0.2).overdispersion
0.2
```
"""
infection_noise_estimate(; overdispersion = 0.1) =
    InfectionNoise(; overdispersion)

@doc raw"""
    infection_noise_none()

Let infections follow the renewal equation exactly.

# Examples

```jldoctest
julia> using EpiSewer

julia> EpiSewer.infection_noise_none() === nothing
true
```
"""
infection_noise_none() = nothing
