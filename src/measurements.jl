@doc raw"""
    concentrations_observe(; composite_window = 1)

Take samples of the concentration.

# Keyword Arguments

- `composite_window`: the days that each sample is mixed from, ending with the
  day it is from.

# Examples

```jldoctest
julia> using EpiSewer

julia> EpiSewer.concentrations_observe(composite_window = 3)
concentrations_observe(composite_window = 3)
```
"""
function concentrations_observe(; composite_window = 1)
    return Choice(:concentrations_observe; composite_window) do series
        composite_window == 1 && return Part((θ, x) -> x, (;))
        minimum(series.data.days) >= composite_window || throw(
            ArgumentError(
                "the first sample is mixed from days before the series " *
                    "starts; leave it out"
            )
        )
        mix = Convolution(fill(1 / composite_window, composite_window))
        return Part((θ, x) -> mix(x), (;))
    end
end

@doc raw"""
    concentrations_observe_partitions(total_partitions; composite_window = 1)

Take samples of the positive partitions of digital PCR, in place of
concentrations.

The samples given to [`sewer_data`](@ref) are then counts, and `noise` has to be
[`noise_estimate_dPCR`](@ref EpiSewer.noise_estimate_dPCR).

# Arguments

- `total_partitions`: the partitions the machine could read for each sample.

# Keyword Arguments

- `composite_window`: as for
  [`concentrations_observe`](@ref EpiSewer.concentrations_observe).

# Examples

```jldoctest
julia> using EpiSewer

julia> EpiSewer.concentrations_observe_partitions([18_000, 17_500]).name
:concentrations_observe_partitions
```
"""
function concentrations_observe_partitions(
        total_partitions; composite_window = 1
    )
    inner = concentrations_observe(; composite_window)
    return Choice(
        inner.size, :concentrations_observe_partitions; total_partitions,
        composite_window
    )
end

# What the noise step says about each measurement: its expected concentration,
# the error around it, the partitions times their volume where these are known,
# and the family of the law.
struct Measured{F, X, C, N}
    family::F
    expected::X
    cv::C
    partition_volume::N
end
struct Family{D} end
# The positive partitions behind each measurement, out of all of them.
struct Counts
    positive::Vector{Int}
    partitions::Vector{Int}
end

# Error between the replicates of a sample, and the one they share.
function _replicates(series, replicates, pre_replicate_cv)
    replicates || return (;)
    samples = length(unique(series.data.days))
    return (; pre_replicate_cv, sample = _normals(samples))
end
_shared(θ, x, sample, ::Val{false}) = x
_shared(θ, x, sample, ::Val{true}) =
    x .* _log_error.(θ.pre_replicate_cv, θ.sample[sample])
# A log-normal error with mean 1.
function _log_error(cv, z)
    s = sqrt(log1p(cv^2))
    return exp(s * z - s^2 / 2)
end

@doc raw"""
    noise_estimate(; keywords...)

Estimate the error of a measurement as a share of the concentration.

This is EpiSewer's default, and is `measured_concentration` from
PolymeraseChainReaction.

# Keyword Arguments

A number is fixed, and a distribution is a prior.

- `distribution`: `Gamma`, `LogNormal`, `Normal`, or `:truncated_normal` for a
  normal above 0.
- `cv`: the coefficient of variation.
- `replicates`: whether samples were measured more than once, with an error
  that the measurements of one sample share.
- `pre_replicate_cv`: the coefficient of variation of that error.

# Examples

```jldoctest
julia> using EpiSewer

julia> EpiSewer.noise_estimate(cv = 0.3).settings.cv
0.3
```
"""
function noise_estimate(;
        distribution = Gamma, cv = _positive(0, 1), replicates = false,
        pre_replicate_cv = _positive(0, 1)
    )
    return Choice(
        :noise_estimate; distribution, cv, replicates, pre_replicate_cv
    ) do series
        shared, sample = Val(replicates), series.sample
        family = Family{distribution}()
        priors = (; cv, _replicates(series, replicates, pre_replicate_cv)...)
        return Part(priors) do θ, x
            Measured(family, _shared(θ, x, sample, shared), θ.cv, nothing)
        end
    end
end
@doc raw"""
    noise_estimate_constant_var(; keywords...)

Estimate the error of a measurement as the same amount at any concentration.

# Keyword Arguments

A number is fixed, and a distribution is a prior.

- `distribution`, `replicates` and `pre_replicate_cv`: as for
  [`noise_estimate`](@ref EpiSewer.noise_estimate).
- `cv`: the standard deviation as a share of the average measurement.

# Examples

```jldoctest
julia> using EpiSewer

julia> EpiSewer.noise_estimate_constant_var(cv = 0.3).settings.cv
0.3
```
"""
function noise_estimate_constant_var(;
        distribution = Gamma, cv = _positive(0, 1), replicates = false,
        pre_replicate_cv = _positive(0, 1)
    )
    return Choice(
        :noise_estimate_constant_var; distribution, cv, replicates,
        pre_replicate_cv
    ) do series
        shared, sample = Val(replicates), series.sample
        family = Family{distribution}()
        average = mean(filter(>(0), series.data.samples))
        priors = (; cv, _replicates(series, replicates, pre_replicate_cv)...)
        return Part(priors) do θ, x
            y = _shared(θ, x, sample, shared)
            Measured(family, y, θ.cv .* average ./ y, nothing)
        end
    end
end

@doc raw"""
    noise_estimate_dPCR(; keywords...)

Score the digital PCR behind each measurement, with an error before the
machine.

This is `digital_pcr` from PolymeraseChainReaction.
Where the samples are concentrations, the positive partitions are worked out
from them, as in EpiSewer.

# Keyword Arguments

A number is fixed, and a distribution is a prior.

- `cv`: the coefficient of variation from everything before the machine.
- `max_partitions` and `partition_loss_mean`: the partitions a machine has, and
  the share of them that is lost.
  They make no difference where the samples are partitions.
- `volume_scaled`: the volume of one partition, times the concentration in it
  for a concentration of 1 in the sample.
- `replicates` and `pre_replicate_cv`: as for
  [`noise_estimate`](@ref EpiSewer.noise_estimate).

# Examples

```jldoctest
julia> using EpiSewer

julia> EpiSewer.noise_estimate_dPCR(volume_scaled = 2.0e-5).settings.max_partitions
30000
```
"""
function noise_estimate_dPCR(;
        cv = _positive(0, 1), max_partitions = 30_000,
        partition_loss_mean = 0.1, volume_scaled = 1.0e-5, replicates = false,
        pre_replicate_cv = _positive(0, 1)
    )
    return Choice(
        :noise_estimate_dPCR; cv, max_partitions, partition_loss_mean,
        volume_scaled, replicates, pre_replicate_cv
    ) do series
        (; samples) = series.data
        shared, sample = Val(replicates), series.sample
        counts = if series.total_partitions === nothing
            partitions = round(Int, max_partitions * (1 - partition_loss_mean))
            volume_scaled isa Real || throw(
                ArgumentError(
                    "noise_estimate_dPCR estimates volume_scaled only from " *
                        "partitions; use noise_estimate_dPCR_params"
                )
            )
            share = -expm1.(-samples .* volume_scaled)
            positive = round.(Int, partitions .* share)
            Counts(positive, fill(partitions, length(samples)))
        else
            Counts(samples, series.total_partitions)
        end
        priors = (;
            cv, volume = volume_scaled, error = _normals(length(samples)),
            _replicates(series, replicates, pre_replicate_cv)...,
        )
        return Part(priors) do θ, x
            before = _shared(θ, x, sample, shared)
            Measured(
                counts, before .* _log_error.(θ.cv, θ.error), θ.volume, nothing
            )
        end
    end
end

@doc raw"""
    noise_estimate_dPCR_params(; keywords...)

Estimate the error of concentrations from digital PCR along with the partitions
and their volume.

The error is that of `digital_pcr_cv` from PolymeraseChainReaction, which is
larger at low concentrations.
EpiSewer takes the first terms of the same exponential, averaged over the error
before the machine, which makes a small difference.

# Keyword Arguments

A number is fixed, and a distribution is a prior.

- `cv`: the coefficient of variation from everything before the machine.
- `max_partitions`: the partitions a machine can have.
- `partition_loss_mean` and `partition_loss_variation`: the mean and standard
  deviation of the share of partitions lost, on the logit scale.
  The defaults are EpiSewer's: most likely 5% to 30% are lost, with a standard
  deviation of 0.5 to 2.
- `partition_loss_max`: the largest share that can be lost.
- `volume_scaled`: the volume of one partition, times the concentration in it
  for a concentration of 1 in the sample.
- `replicates` and `pre_replicate_cv`: as for
  [`noise_estimate`](@ref EpiSewer.noise_estimate).

# Examples

```jldoctest
julia> using EpiSewer

julia> noise = EpiSewer.noise_estimate_dPCR_params(partition_loss_max = 0.4);

julia> noise.settings.partition_loss_max
0.4
```
"""
function noise_estimate_dPCR_params(;
        cv = _positive(0, 1), max_partitions = Uniform(20_000, 40_000),
        partition_loss_mean = Normal(-1.8958684, 0.6374856),
        partition_loss_variation = _positive(1.2424642, 0.4600793),
        partition_loss_max = 0.5, volume_scaled = Uniform(1.0e-6, 1.0e-4),
        replicates = false, pre_replicate_cv = _positive(0, 1)
    )
    return Choice(
        :noise_estimate_dPCR_params; cv, max_partitions, partition_loss_mean,
        partition_loss_variation, partition_loss_max, volume_scaled,
        replicates, pre_replicate_cv
    ) do series
        shared, sample = Val(replicates), series.sample
        priors = (;
            cv, max_partitions, partition_loss_mean, partition_loss_variation,
            lost = _each(Uniform(), length(series.data.samples)),
            volume = volume_scaled,
            _replicates(series, replicates, pre_replicate_cv)...,
        )
        most = logit(partition_loss_max)
        return Part(priors) do θ, x
            y = _shared(θ, x, sample, shared)
            lost = _share_lost.(
                θ.lost, θ.partition_loss_mean, θ.partition_loss_variation, most
            )
            partitions = θ.max_partitions .* (1 .- lost)
            cvs = _dPCR_cv.(y, θ.cv, partitions, θ.volume)
            rates = _rate_with_error.(y, θ.cv, partitions .* θ.volume)
            Measured(Family{Gamma}(), y, cvs, rates)
        end
    end
end
# A share on the logit scale, normal below `most`, from a uniform draw.
function _share_lost(u, mean, sd, most)
    below = cdf(Normal(), (most - mean) / sd)
    return logistic(mean + sd * quantile(Normal(), u * below))
end
# The rate for which `exp(-rate * x)` is the chance of no copies in a sample of
# mean `x`, averaged over a gamma error of `cv` before the machine.
function _rate_with_error(x, cv, rate)
    z = rate * x * cv^2
    return rate * (abs(z) < 1.0e-8 ? 1 - z / 2 : log1p(z) / z)
end
# As `digital_pcr_cv`, with the partitions of each measurement.
_dPCR_cv(x, cv, partitions, volume) =
    digital_pcr_cv(x, partitions; volume, cv)

# --- Limit of detection ------------------------------------------------------

@doc raw"""
    LOD_none()

Take a concentration of 0 as an error, and not as a sample below the limit.

A sample of 0 then scores `-Inf`, unless the noise allows an exact 0, as a
normal and `noise_estimate_dPCR` do.

# Examples

```jldoctest
julia> using EpiSewer

julia> EpiSewer.LOD_none()
LOD_none()
```
"""
LOD_none() = Choice(series -> Part(Returns(nothing), (;)), :LOD_none)

@doc raw"""
    LOD_assume(limit; probability = 0.95)

Report 0 for samples in which nothing was detected.

This is `detection` from PolymeraseChainReaction, where a sample at the `limit`
is detected with the given `probability`.
It does not go with [`noise_estimate_dPCR`](@ref EpiSewer.noise_estimate_dPCR),
which works out from the partitions how often nothing is detected.

# Arguments

- `limit`: the limit of detection, in the unit of the concentration.

# Keyword Arguments

- `probability`: the share of samples detected at the limit.

# Examples

```jldoctest
julia> using EpiSewer

julia> EpiSewer.LOD_assume(100.0).settings
(limit = 100.0, probability = 0.95)
```
"""
function LOD_assume(limit; probability = 0.95)
    return Choice(:LOD_assume; limit, probability) do series
        detection(limit; probability)      # says what is wrong with them
        rate = -log1p(-probability) / limit
        return Part((θ, measured) -> rate, (;))
    end
end

@doc raw"""
    LOD_estimate_dPCR()

Report 0 for samples in which digital PCR found no positive partition, with the
partitions that the `noise` step estimates.
The noise has to be
[`noise_estimate_dPCR_params`](@ref EpiSewer.noise_estimate_dPCR_params) or
[`noise_estimate_dPCR`](@ref EpiSewer.noise_estimate_dPCR).

# Examples

```jldoctest
julia> using EpiSewer

julia> EpiSewer.LOD_estimate_dPCR()
LOD_estimate_dPCR()
```
"""
LOD_estimate_dPCR() = Choice(:LOD_estimate_dPCR) do series
    return Part((θ, measured) -> measured.partition_volume, (;))
end

# --- The law of the measurements ---------------------------------------------

# The laws come first and their scores after, in a loop, as Enzyme cannot
# differentiate the two in one broadcast.
function _total_logpdf(laws, samples)
    total = logpdf(first(laws), first(samples))
    for i in eachindex(laws, samples)[2:end]
        total += logpdf(laws[i], samples[i])
    end
    return total
end
function _score(measured::Measured{<:Family}, rate, samples)
    laws = _laws(measured.family, measured.expected, measured.cv, rate)
    total = _total_logpdf(laws, samples)
    impossible = _above_zero(measured.family, rate) && any(iszero, samples)
    return impossible ? oftype(total, -Inf) : total
end
# Whether the law gives an exact 0 no probability. The density there can still
# be infinite, as that of a gamma with a `cv` above 1 is.
_above_zero(::Family, rate) = false
_above_zero(::Family, ::Nothing) = true
_above_zero(::Family{Normal}, ::Nothing) = false
_above_zero(::Family{:truncated_normal}, ::Nothing) = false
# Partitions have their own zeros.
function _score(measured::Measured{Counts}, rate, samples)
    (; positive, partitions) = measured.family
    volume = measured.cv
    laws = digital_pcr.(
        measured.expected, partitions; volume, check_args = false
    )
    return _total_logpdf(laws, positive)
end

_laws(::Family{F}, x, cv, ::Nothing) where {F} =
    measured_concentration.(F, x, cv; check_args = false)
_laws(::Family{:truncated_normal}, x, cv, ::Nothing) =
    truncated.(Normal.(x, cv .* x; check_args = false); lower = 0)
_laws(::Family{Normal}, x, cv, ::Nothing) =
    Normal.(x, cv .* x; check_args = false)
function _laws(::Family{F}, x, cv, rate) where {F}
    used = _cv_if_detected.(cv, exp.(-rate .* x))
    limits = detection.(rate, 1; check_args = false)
    return measured_concentration.(F, x, used, limits; check_args = false)
end
# `cv` is of all samples, so those that are detected vary less, as the zeros
# are part of it. This is EpiSewer's rule, with its smallest value.
_cv_if_detected(cv, missed) = sqrt(max(cv^2 * (1 - missed) - missed, 1.0e-5))
