struct MeasurementNoise{L}
    limit::L
end
function (noise::MeasurementNoise)(θ, concentration)
    return _measured.(concentration, θ.cv, Ref(noise.limit))
end
_measured(x, cv, ::Nothing) = measured_concentration(x, cv; check_args = false)
_measured(x, cv, limit) =
    measured_concentration(x, cv, limit; check_args = false)

@doc raw"""
    noise_estimate(; cv, limit = LOD_none())

Estimate the error of a measurement as a share of the concentration.

This is EpiSewer's default, and is `measured_concentration` from
PolymeraseChainReaction.

# Keyword Arguments

- `cv`: the coefficient of variation, or a prior for it; by default a normal
  with mean 0 and standard deviation 1, above 0.
- `limit`: the limit of detection, such as
  [`LOD_assume`](@ref EpiSewer.LOD_assume).

# Examples

```jldoctest
julia> using EpiSewer, Distributions

julia> noise = EpiSewer.noise_estimate(cv = 0.3);

julia> mean.(noise((; cv = 0.3), [200.0, 400.0]))
2-element Vector{Float64}:
 200.0
 400.0
```
"""
function noise_estimate(; cv = _positive(0, 1), limit = LOD_none())
    return Part(MeasurementNoise(limit), (; cv))
end

@doc raw"""
    LOD_none()

Take a concentration of 0 as an error, and not as a sample below the limit.

# Examples

```jldoctest
julia> using EpiSewer

julia> EpiSewer.LOD_none() === nothing
true
```
"""
LOD_none() = nothing

@doc raw"""
    LOD_assume(limit; probability = 0.95)

Report 0 for samples in which nothing was detected.

This is `detection` from PolymeraseChainReaction, where a sample at the `limit`
is detected with the given `probability`.

# Arguments

- `limit`: the limit of detection, in the unit of the concentration.

# Keyword Arguments

- `probability`: the share of samples detected at the limit.

# Examples

```jldoctest
julia> using EpiSewer, Distributions

julia> noise = EpiSewer.noise_estimate(limit = EpiSewer.LOD_assume(100.0));

julia> law = only(noise((; cv = 0.3), [100.0]));

julia> round(pdf(law, 0); digits = 3)
0.05
```
"""
LOD_assume(limit; probability = 0.95) = detection(limit; probability)
