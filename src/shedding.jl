struct LoadVariation end
function (::LoadVariation)(θ, infections)
    people = total_load.(infections, θ.cv; check_args = false)
    return _softplus.(mean.(people) .+ θ.z .* std.(people), 10)
end

@doc raw"""
    load_variation_estimate(days; cv = 1.0)

Let people shed more or less than the average in total.

The law is `total_load` from Wastewater.
As EpiSewer does for all but a few infections, its mean and standard deviation
are used with a normal draw, which samplers handle well, kept above 0 by a
softplus.

# Arguments

- `days`: the number of days with a load.
  [`sewer_model`](@ref) supplies it.

# Keyword Arguments

- `cv`: the coefficient of variation between people, or a prior for it.

# Examples

```jldoctest
julia> using EpiSewer

julia> variation = EpiSewer.load_variation_estimate(2);

julia> values = (; cv = 1.0, z = [0.0, 1.0]);

julia> round.(variation(values, [100.0, 100.0]))
2-element Vector{Float64}:
 100.0
 110.0
```
"""
function load_variation_estimate(days; cv = 1.0)
    return Part(
        LoadVariation(), (; cv, z = product_distribution(_normals(days)))
    )
end

struct NoVariation end
(::NoVariation)(θ, infections) = infections

@doc raw"""
    load_variation_none(days)

Let everyone shed the same in total.

# Arguments

- `days`: the number of days with a load, which makes no difference here.

# Examples

```jldoctest
julia> using EpiSewer

julia> EpiSewer.load_variation_none(2)((;), [10.0, 12.0])
2-element Vector{Float64}:
 10.0
 12.0
```
"""
load_variation_none(days) = Part(NoVariation(), (;))

@doc raw"""
    load_per_case_calibrate(data, cases; keywords...)

Work out the load of one person from the samples and case counts.

This is `calibrated_load` from Wastewater, which takes the keywords, such as
`ascertainment`.
EpiSewer rounds the result to two significant figures, as
`round(load; sigdigits = 2)` does.

# Arguments

- `data`: from [`sewer_data`](@ref).
- `cases`: the reported cases on every day of the series.

# Examples

```jldoctest
julia> using EpiSewer

julia> data = EpiSewer.sewer_data([200.0, missing, 400.0], fill(1.0e11, 3));

julia> EpiSewer.load_per_case_calibrate(data, [100, 150, 200]; lags = 0:0)
2.0e11
```
"""
function load_per_case_calibrate(data, cases; keywords...)
    return calibrated_load(
        data.samples .* data.flow[data.days], cases; data.days, keywords...
    )
end
