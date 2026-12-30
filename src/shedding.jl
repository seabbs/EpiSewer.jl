@doc raw"""
    load_variation_estimate(; cv = 1.0)

Let people shed more or less than the average in total.

The law is `total_load` from Wastewater.
Its mean and standard deviation are used with a normal draw, which samplers
handle well, kept above 0 by a softplus.
On days with few infections this can differ from EpiSewer.

# Keyword Arguments

- `cv`: the coefficient of variation between people, or a prior for it.

# Examples

```jldoctest
julia> using EpiSewer

julia> EpiSewer.load_variation_estimate(cv = 0.5)
load_variation_estimate(cv = 0.5)
```
"""
function load_variation_estimate(; cv = 1.0)
    return Choice(:load_variation_estimate; cv) do series
        priors = (; cv, z = _normals(series.load_days))
        ahead(rng, θ, infections) =
            rand.(rng, total_load.(infections, θ.cv; check_args = false))
        return Part(priors; ahead) do θ, infections
            people = total_load.(infections, θ.cv; check_args = false)
            _softplus.(mean.(people) .+ θ.z .* std.(people), 10)
        end
    end
end

@doc raw"""
    load_variation_none()

Let everyone shed the same in total.

# Examples

```jldoctest
julia> using EpiSewer

julia> EpiSewer.load_variation_none()
load_variation_none()
```
"""
load_variation_none() = Choice(:load_variation_none) do series
    ahead(rng, θ, infections) = infections
    return Part((θ, infections) -> infections, (;); ahead)
end

@doc raw"""
    load_per_case_calibrate(data, cases; keywords...)

Work out the load of one person from the samples and case counts.

This is `calibrated_load` from Wastewater.
The result is not rounded; `round(load; sigdigits = 2)` keeps two significant
figures, for a value like the one EpiSewer reports.

# Arguments

- `data`: from [`sewer_data`](@ref).
- `cases`: the reported cases on every day of the series.

# Keyword Arguments

- `keywords`: those of `calibrated_load`, such as `ascertainment` and `lags`.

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
