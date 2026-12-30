@doc raw"""
    outliers_estimate(; scale = 2.0e-8, shape = 4)

Allow an extra load on any day, so that one high sample does not look like a
burst of infections.

This is EpiSewer's default, and is `outlier_load` from Wastewater, in units of
the average person's load.

# Keyword Arguments

- `scale`: the size of an ordinary day's extra load in people.
- `shape`: how heavy the upper tail is.

# Examples

```jldoctest
julia> using EpiSewer

julia> EpiSewer.outliers_estimate(shape = 3).settings.shape
3
```
"""
function outliers_estimate(; scale = 2.0e-8, shape = 4)
    return Choice(:outliers_estimate; scale, shape) do series
        extra = _each(outlier_load(; scale, shape), series.days)
        return Part(θ -> θ.extra, (; extra))
    end
end

@doc raw"""
    outliers_none()

Take every sample as it is.

# Examples

```jldoctest
julia> using EpiSewer

julia> EpiSewer.outliers_none()
outliers_none()
```
"""
outliers_none() =
    Choice(series -> Part(Returns(false), (;)), :outliers_none)

@doc raw"""
    sample_effects_estimate_matrix(design_matrix; effect = Normal(0, 1))

Estimate effects of the day a sample was taken on its concentration.

# Arguments

- `design_matrix`: a row for each day of the series and a column for each
  effect, which is on the log of the concentration.

# Keyword Arguments

- `effect`: the prior on each effect.

# Examples

```jldoctest
julia> using EpiSewer

julia> effects = EpiSewer.sample_effects_estimate_matrix([0.0 1.0; 1.0 0.0]);

julia> effects.name
:sample_effects_estimate_matrix
```
"""
function sample_effects_estimate_matrix(design_matrix; effect = Normal(0, 1))
    return Choice(:sample_effects_estimate_matrix; effect) do series
        size(design_matrix, 1) == series.days || throw(
            DimensionMismatch(
                "the design matrix needs a row for each of the " *
                    "$(series.days) days, got $(size(design_matrix, 1))"
            )
        )
        priors = (; effect = _each(effect, size(design_matrix, 2)))
        return Part(θ -> exp.(design_matrix * θ.effect), priors)
    end
end

@doc raw"""
    sample_effects_estimate_weekday(first_day; effect = Normal(0, 1))

Estimate an effect on the concentration for each day of the week but Sunday.

# Arguments

- `first_day`: the date of the first day of the series.

# Keyword Arguments

- `effect`: the prior on each effect, on the log of the concentration.

# Examples

```jldoctest
julia> using EpiSewer, Dates

julia> EpiSewer.sample_effects_estimate_weekday(Date(2022, 1, 1)).name
:sample_effects_estimate_weekday
```
"""
function sample_effects_estimate_weekday(first_day; effect = Normal(0, 1))
    return Choice(:sample_effects_estimate_weekday; first_day, effect) do series
        dates = first_day .+ Day.(0:(series.days - 1))
        design_matrix = Float64.(dayofweek.(dates) .== (1:6)')
        return sample_effects_estimate_matrix(design_matrix; effect)(series)
    end
end

@doc raw"""
    sample_effects_none()

Let the day of a sample make no difference.

# Examples

```jldoctest
julia> using EpiSewer

julia> EpiSewer.sample_effects_none()
sample_effects_none()
```
"""
sample_effects_none() =
    Choice(series -> Part(Returns(true), (;)), :sample_effects_none)
