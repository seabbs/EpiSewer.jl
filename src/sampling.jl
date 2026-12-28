struct Outliers end
(::Outliers)(θ) = θ.extra

@doc raw"""
    outliers_estimate(days; scale = 2.0e-8, shape = 4)

Allow an extra load on any day, so that one high sample does not look like a
burst of infections.

This is EpiSewer's default, and is `outlier_load` from Wastewater, in units of
the average person's load.

# Arguments

- `days`: the number of days in the series.
  [`sewer_model`](@ref) supplies it.

# Keyword Arguments

- `scale`: the size of an ordinary day's extra load in people.
- `shape`: how heavy the upper tail is.

# Examples

```jldoctest
julia> using EpiSewer

julia> length(EpiSewer.outliers_estimate(80).priors.extra)
80
```
"""
function outliers_estimate(days; scale = 2.0e-8, shape = 4)
    # A `Fill`, for which Wren and Turing transform the whole vector at once.
    each = Fill(outlier_load(; scale, shape), days)
    return Part(Outliers(), (; extra = product_distribution(each)))
end

struct NoOutliers end
(::NoOutliers)(θ) = false

@doc raw"""
    outliers_none(days)

Take every sample as it is.

# Arguments

- `days`: the number of days in the series, which makes no difference here.

# Examples

```jldoctest
julia> using EpiSewer

julia> EpiSewer.outliers_none(80).priors
NamedTuple()
```
"""
outliers_none(days) = Part(NoOutliers(), (;))
