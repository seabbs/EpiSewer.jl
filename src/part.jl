@doc raw"""
One choice in a wastewater model: what it does, and the priors of its
parameters.

`build` is called with the parameter values, as a named tuple, and with what
the step needs.
`priors` has one entry for each parameter.
A distribution marks a parameter to estimate and a number holds it fixed, and
an entry can be a named tuple of these.
A [`Given`](@ref EpiSewer.Given) marks a parameter whose prior depends on the
others, which `extra` scores.

The option functions, such as
[`R_estimate_gp`](@ref EpiSewer.R_estimate_gp), return one.

# Examples

```jldoctest
julia> using EpiSewer, Distributions

julia> noise = EpiSewer.noise_estimate(cv = 0.3);

julia> noise.priors
(cv = 0.3,)
```
"""
struct Part{B, P <: NamedTuple, E}
    "What the step does, called with the values of its parameters."
    build::B
    "The prior or the fixed value of each parameter."
    priors::P
    "The log density of the parameters whose prior depends on the others."
    extra::E
end
Part(build, priors) = Part(build, priors, _nothing_extra)
_nothing_extra(θ) = false

(part::Part)(θ, args...) = part.build(θ, args...)

Base.show(io::IO, part::Part) =
    print(io, nameof(typeof(part.build)), part.priors)

@doc raw"""
A parameter whose prior depends on other parameters, with a `value` to start
from and the range it lies in, its `support`.

# Examples

```jldoctest
julia> using EpiSewer

julia> EpiSewer.Given([10.0, 12.0], (0.0, Inf)).support
(0.0, Inf)
```
"""
struct Given{V}
    "A value inside the range, which also gives the size."
    value::V
    "The lower and upper bound."
    support::Tuple{Float64, Float64}
end
Given(value) = Given(value, (-Inf, Inf))

# --- Rows for DistributionsInference -----------------------------------------
#
# The parameters are a nested named tuple of numbers and arrays, in the same
# shape as the priors.

# A value to start from.
_start(prior::UnivariateDistribution) = float(median(prior))
_start(prior::Distribution) = map(_start, _elements(prior))
# A product of normals is one of these.
_start(prior::AbstractMvNormal) = collect(mean(prior))
_start(given::Given) = given.value
_start(fixed) = fixed
_start(priors::NamedTuple) = map(_start, priors)

_elements(d::Distributions.ProductDistribution) = collect(d.dists)
_elements(d::Distributions.Product) = collect(d.v)

function _rows!(rows, name, priors::NamedTuple, values::NamedTuple)
    for key in keys(priors)
        inner = isempty(name) ? string(key) : string(name, ".", key)
        _rows!(rows, inner, priors[key], values[key])
    end
    return rows
end
function _rows!(rows, name, prior::Distribution, value)
    support = _support(prior)
    return push!(rows, (; name = Symbol(name), value, prior, support))
end
function _rows!(rows, name, given::Given, value)
    row = (;
        name = Symbol(name), value, prior = nothing, support = given.support,
    )
    return push!(rows, row)
end
_rows!(rows, name, fixed, value) = rows

_support(d::UnivariateDistribution) = float.(extrema(d))
_support(d::Distribution) = _support(first(_elements(d)))
_support(::AbstractMvNormal) = (-Inf, Inf)

# The values with the estimated ones taken in order from `x`, from `at` on,
# and the next position.
function _take(priors::NamedTuple{K}, values::NamedTuple, x, at) where {K}
    taken, at = _take_each(Tuple(priors), Tuple(values), x, at)
    return NamedTuple{K}(taken), at
end
_take_each(::Tuple{}, ::Tuple{}, x, at) = (), at
function _take_each(priors::Tuple, values::Tuple, x, at)
    one, at = _take(first(priors), first(values), x, at)
    rest, at = _take_each(Base.tail(priors), Base.tail(values), x, at)
    return (one, rest...), at
end
_take(::Union{Distribution, Given}, ::Real, x, at) = x[at], at + 1
function _take(::Union{Distribution, Given}, value::AbstractArray, x, at)
    n = length(value)
    return x[at:(at + n - 1)], at + n
end
_take(fixed, value, x, at) = value, at

_extra(parts::NamedTuple, θ::NamedTuple) = _extra(Tuple(parts), Tuple(θ))
_extra(::Tuple{}, ::Tuple{}) = false
function _extra(parts::Tuple, θ::Tuple)
    return first(parts).extra(first(θ)) +
        _extra(Base.tail(parts), Base.tail(θ))
end
