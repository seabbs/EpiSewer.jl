@doc raw"""
One step of a wastewater model for a series of a given length: what it does,
and the priors of its parameters.

`build` is called with the parameter values, as a named tuple, and with what
the step needs.
`priors` has one entry for each parameter.
A distribution marks a parameter to estimate and a number holds it fixed, and
an entry can be a named tuple of these.
A [`Given`](@ref EpiSewer.Given) marks a parameter whose prior depends on the
others, which `extra` scores.
`ahead` continues a step after the last day, for [`forecast`](@ref
EpiSewer.forecast), and is `nothing` where a forecast does not need it.

# Examples

```jldoctest
julia> using EpiSewer

julia> double = EpiSewer.Part((θ, x) -> θ.a .* x, (; a = 2.0));

julia> double((; a = 2.0), [1.0, 3.0])
2-element Vector{Float64}:
 2.0
 6.0
```
"""
struct Part{B, P <: NamedTuple, E, A}
    "What the step does, called with the values of its parameters."
    build::B
    "The prior or the fixed value of each parameter."
    priors::P
    "The log density of the parameters whose prior depends on the others."
    extra::E
    "How the step goes on after the last day."
    ahead::A
end
Part(build, priors::NamedTuple, extra = Returns(false); ahead = nothing) =
    Part(build, priors, extra, ahead)

(part::Part)(θ, args...) = part.build(θ, args...)

@doc raw"""
A choice for one step of a wastewater model, such as
[`R_estimate_gp`](@ref EpiSewer.R_estimate_gp) returns.

It has a `name`, the `settings` it was made with, and `size`, a function that
makes the [`Part`](@ref EpiSewer.Part) for a series.
[`sewer_model`](@ref) calls it with a named tuple of the lengths and the data,
so a user never gives them:

- `horizon`: the days that can be forecast after those of the data.
- `days`: the days of the data, and `load_days` and `R_days`, those with a load
  and with a reproduction number, which start earlier.
- `seeding_days`: the days before the renewal equation starts.
- `partial_days` and `partial_generation`: how recent an infection is when 90%
  of it has not yet reached the sewer, and when 90% of those it causes have not
  yet happened.
- `start`: a prior on the log of the infections on the first day.
- `data` and `assumptions`: as given to [`sewer_model`](@ref).

# Examples

```jldoctest
julia> using EpiSewer

julia> EpiSewer.R_estimate_rw(start = 1.0).name
:R_estimate_rw
```
"""
struct Choice{F, S <: NamedTuple}
    "The name of the option."
    name::Symbol
    "What it was made with."
    settings::S
    "The function from a series to a [`Part`](@ref EpiSewer.Part)."
    size::F
end
Choice(size, name::Symbol; settings...) = Choice(name, values(settings), size)
(choice::Choice)(series) = choice.size(series)

function Base.show(io::IO, choice::Choice)
    settings = ("$key = $value" for (key, value) in pairs(choice.settings))
    return print(io, choice.name, "(", join(settings, ", "), ")")
end

# The log density that the parts add for parameters that depend on others.
_extra(parts::NamedTuple, θ::NamedTuple) = _extra(Tuple(parts), Tuple(θ))
_extra(::Tuple{}, ::Tuple{}) = false
function _extra(parts::Tuple, θ::Tuple)
    return first(parts).extra(first(θ)) +
        _extra(Base.tail(parts), Base.tail(θ))
end
