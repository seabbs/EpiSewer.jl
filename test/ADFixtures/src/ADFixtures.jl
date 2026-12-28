# PACKAGE-OWNED — scaffold writes this once and never overwrites it.
#
# AD-fixture registry implementing the EpiAwarePackageTools `ADRegistry`
# contract: scenarios (each with a ForwardDiff reference), a backend list,
# and broken/skip bookkeeping, consumed by the shared harness
# (`test/ad/setup.jl`). Each scenario is the log density of a whole model, with
# every parameter estimated at once.
module ADFixtures

using ADTypes: AutoForwardDiff, AutoReverseDiff, AutoEnzyme, AutoMooncake,
    AutoMooncakeForward
using DifferentiationInterface: DifferentiationInterface
import DifferentiationInterfaceTest as DIT
using DistributionsInference: logdensity, to_logdensity
import ForwardDiff, ReverseDiff, Enzyme, Mooncake
using EpiSewer: EpiSewer, sewer_assumptions, sewer_data, sewer_model
using JSON: JSON

export scenarios, backends, broken_scenario_names,
    backend_broken_scenarios, backend_skip_scenarios,
    reference_skip_scenarios, replay_points

# ForwardDiff reference gradient for a scenario function.
function _reference(f, θ, contexts)
    return DifferentiationInterface.gradient(
        f, AutoForwardDiff(), θ, contexts...
    )
end

# A scenario with its reference, when one is asked for.
function _scenario(f, θ, contexts...; name, with_reference)
    res1 = with_reference ? _reference(f, θ, contexts) : nothing
    return DIT.Scenario{:gradient, :out}(f, θ, contexts...; name, res1)
end

# The data, assumptions and parameter values saved with a density from
# EpiSewer's Stan model.
function _saved(name)
    file = joinpath(@__DIR__, "..", "..", "stan", name * ".json")
    saved = JSON.parsefile(file)
    data = saved["data"]
    numbers(x) = Float64[v for v in x]
    concentration = Union{Missing, Float64}[
        something(x, missing) for x in data["concentration"]
    ]
    assumptions = sewer_assumptions(;
        generation_dist = numbers(data["generation_dist"]),
        shedding_dist = numbers(data["shedding_dist"]),
        incubation_dist = numbers(data["incubation_dist"]),
        load_per_case = Float64(data["load_per_case"])
    )
    return sewer_data(concentration, numbers(data["flow"])), assumptions,
        [numbers(p["x"]) for p in saved["points"]]
end

# The log density of a model, with the model held as data.
struct Density{P} <: Function
    problem::P
end
(density::Density)(θ) = logdensity(density.problem, θ)

function _problem(name; choices...)
    data, assumptions, points = _saved(name)
    model = sewer_model(data, assumptions; choices...)
    problem = to_logdensity(
        model, data.samples; loglik = EpiSewer.loglik(model)
    )
    return problem, points
end

# Without a prior that depends on others, and with a limit of detection.
function _simple()
    problem, points = _problem(
        "default"; infection_noise = EpiSewer.infection_noise_none(),
        load_variation = EpiSewer.load_variation_none,
        outliers = EpiSewer.outliers_none,
        noise = EpiSewer.noise_estimate(; limit = EpiSewer.LOD_assume(100.0))
    )
    # The Gaussian processes, the seeding and the error, which come before and
    # after the values of the choices left out.
    θ = points[2]
    return problem, [θ[1:46]; θ[212]]
end

@doc raw"""
    scenarios(; with_reference = false, category = :marginal)

The AD gradient scenarios. Each is a `DIT.Scenario{:gradient, :out}` whose
`res1` carries a ForwardDiff reference when `with_reference = true`.
"""
function scenarios(; with_reference::Bool = false, category::Symbol = :marginal)
    out = DIT.Scenario{:gradient, :out}[]
    category === :marginal || return out
    default, points = _problem("default")
    simple, θ = _simple()
    push!(
        out,
        _scenario(
            Density(default), points[2]; name = "default model", with_reference
        ),
        _scenario(
            Density(simple), θ;
            name = "infections without noise and a limit of detection",
            with_reference
        )
    )
    return out
end

@doc raw"""
    replay_points()

Where a compiled tape is replayed: parameter values must stay in range, so
these are the other points saved with the densities.
"""
function replay_points()
    _, points = _problem("default")
    _, θ = _simple()
    return Dict(
        "default model" => [points[1], points[4]],
        "infections without noise and a limit of detection" =>
            [[points[1][1:46]; points[1][212]], θ .* 1.01]
    )
end

@doc raw"""
    backends()

The AD backends to test, as `(; name, backend)` named tuples.
"""
function backends()
    return [
        (name = "ForwardDiff", backend = AutoForwardDiff()),
        (
            name = "ReverseDiff (tape)",
            backend = AutoReverseDiff(compile = false),
        ),
        (
            name = "ReverseDiff (compiled)",
            backend = AutoReverseDiff(compile = true),
        ),
        # The model is data, so the function has no derivative of its own.
        (
            name = "Enzyme forward",
            backend = AutoEnzyme(
                mode = Enzyme.Forward, function_annotation = Enzyme.Const
            ),
        ),
        (
            name = "Enzyme reverse",
            backend = AutoEnzyme(
                mode = Enzyme.Reverse, function_annotation = Enzyme.Const
            ),
        ),
        (name = "Mooncake reverse", backend = AutoMooncake(config = nothing)),
        (name = "Mooncake forward", backend = AutoMooncakeForward()),
    ]
end

@doc raw"""
Scenarios broken on every backend, as `name => reason`.
"""
broken_scenario_names() = Dict{String, String}()

@doc raw"""
Per-backend broken scenarios, as `backend => Dict(scenario => reason)`.
"""
backend_broken_scenarios() = Dict{String, Dict{String, String}}()

@doc raw"""
Per-backend scenarios too unstable to run at all, in the same shape.
"""
backend_skip_scenarios() = Dict{String, Dict{String, String}}()

@doc raw"""
Scenarios whose ForwardDiff reference is not cross-checked against finite
differences, as `name => reason`.
"""
reference_skip_scenarios() = Dict{String, String}()

end # module ADFixtures
