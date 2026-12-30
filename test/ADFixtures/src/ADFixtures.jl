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
using ComposableRecurrences: Convolution
using DifferentiationInterface: DifferentiationInterface
import DifferentiationInterfaceTest as DIT
using DistributionsInference: logdensity
import ForwardDiff, ReverseDiff, Enzyme, Mooncake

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

include("saved.jl")

# The log density of a model, with the model held as data.
struct Density{P} <: Function
    problem::P
    # What each value is divided by: `sums * θ + ones`. The weights of each
    # window of a changepoint are divided by their sum, as a finite difference
    # in one of them would otherwise leave the range of their prior.
    sums::Matrix{Float64}
    ones::Vector{Float64}
end
(density::Density)(θ) =
    logdensity(density.problem, θ ./ (density.sums * θ .+ density.ones))

function Density(problem, model)
    rows = parameter_rows(model)
    n = sum(row -> length(row.value), rows)
    sums, ones, at = zeros(n, n), fill(1.0, n), 1
    for row in rows
        if row.name === Symbol("R.delay")
            days = size(row.value, 1)
            for window in Iterators.partition(eachindex(row.value), days)
                these = window .+ (at - 1)
                sums[these, these] .= 1
                ones[these] .= 0
            end
        end
        at += length(row.value)
    end
    return Density(problem, sums, ones)
end

@doc raw"""
    scenarios(; with_reference = false, category = :marginal)

The AD gradient scenarios, one for each option that is compared with EpiSewer's
Stan model, two with reported cases, and one of the cases alone.
Each is a `DIT.Scenario{:gradient, :out}` whose `res1` carries a ForwardDiff
reference when `with_reference = true`.
"""
function scenarios(; with_reference::Bool = false, category::Symbol = :marginal)
    out = DIT.Scenario{:gradient, :out}[]
    category === :marginal || return out
    for name in keys(CHOICES)
        (; model, problem, points) = saved(name)
        push!(
            out,
            _scenario(
                Density(problem, model), points[2].x;
                name = string(name), with_reference
            )
        )
    end
    for (name, by_date) in CASES
        (; model, problem, xs) = saved_cases(; by_date)
        push!(
            out, _scenario(Density(problem, model), xs[2]; name, with_reference)
        )
    end
    push!(
        out, _scenario(
            _cases_alone, CASES_ALONE[1]; name = "cases_alone", with_reference
        )
    )
    return out
end

# Reported cases with no wastewater model: the log ascertainment, the log
# overdispersion and the log infections.
function _cases_alone(θ)
    delay = Convolution([0.2, 0.5, 0.3])
    expected = EpiSewer._expected_cases(
        exp.(θ[3:end]), delay, exp(θ[1]); lead = 2
    )
    return EpiSewer._cases_logpdf(expected, exp(θ[2]), [30, 42, 0, 61, 75])
end
const CASES_ALONE = [
    [log(share); log(0.1); [log(80.0 + 10t) for t in 1:7]]
        for share in (0.3, 0.5, 0.7)
]
const CASES = ("cases" => false, "cases_by_date" => true)

@doc raw"""
    benchmark_scenario_names()

The options that the documentation times: the default, one that takes a
recursion for the reproduction number, one that counts partitions, and one with
reported cases.
"""
benchmark_scenario_names() = ["default", "ets", "dPCR", "cases"]

@doc raw"""
    replay_points()

Where a compiled tape is replayed: parameter values must stay in range, so
these are the other points saved with the densities.
"""
function replay_points()
    points = Dict(
        string(name) => [p.x for p in saved(name).points[[1, 4]]]
            for name in keys(CHOICES)
    )
    for (name, by_date) in CASES
        points[name] = saved_cases(; by_date).xs[[1, 4]]
    end
    points["cases_alone"] = CASES_ALONE[2:3]
    return points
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
