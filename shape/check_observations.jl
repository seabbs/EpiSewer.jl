# Compares the log likelihood of each option in `observations.jl` with that of
# EpiSewer.jl, at the saved points. Prints the largest difference.
include("../test/ADFixtures/src/saved.jl")
include("observations.jl")
using DistributionsInference: observations
using Dates: Date, Day, dayofweek
using Statistics: mean

function difference(laws, name; data = identity)
    (; model, problem, points) = saved(name)
    samples = observations(problem)
    return maximum(points) do point
        values = EpiSewer.reconstruct_rows(model, point.x)
        (; days) = model.data
        x = EpiSewer.expected_series(
            model, name === :weekday ?
                merge(values, (; sample_effects = (; effect = zeros(6)))) : values
        ).concentration
        ours = sum(logpdf.(laws(x, values, days, samples), data(samples)))
        abs(ours - EpiSewer.default_loglik(model)(values, samples))
    end
end
at_least_one(xs) = filter(>(0), xs)
weekdays = Float64.(dayofweek.(Date(2025, 1, 1) .+ Day.(0:79)) .== (1:6)')
counts_of(samples) = round.(Int, 18_000 .* -expm1.(-samples .* 1.0e-5))
total = Int.(
    JSON.parsefile(joinpath(@__DIR__, "../test/stan/partitions.json"))["data"]["total"]
)

println(
    (;
        limit = difference(:growth) do x, θ, days, y
            detected_error(Gamma, x[days], θ.noise.cv, rate_at(60))
        end,
        weekday = difference(:weekday) do x, θ, days, y
            seen = with_effects(x, weekdays, θ.sample_effects.effect)
            detected_error(LogNormal, seen[days], θ.noise.cv, rate_at(60))
        end,
        truncated_normal = difference(:truncated_normal) do x, θ, days, y
            truncated_error(x[days], θ.noise.cv)
        end,
        constant_var = difference(:constant_var) do x, θ, days, y
            constant_variance(Gamma, x[days], θ.noise.cv, mean(at_least_one(y)))
        end,
        replicates = difference(:replicates) do x, θ, days, y
            sample = indexin(days, unique(days))
            shared = error_of.(θ.noise.pre_replicate_cv, θ.noise.sample)
            error(Gamma, x[days] .* shared[sample], θ.noise.cv)
        end,
        composite = difference(:composite) do x, θ, days, y
            error(Gamma, mixed(x, 3)[days], θ.noise.cv)
        end,
        dPCR = difference(:dPCR; data = counts_of) do x, θ, days, y
            positives(x[days], θ.noise.cv, θ.noise.error, 18_000, 1.0e-5)
        end,
        partitions = difference(:partitions) do x, θ, days, y
            positives(x[days], θ.noise.cv, θ.noise.error, total, 1.0e-5)
        end,
        dPCR_params = difference(:dPCR_params) do x, θ, days, y
            digital_pcr_error(x[days], θ.noise)
        end,
    )
)
