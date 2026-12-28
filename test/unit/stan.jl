@testitem "every option scores what EpiSewer's Stan model does" begin
    include(joinpath(@__DIR__, "..", "ADFixtures", "src", "saved.jl"))
    using DistributionsInference: logdensity, observations

    # What EpiSewer's formula for the error of digital PCR adds to our density:
    # it takes the first terms of an exponential, averaged over the error before
    # the machine, and PolymeraseChainReaction the exponential itself.
    function added(model, samples, x)
        values = reconstruct_rows(model, x)
        (; cv, volume) = values.noise
        (; concentration) = EpiSewer.expected_series(model, values)
        expected = concentration[model.data.days]
        ours = model.parts.noise(values.noise, expected)
        copies = ours.expected .* volume
        ratio = (copies .+ copies .^ 2 .* (1 + cv^2) ./ 2) ./ expm1.(copies)
        theirs = EpiSewer.Measured(
            ours.family, ours.expected,
            sqrt.(cv^2 .+ (ours.cv .^ 2 .- cv^2) .* ratio),
            ours.partition_volume
        )
        rate = ours.partition_volume
        return EpiSewer._score(theirs, rate, samples) -
            EpiSewer._score(ours, rate, samples)
    end

    @testset "$name" for name in keys(CHOICES)
        (; model, problem, points) = saved(name)
        @test length(points) == 4
        for (; x, density) in points
            extra = name === :dPCR_params ?
                added(model, observations(problem), x) : 0.0
            @test logdensity(problem, x) + extra ≈ density atol = 1.0e-7
            # The formulas themselves are close.
            @test abs(extra) < 0.01
        end
    end
end
