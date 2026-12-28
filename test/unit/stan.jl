@testitem "every option scores what EpiSewer's Stan model does" begin
    include(joinpath(@__DIR__, "..", "ADFixtures", "src", "saved.jl"))
    using DistributionsInference: logdensity

    # EpiSewer averages the digital PCR error over the error before it, which
    # PolymeraseChainReaction leaves out.
    close(name) = name === :dPCR_params ? 0.01 : 1.0e-7
    @testset "$name" for name in keys(CHOICES)
        (; problem, points) = saved(name)
        @test length(points) == 4
        for (; x, density) in points
            @test logdensity(problem, x) ≈ density atol = close(name)
        end
    end
end
