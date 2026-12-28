@testitem "the default model scores what EpiSewer's Stan model does" begin
    using DistributionsInference: logdensity, to_logdensity
    using EpiSewer
    using JSON: JSON

    # Made-up data, with points and densities from EpiSewer's own Stan file:
    # see test/stan/README.md.
    saved = JSON.parsefile(
        joinpath(@__DIR__, "..", "stan", "default.json")
    )
    given = saved["data"]
    numbers(x) = Float64[v for v in x]
    data = sewer_data(
        [something(x, missing) for x in given["concentration"]],
        numbers(given["flow"])
    )
    assumptions = sewer_assumptions(;
        generation_dist = numbers(given["generation_dist"]),
        shedding_dist = numbers(given["shedding_dist"]),
        incubation_dist = numbers(given["incubation_dist"]),
        load_per_case = given["load_per_case"]
    )
    model = sewer_model(data, assumptions)
    problem = to_logdensity(
        model, data.samples; loglik = EpiSewer.loglik(model)
    )
    @test length(saved["points"]) == 6
    for point in saved["points"]
        density = logdensity(problem, numbers(point["x"]))
        @test density ≈ point["log_density"] rtol = 1.0e-10
    end
end
