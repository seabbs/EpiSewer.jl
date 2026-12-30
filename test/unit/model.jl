@testsnippet Series begin
    using Distributions, DistributionsInference, EpiSewer, Statistics
    using EpiSewer: expected_series

    flow = [1.0e11 * (1 + 0.2 * sin(t)) for t in 1:30]
    concentration = [
        t % 3 == 0 ? missing : 300.0 * exp(0.03 * t) for t in 1:30
    ]
    data = sewer_data(concentration, flow)
    delays = (;
        generation_dist = [0.2, 0.5, 0.3], shedding_dist = [0.2, 0.5, 0.2, 0.1],
        incubation_dist = [0.3, 0.7],
    )
    assumptions = sewer_assumptions(; delays..., load_per_case = 1.0e11)
    quiet = (;
        infection_noise = EpiSewer.infection_noise_none(),
        load_variation = EpiSewer.load_variation_none(),
        outliers = EpiSewer.outliers_none(),
    )
end

@testitem "the expected concentration matches one written by hand" setup = [Series] begin
    residence_dist = [0.6, 0.4]
    model = sewer_model(
        data,
        sewer_assumptions(; delays..., residence_dist, load_per_case = 1.0e11);
        quiet...
    )
    (; R, seeds, infections, concentration) = expected_series(model)
    # 3 days of seeding, then the renewal equation.
    lead = 3 + 1 + 1
    @test length(infections) == 30 + lead == length(R) + 3
    @test infections[1:3] == seeds
    lagged(series, delay, t, first) = sum(
        delay[i] * series[t - i + 1 - first] for i in eachindex(delay)
    )
    @test all(4:35) do t
        infections[t] ≈ R[t - 3] * lagged(
            infections, delays.generation_dist, t, 1
        )
    end
    all_delays = zeros(6)
    for (i, a) in enumerate(delays.incubation_dist),
            (j, b) in enumerate(delays.shedding_dist),
            (k, c) in enumerate(residence_dist)

        all_delays[i + j + k - 2] += a * b * c
    end
    by_hand = [
        1.0e11 * lagged(infections, all_delays, t + lead, 0) / flow[t]
            for t in 1:30
    ]
    @test concentration ≈ by_hand
end

@testitem "the likelihood is that of the samples taken" setup = [Series] begin
    using PolymeraseChainReaction: measured_concentration

    model = sewer_model(
        data, assumptions; quiet..., noise = EpiSewer.noise_estimate(cv = 0.3)
    )
    (; concentration) = expected_series(model)
    days = findall(t -> t % 3 != 0, 1:30)
    @test data.days == days
    laws = measured_concentration.(concentration[days], 0.3)
    @test EpiSewer.default_loglik(model)(model.values, data.samples) ≈
        sum(logpdf.(laws, data.samples))
end

@testitem "a distribution is estimated and a number is fixed" setup = [Series] begin
    rows = parameter_rows(sewer_model(data, assumptions))
    names = [string(row.name) for row in rows]
    @test "load_variation.cv" ∉ names
    @test "R.intercept" ∉ names
    # The infections are one row, and their prior depends on the others.
    infections = only(row for row in rows if row.name == :infections)
    @test length(infections.value) == 34
    @test infections.prior === nothing

    settings = (;
        R = EpiSewer.R_estimate_gp(intercept = Normal(1, 0.1)),
        load_variation = EpiSewer.load_variation_estimate(
            cv = truncated(Normal(1, 0.1); lower = 0)
        ),
        noise = EpiSewer.noise_estimate(cv = 0.3),
    )
    model = sewer_model(data, assumptions; settings...)
    names = [string(row.name) for row in parameter_rows(model)]
    @test "load_variation.cv" in names
    @test "R.intercept" in names
    @test "noise.cv" ∉ names
end

@testitem "values come back in the order of the rows" setup = [Series] begin
    using DistributionsInference: from_inference, to_logdensity

    model = sewer_model(data, assumptions)
    problem = to_logdensity(model, data.samples)
    x = reduce(vcat, [row.value for row in parameter_rows(model)])
    values = from_inference(problem, x)
    @test values == model.values
    @test @inferred(EpiSewer.reconstruct_rows(model, x)) == model.values
    @test expected_series(model, values).R == expected_series(model).R
end

@testitem "impossible values score -Inf" setup = [Series] begin
    using DistributionsInference: logdensity, to_logdensity

    model = sewer_model(data, assumptions)
    problem = to_logdensity(model, data.samples)
    x = reduce(vcat, [row.value for row in parameter_rows(model)])
    @test isfinite(logdensity(problem, x))
    n = length(x)
    for (at, value) in ((1, -1.0), (2, -0.1), (n, -5.0), (n, NaN))
        @test logdensity(problem, setindex!(copy(x), value, at)) == -Inf
    end
end

@testitem "zeros need a limit of detection" setup = [Series] begin
    zeros_in = sewer_data([0.0; concentration[2:end]], flow)
    scored(LOD) = begin
        model = sewer_model(zeros_in, assumptions; quiet..., LOD)
        EpiSewer.default_loglik(model)(model.values, zeros_in.samples)
    end
    @test scored(EpiSewer.LOD_none()) == -Inf
    @test isfinite(scored(EpiSewer.LOD_assume(100.0)))
end

@testitem "a sample of 0 is impossible without a limit" setup = [Series] begin
    zeros_in = sewer_data([0.0; concentration[2:end]], flow)
    scored(noise) = begin
        model = sewer_model(zeros_in, assumptions; quiet..., noise)
        EpiSewer.default_loglik(model)(model.values, zeros_in.samples)
    end
    # The gamma has an infinite density at 0 when its `cv` is above 1.
    @testset for cv in (0.5, 1.0, 2.0)
        @test scored(EpiSewer.noise_estimate(; cv)) == -Inf
        @test scored(EpiSewer.noise_estimate_constant_var(; cv)) == -Inf
    end
    # These allow an exact 0.
    @testset for distribution in (Normal, :truncated_normal)
        noise = EpiSewer.noise_estimate(; distribution, cv = 0.5)
        @test isfinite(scored(noise))
    end
end

@testitem "options that would be ignored are refused" setup = [Series] begin
    counts = [ismissing(x) ? missing : 200 for x in concentration]
    taken = sewer_data(counts, flow)
    partitions = EpiSewer.concentrations_observe_partitions(
        fill(27_000, length(taken.samples))
    )
    build(data; options...) = sewer_model(data, assumptions; options...)
    @testset for noise in (
            EpiSewer.noise_estimate(), EpiSewer.noise_estimate_dPCR_params(),
        )
        @test_throws "partitions need" build(
            taken; concentrations = partitions, noise
        )
    end
    dPCR = EpiSewer.noise_estimate_dPCR()
    @test build(taken; concentrations = partitions, noise = dPCR) isa
        EpiSewer.SewerModel

    @test_throws "LOD_assume has no effect" build(
        data; noise = dPCR, LOD = EpiSewer.LOD_assume(100.0)
    )
    LOD = EpiSewer.LOD_estimate_dPCR()
    @testset for noise in (
            EpiSewer.noise_estimate(), EpiSewer.noise_estimate_constant_var(),
        )
        @test_throws "LOD_estimate_dPCR needs" build(data; noise, LOD)
    end
    @testset for noise in (dPCR, EpiSewer.noise_estimate_dPCR_params())
        @test build(data; noise, LOD) isa EpiSewer.SewerModel
    end
end

@testitem "no replicate is mixed from before the series" setup = [Series] begin
    late = [missing; missing; collect(concentration)[3:end]]
    concentrations = EpiSewer.concentrations_observe(composite_window = 3)
    # The second replicate has a sample on day 1 and the first does not.
    @test_throws "leave it out" sewer_model(
        sewer_data([late concentration], flow), assumptions; concentrations
    )
    @test sewer_model(
        sewer_data([late late], flow), assumptions; concentrations
    ) isa EpiSewer.SewerModel
end

@testitem "options say what they were made with" begin
    using EpiSewer

    walk = EpiSewer.R_estimate_rw(start = 1.0, sd = 0.1, sd_change = 0.0)
    @test sprint(show, walk) == "R_estimate_rw(start = 1.0, sd = 0.1, " *
        "sd_change = 0.0, sd_change_distance = 182)"
    @test sprint(show, EpiSewer.outliers_none()) == "outliers_none()"
end

@testitem "the renewal equation waits for three detected samples" setup = [Series] begin
    late = Union{Missing, Float64}[0, 0, missing, 0, 0, 0, missing]
    late = [late; fill(300.0, 23)]
    days(seeding) = length(
        expected_series(
            sewer_model(
                sewer_data(late, flow), assumptions; quiet..., seeding,
                LOD = EpiSewer.LOD_assume(100.0)
            )
        ).seeds
    )
    @test days(EpiSewer.seeding_estimate_rw()) == 7
    @test days(EpiSewer.seeding_estimate_rw(extend = false)) == 3
end

@testitem "the prior on changepoints is close to EpiSewer's" begin
    using Distributions, EpiSewer, JSON

    saved = JSON.parsefile(joinpath(@__DIR__, "..", "stan", "piecewise.json"))
    prior = EpiSewer.changepoint_timing(
        EpiSewer.Changepoints(61; every = 14, min_distance = 7)
    )
    for (ours, theirs) in zip(prior.dists, saved["data"]["timing"])
        # The root finder of R stops early.
        @test ours.alpha ≈ theirs atol = 1.0e-4
    end
end

@testitem "options that do not go together say so" setup = [Series] begin
    counts = EpiSewer.concentrations_observe_partitions(fill(20_000, 20))
    build(; choices...) = sewer_model(data, assumptions; choices...)
    @test_throws "noise_estimate_dPCR()" build(concentrations = counts)
    dPCR = EpiSewer.noise_estimate_dPCR()
    @test_throws DimensionMismatch build(
        noise = dPCR,
        concentrations = EpiSewer.concentrations_observe_partitions([20_000])
    )
    @test_throws DimensionMismatch build(
        sample_effects = EpiSewer.sample_effects_estimate_matrix(zeros(3, 1))
    )
    @test_throws "leave it out" build(
        concentrations = EpiSewer.concentrations_observe(composite_window = 3)
    )
    @test_throws "too short" sewer_model(
        sewer_data(concentration[1:5], flow[1:5]), assumptions;
        R = EpiSewer.R_estimate_splines()
    )
end

@testitem "the load of one person comes from cases" setup = [Series] begin
    using Wastewater: calibrated_load

    cases = [20 + t for t in 1:30]
    @test EpiSewer.load_per_case_calibrate(data, cases) == calibrated_load(
        data.samples .* flow[data.days], cases; data.days
    )
    exact = sewer_data(2.0e11 .* cases ./ flow, flow)
    @test EpiSewer.load_per_case_calibrate(exact, cases; lags = 0:0) ≈ 2.0e11
end

@testitem "the inputs are checked" setup = [Series] begin
    @test_throws DimensionMismatch sewer_data(concentration, flow[2:end])
    @test_throws "flow must be known" sewer_data(
        concentration, [missing; flow[2:end]]
    )
    @test_throws "flow must be known" sewer_data(concentration, 0 .* flow)
    @test_throws "generation_dist" sewer_assumptions(;
        delays..., generation_dist = [0.5, 0.2], load_per_case = 1.0
    )
    @test_throws "load_per_case" sewer_assumptions(;
        delays..., load_per_case = 0.0
    )
    @test_throws UndefKeywordError sewer_assumptions(; delays...)
    empty = sewer_data(fill(missing, 30), flow)
    @test_throws "no sample" sewer_model(empty, assumptions)
end

@testitem "distributions are turned into days" begin
    using CensoredDistributions, Distributions, EpiSewer

    shedding = Gamma(0.929639, 7.241397)
    (; generation_dist, shedding_dist) = sewer_assumptions(;
        generation_dist = Gamma((2 / 2.4)^2, 2.4^2 / 2) + 1,
        shedding_dist = shedding, incubation_dist = [1.0],
        load_per_case = 1.0e11
    )
    # EpiSewer's `get_discrete_gamma_shifted`, which ends the delay sooner, so
    # the days are compared with the first.
    episewer = [0.2873012276, 0.2832090788, 0.1531877041, 0.0948406407]
    @test generation_dist[1:4] ./ generation_dist[1] ≈
        episewer ./ episewer[1] rtol = 1.0e-6
    # The average over the time of day at which people are infected.
    times = (0.5:1:10_000) ./ 10_000
    by_hand = [
        mean(cdf(shedding, day + 1 - u) - cdf(shedding, day - u) for u in times)
            for day in 0:3
    ]
    @test shedding_dist[1:4] ./ shedding_dist[1] ≈ by_hand ./ by_hand[1] rtol =
        1.0e-6
    @test sum(generation_dist) ≈ sum(shedding_dist) ≈ 1
end
