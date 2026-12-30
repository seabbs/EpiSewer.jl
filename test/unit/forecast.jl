@testitem "the change in R shrinks each day" begin
    using EpiSewer: _dampen

    path = [1.1, 1.3, 1.2]
    # Changes of 0.1, 0.2 and -0.1 from 1.0.
    @test _dampen(path, 1.0, 0.5) ≈
        1.0 .+ cumsum([0.5 * 0.1, 0.25 * 0.2, 0.125 * -0.1])
    @test _dampen(path, 1.0, 1) ≈ path
    @test _dampen(path, 1.0, 0) == fill(1.0, 3)
end

@testitem "infections ahead follow the renewal equation" begin
    using Distributions, EpiSewer, Random, Statistics
    using EpiSewer: _infections_ahead
    using ReproductionNumber: InfectionNoise

    generation, history, R = [0.2, 0.5, 0.3], [90.0, 110.0, 130.0], [1.2, 0.9]
    first_day = 1.2 * (0.2 * 130 + 0.5 * 110 + 0.3 * 90)
    second_day = 0.9 * (0.2 * first_day + 0.5 * 130 + 0.3 * 110)
    @test _infections_ahead(Xoshiro(1), generation, R, history, nothing) ≈
        [first_day, second_day]
    noise = InfectionNoise(; overdispersion = 0.1)
    rng = Xoshiro(1)
    draws = [
        _infections_ahead(rng, generation, R, history, noise) for _ in 1:20_000
    ]
    @test mean(draws) ≈ [first_day, second_day] rtol = 0.01
    @test std(first.(draws)) ≈ std(noise(first_day)) rtol = 0.02
end

@testitem "a forecast goes on from the fitted days" setup = [Series] begin
    using Random: Xoshiro

    # A model of the first 20 days against one of all 30, with the same path:
    # what the second expects on the last 10 days is the forecast of the first.
    noises = (; quiet..., R = EpiSewer.R_estimate_smooth_derivative())
    residence_dist = [0.6, 0.4]
    known = sewer_assumptions(;
        delays..., residence_dist, load_per_case = 1.0e11
    )
    short = sewer_model(
        sewer_data(concentration[1:20], flow[1:20]), known; noises...,
        horizon = 10
    )
    long = sewer_model(sewer_data(concentration, flow), known; noises...)
    start(model) = (;
        model.values..., seeding = (; model.values.seeding..., start = 6.0),
    )
    ahead = EpiSewer.forecast(Xoshiro(1), short, start(short), flow[21:30])
    whole = expected_series(long, start(long))
    @test ahead.R ≈ last(whole.R, 10)
    @test ahead.infections ≈ last(whole.infections, 10)
    @test ahead.load ≈ last(whole.load, 10)
    @test ahead.concentration ≈ last(whole.concentration, 10)
end

@testitem "every reproduction number can go on" setup = [Series] begin
    using Random: Xoshiro
    using Statistics: std

    ahead(R; days = 7, damping = 1, seed = 1) = begin
        model = sewer_model(data, assumptions; quiet..., R, horizon = 10)
        past = last(expected_series(model).R)
        out = @inferred EpiSewer.forecast(
            Xoshiro(seed), model, model.values, flow[1:days]; damping
        )
        (past, out.R)
    end
    for R in (
            EpiSewer.R_estimate_gp(), EpiSewer.R_estimate_ets(),
            EpiSewer.R_estimate_rw(), EpiSewer.R_estimate_splines(),
            EpiSewer.R_estimate_smooth_derivative(),
            EpiSewer.R_estimate_piecewise(),
            EpiSewer.R_estimate_changepoint_splines(),
        )
        past, later = ahead(R)
        @test length(later) == 7
        @test all(>(0), later)
        @test last(ahead(R; damping = 0)) ≈ fill(past, 7)
    end
    # The walk moves by its own standard deviation.
    walk = EpiSewer.R_estimate_rw(start = 3.0, sd = 0.1, sd_change = 0.0)
    steps = [
        first(last(ahead(walk; seed))) - 3.0 for seed in 1:2_000
    ]
    @test std(steps) ≈ 0.1 rtol = 0.05
end

@testitem "people differ and days of the week go on" setup = [Series] begin
    using Dates: Date
    using Random: Xoshiro
    using Statistics: mean, std

    # Loads ahead have the mean and the spread of `total_load`.
    options = (; quiet..., R = EpiSewer.R_estimate_piecewise())
    vary = sewer_model(
        data, assumptions; options..., horizon = 1,
        load_variation = EpiSewer.load_variation_estimate(cv = 2.0)
    )
    same = sewer_model(data, assumptions; options..., horizon = 1)
    people = only(EpiSewer.forecast(same, same.values, flow[1:1]).load)
    rng = Xoshiro(1)
    loads = [
        only(EpiSewer.forecast(rng, vary, vary.values, flow[1:1]).load)
            for _ in 1:20_000
    ]
    @test mean(loads) ≈ people rtol = 0.01
    @test std(loads) ≈ 2 * sqrt(people) rtol = 0.02

    # Day 31 from Saturday 1 January 2022 is a Monday.
    weekday = sewer_model(
        data, assumptions; options..., horizon = 2,
        sample_effects = EpiSewer.sample_effects_estimate_weekday(
            Date(2022, 1, 1)
        )
    )
    effect = [0.5; zeros(5)]
    values = (; weekday.values..., sample_effects = (; effect))
    plain = sewer_model(data, assumptions; options..., horizon = 2)
    ratio = EpiSewer.forecast(weekday, values, flow[1:2]).concentration ./
        EpiSewer.forecast(plain, plain.values, flow[1:2]).concentration
    @test ratio ≈ [exp(0.5), 1.0]
    by_day = EpiSewer.sample_effects_estimate_matrix(ones(30, 1))
    @test_throws "32 days" sewer_model(
        data, assumptions; sample_effects = by_day, horizon = 2
    )
end

@testitem "a forecast with cases is that of the samples" setup = [Series] begin
    using Random: Xoshiro

    # The cases start earlier, so there are more days of infections.
    counts = [fill(50, 10); 80 .+ (1:30)]
    both = sewer_data(concentration, flow; cases = counts)
    # The infections are parameters, and start as the same number on each day.
    options = (;
        quiet..., infection_noise = EpiSewer.infection_noise_estimate(),
        R = EpiSewer.R_estimate_piecewise(), horizon = 5,
    )
    cases = EpiSewer.cases_observe([0.5, 0.5]; ascertainment = 0.4)
    model = sewer_model(both, assumptions; options..., cases)
    alone = sewer_model(data, assumptions; options...)
    with, without = map((model, alone)) do m
        EpiSewer.forecast(Xoshiro(1), m, m.values, flow[1:5])
    end
    @test with.R ≈ without.R
    @test with.infections ≈ without.infections
    @test with.concentration ≈ without.concentration
end

@testitem "forecasts that cannot be made say so" setup = [Series] begin
    model = sewer_model(data, assumptions; horizon = 3)
    ahead(flow; keywords...) =
        EpiSewer.forecast(model, model.values, flow; keywords...)
    @test_throws "horizon = 4" ahead(flow[1:4])
    @test_throws "no day" ahead(Float64[])
    @test_throws "above 0" ahead([1.0e11, 0.0])
    @test_throws "from 0 to 1" ahead(flow[1:3]; damping = 1.1)
    @test_throws "whole number" sewer_model(data, assumptions; horizon = -1)
    none = sewer_model(data, assumptions)
    @test_throws "horizon = 1" EpiSewer.forecast(none, none.values, flow[1:1])
end
