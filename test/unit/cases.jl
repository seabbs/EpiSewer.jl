@testsnippet Cases begin
    using Distributions, DistributionsInference, EpiSewer
    using EpiSewer: cases_observe, expected_series

    flow = [1.0e11 * (1 + 0.2 * sin(t)) for t in 1:30]
    concentration = [
        t % 3 == 0 ? missing : 300.0 * exp(0.03 * t) for t in 1:30
    ]
    counts = [t % 7 == 0 ? missing : 80 + 3t for t in 1:30]
    data = sewer_data(concentration, flow; cases = counts)
    incubation = [0.3, 0.7]
    assumptions = sewer_assumptions(;
        generation_dist = [0.2, 0.5, 0.3], shedding_dist = [0.2, 0.5, 0.2, 0.1],
        incubation_dist = incubation, load_per_case = 1.0e11
    )
    # A path that changes from day to day, so that a day too many shows.
    function moved(model)
        (; infections) = model.values
        path = [100.0 + 20 * sin(t) for t in eachindex(infections)]
        return merge(model.values, (; infections = path))
    end
    # The cases expected on the last `days` days, one sum at a time.
    function by_hand(infections, delay, share, days)
        n = length(infections)
        return map((n - days + 1):n) do t
            share * sum(
                delay[d + 1] * incubation[i + 1] * infections[t - d - i]
                    for d in 0:(length(delay) - 1), i in 0:1
            )
        end
    end
end

@testitem "expected cases match a sum written by hand" setup = [Cases] begin
    delay = [0.1, 0.4, 0.3, 0.2]
    model = sewer_model(
        data, assumptions; cases = cases_observe(delay; ascertainment = 0.4)
    )
    values = moved(model)
    series = expected_series(model, values)
    @test series.cases ≈ by_hand(values.infections, delay, 0.4, 30)
    @test length(series.concentration) == 30
end

@testitem "the likelihood is that of the samples and of the cases" setup = [Cases] begin
    using DistributionsInference: logdensity, to_logdensity

    cases = cases_observe(
        [0.5, 0.5]; ascertainment = 0.4, overdispersion = 0.1
    )
    model = sewer_model(data, assumptions; cases)
    alone = sewer_data(concentration, flow)
    without = sewer_model(alone, assumptions)
    values = moved(model)
    expected = expected_series(model, values).cases
    # Variance `mean + 0.1 * mean^2`, in the terms of Distributions.
    laws = @. NegativeBinomial(1 / 0.1, 1 / (1 + 0.1 * expected))
    counted = findall(!ismissing, counts)
    score = sum(logpdf.(laws[counted], Int.(counts[counted])))
    scored = EpiSewer.default_loglik(model)(values, data)
    before = Base.structdiff(values, (; cases = nothing))
    samples_only = EpiSewer.default_loglik(without)(
        (; before..., cases = (;)), alone.samples
    )
    @test scored ≈ samples_only + score

    x = reduce(vcat, [row.value for row in parameter_rows(model)])
    problem = to_logdensity(model, data)
    @test isfinite(logdensity(problem, x))
    @test @inferred(logdensity(problem, x)) isa Float64
    @test_throws "to_wren(model, data)" EpiSewer.default_loglik(model)(
        values, data.samples
    )
end

@testitem "cases may start earlier and be reported late" setup = [Cases] begin
    # Ten more days of counts, and reports up to 12 days after symptoms, need
    # infections from before those that reach the first sample.
    longer = sewer_data(concentration, flow; cases = [fill(50, 10); counts])
    delay = fill(1 / 13, 13)
    model = sewer_model(
        longer, assumptions; cases = cases_observe(delay; ascertainment = 0.4)
    )
    short = sewer_model(
        sewer_data(concentration, flow), assumptions
    )
    @test length(model.values.infections) ==
        length(short.values.infections) + 19
    values = moved(model)
    series = expected_series(model, values)
    @test series.cases ≈ by_hand(values.infections, delay, 0.4, 40)
    # The sewer sees the same infections, whenever the cases start.
    same = merge(
        short.values, (; infections = values.infections[20:end])
    )
    @test series.concentration ≈ expected_series(short, same).concentration
end

@testitem "a delay may change with the date" setup = [Cases] begin
    delay = [0.5, 0.3, 0.2]
    # Two more dates than counts, as cases take up to 2 days to be reported.
    share = [t % 7 in (0, 1) ? 0.5 : 1.0 for t in 1:32]
    expect(delay) = begin
        model = sewer_model(
            data, assumptions; cases = cases_observe(delay; ascertainment = 1)
        )
        values = moved(model)
        (values.infections, expected_series(model, values).cases)
    end
    infections, same = expect(repeat(delay, 1, 32))
    @test same ≈ last(expect(delay))
    ill = [
        0.3 * infections[t] + 0.7 * infections[t - 1]
            for t in (length(infections) - 31):length(infections)
    ]
    # The column goes with the day of the case, not that of the report.
    @test last(expect(delay .* share')) ≈ [
        sum(delay[d + 1] * share[t - d] * ill[t - d] for d in 0:2)
            for t in 3:32
    ]
    @test_throws "32 dates" expect(repeat(delay, 1, 30))
end

@testitem "ascertainment and overdispersion are estimated or fixed" setup = [Cases] begin
    names(; keywords...) = begin
        cases = cases_observe([1.0]; keywords...)
        model = sewer_model(data, assumptions; cases)
        [string(row.name) for row in parameter_rows(model)]
    end
    estimated = names(; ascertainment = LogNormal(-1, 0.1))
    @test "cases.ascertainment" in estimated
    @test "cases.overdispersion" in estimated
    fixed = names(; ascertainment = 0.2, overdispersion = 0.1)
    @test !any(startswith("cases"), fixed)
end

@testitem "cases that cannot be used say so" setup = [Cases] begin
    delay = [0.5, 0.5]
    alone = sewer_data(concentration, flow)
    cases = cases_observe(delay; ascertainment = 0.4)
    @test_throws "sewer_data(concentration, flow; cases)" sewer_model(
        alone, assumptions; cases
    )
    @test_throws "cases_observe" sewer_model(data, assumptions)
    @test_throws UndefKeywordError cases_observe(delay)
    @test_throws "adding up to 1" cases_observe([0.9, 0.9]; ascertainment = 1)
    build(cases) = sewer_data(concentration, flow; cases)
    @test_throws DimensionMismatch build(1:10)
    @test_throws "round them" build(fill(1.5, 30))
    @test_throws "round them" build(fill(-1, 30))
    @test_throws "no count" build(fill(missing, 30))
end

@testitem "the case model works without a wastewater model" begin
    using ComposableRecurrences: Convolution
    using Distributions, EpiSewer

    ill = [100.0, 120.0, 90.0, 150.0, 130.0]
    report = Convolution([0.2, 0.5, 0.3])
    expected = EpiSewer._expected_cases(ill, report, 0.4; lead = 2)
    @test expected ≈ [
        0.4 * (0.2 * ill[t] + 0.5 * ill[t - 1] + 0.3 * ill[t - 2])
            for t in 3:5
    ]
    counts = [30, 0, 61]
    # Variance `mean + 0.1 * mean^2`, in the terms of Distributions.
    laws = @. NegativeBinomial(1 / 0.1, 1 / (1 + 0.1 * expected))
    @test EpiSewer._cases_logpdf(expected, 0.1, counts) ≈
        sum(logpdf.(laws, counts))
    # With no overdispersion the counts are Poisson.
    @test EpiSewer._cases_logpdf(expected, 1.0e-9, counts) ≈
        sum(logpdf.(Poisson.(expected), counts)) rtol = 1.0e-5
end
