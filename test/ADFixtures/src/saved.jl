# Models and parameter values saved with a density from EpiSewer's Stan model,
# read from test/stan. The unit tests include this file too.

using Dates: Date
using DistributionsInference: DistributionsInference, parameter_rows,
    reconstruct_rows, to_logdensity
using Distributions: Dirichlet, LogNormal, Normal, product_distribution
using EpiSewer: EpiSewer, sewer_assumptions, sewer_data, sewer_model
using JSON: JSON
using StaticArrays: SVector
using Statistics: median

# As in options.R: the plain options, and what each file changes.
const PLAIN = (;
    R = EpiSewer.R_estimate_rw(),
    seeding = EpiSewer.seeding_estimate_constant(),
    infection_noise = EpiSewer.infection_noise_none(),
    load_variation = EpiSewer.load_variation_none(),
    outliers = EpiSewer.outliers_none(),
)
const CHOICES = (;
    default = data -> (;),
    ets = data -> (; PLAIN..., R = EpiSewer.R_estimate_ets()),
    rw = data -> (;
        PLAIN..., R = EpiSewer.R_estimate_rw(sd_change_distance = 28),
    ),
    splines = data -> (; PLAIN..., R = EpiSewer.R_estimate_splines()),
    smooth_derivative = data -> (;
        PLAIN..., R = EpiSewer.R_estimate_smooth_derivative(),
    ),
    # The root finder of R stops early, so its prior is 1e-4 from ours.
    piecewise = data -> (;
        PLAIN..., R = EpiSewer.R_estimate_piecewise(; delay = _delay(data)),
    ),
    changepoint_splines = data -> (;
        PLAIN..., R = EpiSewer.R_estimate_changepoint_splines(;
            delay = _delay(data)
        ),
    ),
    growth = data -> (;
        PLAIN..., seeding = EpiSewer.seeding_estimate_growth(),
        LOD = EpiSewer.LOD_assume(60),
    ),
    weekday = data -> (;
        PLAIN..., noise = EpiSewer.noise_estimate(distribution = LogNormal),
        LOD = EpiSewer.LOD_assume(60),
        sample_effects = EpiSewer.sample_effects_estimate_weekday(
            Date(2025, 1, 1)
        ),
    ),
    truncated_normal = data -> (;
        PLAIN...,
        noise = EpiSewer.noise_estimate(distribution = :truncated_normal),
    ),
    constant_var = data -> (;
        PLAIN..., noise = EpiSewer.noise_estimate_constant_var(),
    ),
    # EpiSewer's prior on the first infections reads the first replicate alone.
    replicates = data -> (;
        PLAIN..., noise = EpiSewer.noise_estimate(replicates = true),
        seeding = EpiSewer.seeding_estimate_constant(
            start = Normal(_numbers(data["start"])...)
        ),
    ),
    composite = data -> (;
        PLAIN...,
        concentrations = EpiSewer.concentrations_observe(composite_window = 3),
    ),
    dPCR = data -> (;
        PLAIN..., LOD = EpiSewer.LOD_estimate_dPCR(),
        noise = EpiSewer.noise_estimate_dPCR(max_partitions = 20_000),
    ),
    partitions = data -> (;
        PLAIN..., noise = EpiSewer.noise_estimate_dPCR(),
        concentrations = EpiSewer.concentrations_observe_partitions(
            Int[n for n in data["total"]]
        ),
    ),
    dPCR_params = data -> (;
        PLAIN..., noise = EpiSewer.noise_estimate_dPCR_params(),
        LOD = EpiSewer.LOD_estimate_dPCR(),
    ),
    # With days to forecast, which change the basis of the first two.
    ahead_default = data -> (;),
    ahead_splines = data -> (;
        PLAIN..., R = EpiSewer.R_estimate_splines(),
        sample_effects = EpiSewer.sample_effects_estimate_weekday(
            Date(2025, 1, 1)
        ),
    ),
    ahead_changepoint_splines = data -> (;
        PLAIN..., R = EpiSewer.R_estimate_changepoint_splines(;
            delay = _delay(data)
        ),
    ),
)
_numbers(x) = Float64[v for v in x]
function _delay(data)
    first_window, later = map(data["timing"]) do weights
        Dirichlet(SVector{length(weights)}(_numbers(weights)))
    end
    return product_distribution(
        first_window, ntuple(_ -> later, data["windows"] - 1)...
    )
end

# The model of one file, with its problem and points: the values in the order of
# the rows, and what our density should be.
function saved(name)
    (; data, points, given, assumptions) = _inputs(name)
    later = _numbers(get(data, "flow_later", Float64[]))
    model = sewer_model(
        given, assumptions; CHOICES[name](data)..., horizon = length(later)
    )
    isempty(later) || (model = _with_median(model, given.flow, later))
    problem = to_logdensity(model, given.samples)
    return (;
        model, problem, points = [_point(model, p) for p in points],
        later, raw = (; data, points),
    )
end

# EpiSewer measures outliers against the median of all the flows, those of the
# days to forecast included, and we against that of the data.
function _with_median(model, flow, later)
    (; scale, load_per_case) = model.data
    extra = load_per_case / median([flow; later])
    data = (; model.data..., scale = (; scale.load, extra))
    return EpiSewer.SewerModel(model.parts, model.priors, model.values, data)
end

function _inputs(name; keywords...)
    file = joinpath(@__DIR__, "..", "..", "stan", "$name.json")
    (data, points) = getindex.((JSON.parsefile(file),), ("data", "points"))
    days, flow = Int[d for d in data["days"]], _numbers(data["flow"])
    replicates = maximum(day -> count(==(day), days), days)
    concentration = Matrix{Union{Missing, Float64}}(
        missing, length(flow), replicates
    )
    for (i, day) in enumerate(days)
        replicate = count(==(day), days[1:i])
        concentration[day, replicate] = data["samples"][i]
    end
    counted = haskey(data, "total") ? passmissing_int(concentration) :
        concentration
    given = sewer_data(
        replicates == 1 ? vec(counted) : counted, flow; keywords...
    )
    assumptions = sewer_assumptions(;
        generation_dist = _numbers(data["generation_dist"]),
        shedding_dist = _numbers(data["shedding_dist"]),
        incubation_dist = _numbers(data["incubation_dist"]),
        residence_dist = _numbers(data["residence_dist"]),
        load_per_case = Float64(data["load_per_case"])
    )
    return (; data, points, given, assumptions)
end
passmissing_int(xs) = [ismissing(x) ? missing : Int(x) for x in xs]

function _point(model, point)
    values, offset = point["values"], point["offset"]
    rows = parameter_rows(model)
    read(row) = _numbers(get(values, string(row.name), row.value))
    x = reduce(vcat, map(read, rows))
    if haskey(values, "psi")
        # Stan's log concentration of each sample, as an error around ours.
        expected = EpiSewer.expected_series(model, reconstruct_rows(model, x))
        days = unique(model.data.days)
        s = sqrt(log1p(only(values["noise.pre_replicate_cv"])^2))
        error = (
            _numbers(values["psi"]) .- log.(expected.concentration[days]) .+
                s^2 / 2
        ) ./ s
        values = merge(values, Dict("noise.sample" => error))
        x = mapreduce(vcat, rows) do row
            _numbers(get(values, string(row.name), 0))
        end
        offset += length(days) * log(s)
    end
    return (; x, density = point["log_density"] + offset)
end

# The default model with reported cases too, which EpiSewer does not have, so
# there is no density to compare with. The delay is the same on every date, or
# has fewer reports at weekends.
function saved_cases(; by_date)
    delay = [0.1, 0.3, 0.3, 0.2, 0.1]
    days = length(_inputs(:default).given.flow)
    cases = [t % 9 == 0 ? missing : 150 + 7 * (t % 5) for t in 1:days]
    share = [t % 7 in (0, 1) ? 0.6 : 1.0 for t in 1:(days + 4)]
    (; points, given, assumptions) = _inputs(:default; cases)
    model = sewer_model(
        given, assumptions; cases = EpiSewer.cases_observe(
            by_date ? delay .* share' : delay;
            ascertainment = LogNormal(-1, 0.2)
        )
    )
    alone = saved(:default)
    # The infections come last.
    n = length(alone.points[1].x) - length(model.values.infections)
    xs = map(alone.points, (0.3, 0.4, 0.5, 0.6)) do (; x), ascertainment
        [x[1:n]; ascertainment; 0.1; x[(n + 1):end]]
    end
    return (; model, problem = to_logdensity(model, given), xs)
end
