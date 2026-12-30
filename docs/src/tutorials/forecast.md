# [Forecast](@id forecast)

This page fits the samples up to a date and draws what may happen in the two weeks after it.
It is for anyone who has followed the [home page](../index.md).

The examples below also use CensoredDistributions, Distributions, DistributionsInference, PolymeraseChainReaction, Wren, StableRNGs, Enzyme, AlgebraOfGraphics, CairoMakie, DataFrames and Statistics.

## Leave out the last days

The example has the samples of Mondays and Thursdays, up to 31 March.
Those of the next two weeks are kept back, to compare with the forecast.

```@example forecast
using EpiSewer, CensoredDistributions, Distributions
using Dates: Date, dayabbr

zurich = EpiSewer.example_data()
(; date, concentration) = zurich.measurements
sampled = dayabbr.(date) .∈ Ref(("Mon", "Thu"))
samples = ifelse.(sampled, concentration, missing)
last_day = findfirst(==(Date(2022, 3, 31)), date)
past, later = 1:last_day, last_day .+ (1:14)
data = sewer_data(samples[past], zurich.flows.flow[past])
length(data.samples)
```

## Fit with a horizon

`horizon` is the most days you want to forecast.
It is set before the fit, as the default reproduction number is a curve that covers those days too.

```@example forecast
assumptions = sewer_assumptions(;
    generation_dist = Gamma(0.694, 2.88) + 1,
    shedding_dist = Gamma(0.929639, 7.241397),
    incubation_dist = Gamma(8.5, 0.4), load_per_case = 1.1e11
)
model = sewer_model(data, assumptions; horizon = 14)

using DistributionsInference: from_inference, to_wren
using Wren, StableRNGs
using Enzyme: Enzyme

chain = Wren.nuts(
    StableRNG(1), to_wren(model, data.samples), 250, 1;
    adtype = AutoEnzyme(; mode = Enzyme.Reverse), initial_stepsize = 0.01,
    reduce_copies = false, progress = false
)
draws = from_inference(model, chain; each = true)
nothing # hide
```

## Go on from each draw

The concentration depends on the flow, so a forecast needs the flow of each day ahead.
Here it is the flow that was measured.
For days that have not happened yet, use a typical flow, such as the average of the last weeks.

```@example forecast
rng = StableRNG(2)
flow = zurich.flows.flow[later]
ahead = [EpiSewer.forecast(rng, model, draw, flow) for draw in draws]
keys(first(ahead))
```

`forecast` gives the concentration in the sewer.
A sample also has the error of the laboratory, which `measured_concentration` from PolymeraseChainReaction draws from the `cv` of the fit:

```@example forecast
using PolymeraseChainReaction: measured_concentration

measured = [
    rand.(rng, measured_concentration.(a.concentration, draw.noise.cv))
        for (a, draw) in zip(ahead, draws)
]
nothing # hide
```

Each band holds 90% of the draws, in the last six weeks of the fit and in the forecast.
The points are the samples, and those after the line were not in the fit:

```@example forecast
using AlgebraOfGraphics, CairoMakie, DataFrames, Statistics

fitted = [EpiSewer.expected_series(model, draw) for draw in draws]
shown = last(past, 42)
names = (concentration = "Gene copies per mL", R = "Reproduction number")
function band(paths, days, key, part)
    paths = reduce(hcat, paths)
    at(p) = quantile.(eachrow(paths), p)
    return DataFrame(
        day = date[days], low = at(0.05), high = at(0.95),
        panel = names[key], part = part
    )
end
bands = [
    band([last(s.concentration, 42) for s in fitted], shown, :concentration, "fit");
    band([last(s.R, 42) for s in fitted], shown, :R, "fit");
    band(measured, later, :concentration, "forecast of a sample");
    band([a.R for a in ahead], later, :R, "forecast")
]
taken = filter(i -> !ismissing(samples[i]), [shown; later])
points = DataFrame(
    day = date[taken], value = Float64.(samples[taken]),
    panel = names.concentration
)
line = DataFrame(day = [date[last_day]])
row = :panel => sorter(names...)
draw(
    AlgebraOfGraphics.data(bands) *
        mapping(:day, :low, :high; row, color = :part => "") *
        visual(Band, alpha = 0.4) +
        AlgebraOfGraphics.data(points) * mapping(:day, :value; row) *
        visual(Scatter, markersize = 6) +
        AlgebraOfGraphics.data(line) * mapping(:day) *
        visual(VLines, linestyle = :dash);
    facet = (; linkyaxes = :none),
    axis = (xlabel = "Date", ylabel = "", width = 500, height = 180)
)
```

One forecast of a few samples shows how to read the figure, and not whether the bands are right in general.
For that, forecast from many dates and count how often the samples fall inside.

## Damping

A trend in the reproduction number rarely goes on for long.
`forecast` therefore shrinks the change on day `i` to `damping^i` of itself, with 0.95 by default.
At 1 the trend goes on as the model has it, and at 0 the reproduction number keeps its last value:

```@example forecast
last_R(damping) = median(
    last(EpiSewer.forecast(StableRNG(2), model, draw, flow; damping).R)
        for draw in draws
)
last_R.((0, 0.95, 1))
```

What a forecast cannot know is what is not in the model, such as people changing what they do, or fewer being left to infect.
Treat more than a week or two ahead as a guess.
