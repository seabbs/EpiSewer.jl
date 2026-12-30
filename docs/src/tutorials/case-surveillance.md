# [Fit reported cases too](@id case-surveillance)

Wastewater and reported cases follow the same infections, each with its own delays and errors.
Fitted together, they give one estimate of transmission in place of two that have to be reconciled.

The examples below also use CensoredDistributions, Distributions, DistributionsInference, Wren, StableRNGs, Enzyme, AlgebraOfGraphics, CairoMakie, DataFrames and Statistics.

## The data

The example has the samples of Mondays and Thursdays, as on the [home page](../index.md), and reported cases on most days.

```@example cases
using EpiSewer, CensoredDistributions, Distributions
using Dates: dayabbr

zurich = EpiSewer.example_data()
(; date, concentration) = zurich.measurements
sampled = dayabbr.(date) .∈ Ref(("Mon", "Thu"))
counts = [ismissing(c) ? missing : round(Int, c) for c in zurich.cases.cases]
data = sewer_data(
    ifelse.(sampled, concentration, missing), zurich.flows.flow; cases = counts
)
(samples = length(data.samples), counts = length(data.cases))
```

Cases end on the same day as the flow, and may start earlier.
`missing` marks a day with no count, and a 0 is a count.

## How cases are reported

A case is reported some days after its incubation period ends, and not every infection becomes a reported case.
`cases_observe` takes that delay and the share, called the ascertainment:

```@example cases
cases = EpiSewer.cases_observe(
    Gamma(2.0, 2.0); ascertainment = LogNormal(0.0, 0.2)
)
assumptions = sewer_assumptions(;
    generation_dist = Gamma(0.694, 2.88) + 1,
    shedding_dist = Gamma(0.929639, 7.241397),
    incubation_dist = Gamma(8.5, 0.4), load_per_case = 1.1e11
)
model = sewer_model(data, assumptions; cases)
```

Neither series says how many people are infected.
The load of one person sets the scale, and the ascertainment is measured against it.
Here `load_per_case` was worked out from these same case counts, so infections are in units of reported cases and the ascertainment is near 1.
With a load from a shedding study, it would be the share of infections that are reported.

The counts have a negative binomial distribution, and `overdispersion` has a prior unless you give it a number.

## Fit both

The samples and the counts are now both data, so the fit takes all of `data`:

```@example cases
using DistributionsInference: from_inference, to_wren
using Wren, StableRNGs
using Enzyme: Enzyme

chain = Wren.nuts(
    StableRNG(1), to_wren(model, data), 250, 1;
    adtype = AutoEnzyme(; mode = Enzyme.Reverse), initial_stepsize = 0.01,
    reduce_copies = false, progress = false
)
draws = from_inference(model, chain; each = true)
series = [EpiSewer.expected_series(model, draw) for draw in draws]
keys(first(series))
```

## What it says

Each band holds 90% of the draws of what is expected, before the error of a single measurement or count:

```@example cases
using AlgebraOfGraphics, CairoMakie, DataFrames, Statistics

names = (
    concentration = "Gene copies per mL", cases = "Reported cases",
    R = "Reproduction number",
)
function band(key)
    paths = reduce(hcat, [last(s[key], length(date)) for s in series])
    at(p) = quantile.(eachrow(paths), p)
    return DataFrame(
        day = date, low = at(0.05), high = at(0.95), panel = names[key]
    )
end
bands = reduce(vcat, band.(keys(names)))
points = [
    DataFrame(
        day = date[data.days], value = data.samples, panel = names.concentration
    );
    DataFrame(
        day = date[data.case_days], value = data.cases, panel = names.cases
    )
]
row = :panel => sorter(names...)
draw(
    AlgebraOfGraphics.data(bands) * mapping(:day, :low, :high; row) *
        visual(Band, alpha = 0.4) +
        AlgebraOfGraphics.data(points) * mapping(:day, :value; row) *
        visual(Scatter, markersize = 5);
    facet = (; linkyaxes = :none),
    axis = (xlabel = "Date", ylabel = "", width = 500, height = 160)
)
```

Counts come almost every day and samples twice a week, so the counts say more about the last days, once they have been reported.

The bands miss points in two ways, and both say something about the model:

- Counts on Sundays are about half of those on Mondays.
  The model has no weekday here, so it takes this as random error.
  The next section shows how to add one.
- The load for each reported case rises more than fourfold from January to April, and the model has one ascertainment for the whole time.
  The expected concentrations are therefore too high in January and too low in April.
  Fewer infections being reported would do this, but the fit cannot say whether that is the reason.

When two series disagree like this, the reproduction number is a compromise between them, and its band does not show the disagreement.
Fit each series alone as well, and compare.

## Fewer reports at weekends

The chance of a report can also depend on the date.
[ReportingDelays](https://github.com/EpiAware/ReportingDelays.jl) builds such delays, and `chances` holds a column for each date.
They start as many days before the first count as the longest delay:

```julia
using ReportingDelays, Dates

dates = (first(date) - Day(19)):Day(1):last(date)
weekend = [0, 0, 0, 0, 0, -1, -1]   # Monday first
weekly = weekday_effect(Gamma(2.0, 2.0), weekend; days = dates, max_delay = 19)
EpiSewer.cases_observe(weekly.chances; ascertainment = LogNormal(0.0, 0.2))
```

The weekend effect is then fixed.
