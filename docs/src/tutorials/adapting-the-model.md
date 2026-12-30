# [Changing the model](@id adapting-the-model)

`sewer_model` takes one option for each step of the model, and uses that of EpiSewer for the rest.

The examples below also use CensoredDistributions, Distributions, AlgebraOfGraphics and CairoMakie.

```@example adapting
using EpiSewer, CensoredDistributions, Distributions
using AlgebraOfGraphics, CairoMakie

zurich = EpiSewer.example_data()
data = sewer_data(zurich.measurements.concentration, zurich.flows.flow)
assumptions = sewer_assumptions(;
    generation_dist = Gamma(0.694, 2.88) + 1,
    shedding_dist = Gamma(0.929639, 7.241397),
    incubation_dist = Gamma(8.5, 0.4), load_per_case = 1.1e11
)
model = sewer_model(data, assumptions)
```

## Choose another option

This model has a random walk for the reproduction number, and takes every sample as it is:

```@example adapting
simple = sewer_model(
    data, assumptions; R = EpiSewer.R_estimate_rw(),
    outliers = EpiSewer.outliers_none()
)
```

[Model options](@ref model-components) lists them all.

## Set a prior, or a value

In an option, a distribution is a prior for something to estimate, and a number holds it fixed.
Here the error of a measurement is known, and how much people differ is estimated:

```@example adapting
changed = sewer_model(
    data, assumptions; noise = EpiSewer.noise_estimate(cv = 0.3),
    load_variation = EpiSewer.load_variation_estimate(
        cv = truncated(Normal(1, 0.2); lower = 0)
    )
)
[row.name for row in EpiSewer.parameter_rows(changed)]
```

## Look at a model before fitting it

`expected_series` gives what the model expects, for the values it starts from or for any others.
The start is a reproduction number near 1 and few infections, so it is far from the samples:

```@example adapting
series = EpiSewer.expected_series(simple)
samples = (; day = data.days, concentration = data.samples)
expected = (;
    day = eachindex(series.concentration),
    concentration = series.concentration,
)
draw(
    AlgebraOfGraphics.data(samples) * visual(Scatter) *
        mapping(:day, :concentration) +
        AlgebraOfGraphics.data(expected) * visual(Lines) *
        mapping(:day, :concentration);
    axis = (xlabel = "Day", ylabel = "Gene copies per mL")
)
```

## Supply the shedding delay

How people shed is always yours to supply, and it is not estimated.
Give it as a distribution in days, or as the share shed on each day:

```@example adapting
daily = sewer_assumptions(;
    generation_dist = [0.2, 0.5, 0.3], shedding_dist = [0.3, 0.4, 0.2, 0.1],
    incubation_dist = [1.0], load_per_case = 1.1e11
)
daily.shedding_dist
```

`incubation_dist = [1.0]` says that the shares count from infection.

## Work out the load of one person

Case counts settle how much one person sheds in total:

```@example adapting
cases = coalesce.(zurich.cases.cases, 0.0)
EpiSewer.load_per_case_calibrate(data, cases)
```

## [Try Pathfinder](@id pathfinder)

Pathfinder is a fast approximation to a fit, and Wren runs it on any model here once Pathfinder.jl is loaded.
For the `model` and `data` of the [home page](../index.md):

```julia
using DistributionsInference: from_inference, to_wren
using Wren, Pathfinder, StableRNGs
using Enzyme: Enzyme

result = multipathfinder(
    to_wren(model, data.samples), 1000; nruns = 40, ndraws_per_run = 1000,
    adtype = AutoEnzyme(; mode = Enzyme.Reverse), reduce_copies = false,
    rng = StableRNG(1)
)
draws = from_inference(model, result.draws_transformed; each = true)
result.psis_result.pareto_shape
```

The last line is the Pareto shape, which says how far to trust the draws.
Above 0.7 they are not reliable.

We compared it with a long run of `Wren.nuts` on that model, the default one, with 250 or 1,000 draws from each path:

| Paths | Runs | Pareto shape | Width of the 90% bands of `R`, as a share of that from `Wren.nuts` | Average error in the mean of `R` |
|--:|--:|:--|:--|:--|
| 4 | 15 | 6.4 to 14 | 0 to 0.18 | 0.06 to 0.15 |
| 40 | 9 | 9.5 to 29 | 0.04 to 0.97 | 0.06 to 0.14 |
| 100 | 3 | 12 to 19 | 0.52 to 1.28 | 0.09 to 0.13 |

The bands from `Wren.nuts` were 0.20 wide on average, so the errors are about as large as half a band.
With 40 paths or more, the 1,000 draws were 3 to 18 different ones, each many times over.
Without `ndraws_per_run`, each of 40 paths gives 25 draws, and three runs had a Pareto shape of 43 to 59.
Starting `Wren.nuts` from Pathfinder did not save time either: five fits took 241 seconds in all, and 215 from the usual start.

For this model we recommend `Wren.nuts`.
Another model or other settings may do better, so look at the Pareto shape before you use the draws.
