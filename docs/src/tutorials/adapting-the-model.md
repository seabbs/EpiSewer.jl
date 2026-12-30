# [Changing the model](@id adapting-the-model)

`sewer_model` takes one option for each step of the model, and uses that of EpiSewer for the rest.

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
