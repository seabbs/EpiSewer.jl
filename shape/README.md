# Wastewater models from the parts in our packages

`examples.jl` writes EpiSewer's default model and four relatives of it from functions, distributions and Wren parts that our packages already have.
It has no new types, and uses EpiSewer.jl only for the example data.
It is here to look at, and is not part of the package.

## What came out

The default model gives the same log density as EpiSewer.jl to 12 digits at the same values, once it is given EpiSewer's delays, which are scaled up after their tails are cut.
EpiSewer.jl itself matches EpiSewer's Stan model.
With the delays as our packages make them, the log density differs by 1.3 at that point, which is far from the data.
Example (e) equals (a) to 13 digits.

| Example | Lines of its own | Gradient, Enzyme | R in a short fit, every 20 days |
|:--|--:|--:|:--|
| (a) EpiSewer's default | 22 | 123 µs | 1.09, 0.98, 1.05, 1.13, 0.87, 0.90 |
| (b) a random walk for R | 9 | 111 µs | 1.08, 0.99, 1.06, 1.12, 0.88, 0.90 |
| (c) with reported cases | 1, and 8 for `cases`, 10 for `joint` | 160 µs | 1.06, 0.97, 0.93, 1.14, 0.79, 0.89 |
| (d) EpiNow2's infections | 15, and 8 for `exact_renewal` | 82 µs | 1.09, 0.97, 1.06, 1.12, 0.87, 0.88 |
| (e) no Wren | 35 | not timed | the same model as (a) |

They share 8 lines for infections (all but (d) and (e)), 13 for the sewer, 4 to join the two, 7 of small functions and 25 for the data.
EpiSewer.jl has 964 lines of code for (a), (b) and its other options.
Its default model took 162 µs for the same data.
The fits are one chain of 250 draws each.
(a) and (c) had no divergent draws, (b) had 1 and (d) had 15.

The priors of (d) are EpiNow2's defaults, read from its source.
Three things are simpler than in the packages they follow.
(b) leaves out the slow changes in the step size that EpiSewer's random walk has.
(a) starts the renewal equation after one generation time, where EpiSewer can wait longer for the first detected samples.
(d) takes the first infections from the samples, and not from cases.

## Lines that are there because something is missing

| | Package | What I wanted to write | What it would remove |
|--:|:--|:--|:--|
| 1 | ComposableTimeSeries | `to_wren(link(smooth, around_1); ...)`: `link` refuses a function without an inverse, though a path that is only simulated does not need one | the `link` argument and line, and R would be a part by itself |
| 2 | Wastewater | a load drawn from standard normals, such as `total_load.(people, cv, z)` | the softplus of a mean and a standard deviation |
| 3 | ReparameterisedDistributions | `reparameterise.(NegativeBinomial; mean, overdispersion)` over a vector of means | `counts` |
| 4 | ComposableRecurrences | `Convolution(delay)`, with the number of days worked out as `delay_lags` does | `operator` |
| 5 | ComposableTimeSeries | `HSGP(kernel; n, shortest = 14)`, with the number of basis functions worked out | `basis` |
| 6 | ReproductionNumber | a generation time as a distribution with nothing on day 0 | 4 lines; EpiSewer's rule, so it could be a stated difference |
| 7 | ComposableRecurrences or ConvolvedDistributions | the longest total of several delays | the sum for `n` |
| 8 | DistributionsInference | a fit of a `NamedTuple` of priors and one function of the values, which is ProjectProposals #25 | `logprior` here, and all of `rows.jl` in EpiSewer.jl |

Three more showed up while running it.

- Enzyme fails on a Wren model that takes its data as one `NamedTuple`, so the sewer's arguments are passed one by one, and repeated in each model that uses them.
  It also crashed Julia while `median(flow)` was worked out inside such a model.
- (e) can be evaluated, but not sampled as it is: that needs the values as one vector, on a scale without limits.
  That is number 8 again.
- `exact_renewal` writes out the growth before the first day by hand.
  ReproductionNumber gives the rate but not the series.

## Names

| Here | EpiSewer |
|:--|:--|
| `smooth_R` | `R_estimate_gp` |
| `walk_R` | `R_estimate_rw` |
| `seeding` | `seeding_estimate_rw` |
| `noise` | `infection_noise_estimate` |
| `total_load` | `load_variation_estimate` |
| `outlier_load` | `outliers_estimate` |
| `measured_concentration` | `noise_estimate` |
| `sampled` | `concentrations_observe` |
| `load_per_case` | `load_per_case_assume` |

## What is left for EpiSewer.jl

For the default model, nothing that has to be code of its own.
What is EpiSewer's is its choice of parts and its priors.

- `sewer` is the one piece that is about wastewater and is used again.
  It would fit in a tutorial of Wastewater.jl, or as a function there.
- EpiSewer's defaults and priors could be a second tutorial, with the comparison with Stan as its test.
- A package is worth keeping if people should find the R package's names, or for the options that these examples leave out.

The examples do not try the other options: digital PCR noise and limits of detection, weekday effects, replicates, composite samples, splines and changepoints.
Digital PCR and the limits are already functions in PolymeraseChainReaction.
The splines and the slowly changing step size are where EpiSewer.jl has most code by hand, and I have not shown that our blocks can replace it.
