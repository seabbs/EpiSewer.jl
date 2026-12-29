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
| (a) EpiSewer's default | 23, and 4 for `linked` | 123 µs | 1.09, 0.98, 1.05, 1.13, 0.87, 0.90 |
| (b) a random walk for R | 8 | 111 µs | 1.08, 0.99, 1.06, 1.12, 0.88, 0.90 |
| (c) with reported cases | 1, and 8 for `cases`, 10 for `joint` | 160 µs | 1.06, 0.97, 0.93, 1.14, 0.79, 0.89 |
| (d) EpiNow2's infections | 15, and 8 for `exact_renewal` | 82 µs | 1.09, 0.97, 1.06, 1.12, 0.87, 0.88 |
| (e) no Wren | 35 | not timed | the same model as (a) |

They share 8 lines for infections (all but (d) and (e)), 13 for the sewer, 4 to join the two, 6 of small functions and 25 for the data.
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
| 1 | ComposableTimeSeries | `to_wren(link(smooth, around_1); ...)`, where `smooth` is a sum of two curves: `link` takes any function, but refuses a sum | `linked`, which only the default R needs |
| 2 | Wastewater | `total_load.(people, cv, z)`, which its main branch now has; it is closer to the exact gamma than EpiSewer's normal, so the example keeps EpiSewer's to match it | the softplus of a mean and a standard deviation |
| 3 | ReparameterisedDistributions | `reparameterise.(NegativeBinomial; mean, overdispersion)` over a vector of means | `counts` |
| 4 | ComposableRecurrences | `Convolution(delay)`, with the number of days worked out as `delay_lags` does | `operator` |
| 5 | ReproductionNumber | a generation time as a distribution with nothing on day 0 | 4 lines; EpiSewer's rule, so it could be a stated difference |
| 6 | ComposableRecurrences or ConvolvedDistributions | the longest total of several delays | the sum for `n` |
| 7 | DistributionsInference | a fit of a `NamedTuple` of priors and one function of the values, which is ProjectProposals #25 | `logprior` here, and all of `rows.jl` in EpiSewer.jl |

Number 6 and part of (d) turn out to exist in ComposableRecurrences: `delay_lags((incubation, shedding)) - 1` is the days needed before the first sample, and `exponential_history` is the growth before the first day.
The examples still write both out.

Two more showed up while running it.

- Enzyme fails on a Wren model that takes its data as one `NamedTuple` of numbers and arrays, and sometimes corrupts memory, so the sewer's arguments are passed one by one, and repeated in each model that uses them.
  The fault is in Enzyme's own rule for `deepcopy`, and shows in ten lines without Wren, which copies the data for each gradient.
- (e) can be evaluated, but not sampled as it is: that needs the values as one vector, on a scale without limits.
  That is number 7 again.

## EpiSewer's other options for R

`curves.jl` has the paths of the other six options as plain functions of our blocks, in about 60 lines.
The same part of EpiSewer.jl, with its priors and the Gaussian process, is 269 lines.
`check_curves.jl` compares them at a saved point, and all six agree to rounding, so they match Stan as well.

| Option | Made of | Hand-written code it replaces |
|:--|:--|:--|
| `R_estimate_rw` | `WhiteNoise`, `Differencing`, and `Spline(degree = 1)` for the changing step size | `_step_sds`, `_ramp` |
| `R_estimate_ets` | `ETS` | the same |
| `R_estimate_smooth_derivative` | `Spline` | `CubicSpline` |
| `R_estimate_piecewise` | `Changepoints` | none |
| `R_estimate_changepoint_splines` | `Changepoints` and `Spline` | `CubicSpline` |
| `R_estimate_splines` | two `Spline`s | `CubicSpline`, `_coefficient_days`, `reach` |

What is still EpiSewer's own is where the knots go, which the check gives as numbers, and three habits:

- the step of a coefficient adds up the variance of the days between its knots;
- the slow curve holds still over the last days;
- the last coefficient of a changing trend is 2/3 of a step ahead.

`RandomWalk` takes one step size.
A walk whose step size changes from day to day is `chain(WhiteNoise(), Differencing(1))`, which takes a vector of them.

One small option would help in ComposableTimeSeries: `Spline` refuses a knot at the first step when there is one before it, and more than one after the last step.
`two_curves` runs the curve for five more days and cuts it.

## EpiSewer's other options for the laboratory

`observations.jl` has nine more options as functions of the laws in PolymeraseChainReaction, in 35 lines of code.
`check_observations.jl` compares the log likelihood of each with EpiSewer.jl at the saved points.
The largest difference is 7e-10, on totals over all the samples.

| Option | Made of |
|:--|:--|
| a limit of detection | `detection` inside `measured_concentration` |
| weekday effects | one line, with a limit of detection |
| truncated normal error | `truncated(Normal(...))` |
| constant variance | `measured_concentration` with a `cv` for each sample |
| replicates | one line for the error that they share |
| composite samples | `Convolution` with equal weights |
| digital PCR counts, with the same or known partitions | `digital_pcr` |
| digital PCR with its settings estimated | `digital_pcr_cv` and `detection`, and 14 lines for the lost partitions |

## Infections from standard normals

`standard_draws.jl` is (a) with the infections built forward from standard normals, and not estimated as 178 parameters that `RenewalSeries` scores.
The noise is EpiSewer's own, a normal above 0, drawn exactly through its quantile.
On 15 days the density of the drawn infections equals that of `RenewalSeries` to 8 digits, for this noise and for a log-normal one.

Both were fitted with two chains of 1,000 draws, one after the other with nothing else running, for three seeds:

| Infections | Time | Effective draws of R, lowest | Typical | Lowest a second | Typical a second | R-hat, highest | Divergent |
|:--|:--|:--|:--|:--|:--|:--|:--|
| estimated, with `RenewalSeries` | 102, 114, 115 s | 349, 207, 64 | 632, 364, 300 | 3.4, 1.8, 0.6 | 6.2, 3.2, 2.6 | 1.02, 1.01, 1.03 | 0, 0, 0 |
| from standard normals | 581, 490, 638 s | 1816, 1736, 1981 | 2244, 2207, 2576 | 3.1, 3.5, 3.1 | 3.9, 4.5, 4.0 | 1.00, 1.00, 1.01 | 0, 0, 2 |

R is the same to 0.01.
From standard normals each draw is worth more, but takes about five times as long.
A second of sampling gives about the same typical number of effective draws.
The lowest number is steadier from seed to seed, and is higher in two of the three.
This is one data set.

## Against EpiSewer's Stan model

This is the default model of EpiSewer.jl on the 80 days in `test/stan/default.json`, so the times are not comparable with those above.
Both have their log Jacobian, and agree to 0.0002 at six points, up to a constant.
Stan samples the steps of the first infections as multiples of their spread, and EpiSewer.jl samples the steps themselves, which is allowed for in that.

| | One gradient, middle half | Time | Effective draws of R a second, lowest | Typical | Divergent |
|:--|:--|:--|:--|:--|:--|
| Stan | 320 µs, 301 to 352 | 46, 51, 49 s | 9.4, 13.8, 5.9 | 12, 21, 12 | 0, 0, 0 |
| EpiSewer.jl, with Enzyme | 175 µs, 164 to 200 | 45, 45, 49 s | 15.4, 6.2, 10.9 | 25, 15, 19 | 1, 0, 4 |

The gradients were taken in turns at the same points, and Stan's compiled function was called directly.
Taking turns makes each slower than it is when it runs alone.
Wren adds about 35 µs to ours.
The fits are two chains of 900 steps of warm-up and 1,000 draws, for three seeds.
The seeds differ more than the two models do, so for a whole fit they are about as fast as each other.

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

All of its options for R and for the laboratory have now been written this way and give the same numbers.
