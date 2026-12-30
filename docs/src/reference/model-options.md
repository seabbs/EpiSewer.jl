# [Model options](@id model-components)

Every option has the name it has in the [EpiSewer](https://github.com/adrian-lison/EpiSewer) R package.
Each is made from an object of an EpiAware package, which you can also use on its own.

The log density of each option marked with a tick is tested against EpiSewer's own Stan model.

| Step | Option | Made from | Tested |
|:--|:--|:--|:--|
| `R` | `R_estimate_gp`, the default | `HSGP` in ComposableTimeSeries | ✓ |
| | `R_estimate_ets` | `ETS` in ComposableTimeSeries | ✓ |
| | `R_estimate_rw` | `RandomWalk` in ComposableTimeSeries | ✓ |
| | `R_estimate_splines` | `Spline` in ComposableTimeSeries | ✓ |
| | `R_estimate_smooth_derivative` | `Spline` in ComposableTimeSeries | ✓ |
| | `R_estimate_piecewise` | `Changepoints` in ComposableTimeSeries | ✓ |
| | `R_estimate_changepoint_splines` | `Changepoints` and `Spline` in ComposableTimeSeries | ✓ |
| `seeding` | `seeding_estimate_rw`, the default | | ✓ |
| | `seeding_estimate_constant` | | ✓ |
| | `seeding_estimate_growth` | `growth_rate` in ReproductionNumber | ✓ |
| `infection_noise` | `infection_noise_estimate`, the default | `InfectionNoise` in ReproductionNumber | ✓ |
| | `infection_noise_none` | `Recurrence` in ComposableRecurrences | ✓ |
| `load_variation` | `load_variation_estimate`, the default | `total_load` in Wastewater | ✓ |
| | `load_variation_none` | | ✓ |
| `sample_effects` | `sample_effects_none`, the default | | ✓ |
| | `sample_effects_estimate_weekday` | | ✓ |
| | `sample_effects_estimate_matrix` | | ✓ |
| `outliers` | `outliers_estimate`, the default | `outlier_load` in Wastewater | ✓ |
| | `outliers_none` | | ✓ |
| `concentrations` | `concentrations_observe`, the default | `Convolution` in ComposableRecurrences | ✓ |
| | `concentrations_observe_partitions` | `digital_pcr` in PolymeraseChainReaction | ✓ |
| `noise` | `noise_estimate`, the default | `measured_concentration` in PolymeraseChainReaction | ✓ |
| | `noise_estimate_constant_var` | `measured_concentration` in PolymeraseChainReaction | ✓ |
| | `noise_estimate_dPCR` | `digital_pcr` in PolymeraseChainReaction | ✓ |
| | `noise_estimate_dPCR_params` | `digital_pcr_cv` in PolymeraseChainReaction | with its formula for the error |
| `LOD` | `LOD_none`, the default | | ✓ |
| | `LOD_assume` | `detection` in PolymeraseChainReaction | ✓ |
| | `LOD_estimate_dPCR` | `detection` in PolymeraseChainReaction | ✓ |
| `cases` | `cases_none`, the default | | |
| | `cases_observe` | `Convolution` in ComposableRecurrences | by hand, as EpiSewer has no such option |

Forecasts take two settings in place of EpiSewer's options.
`horizon` in `sewer_model` is `horizon_assume`, and `damping` in [`EpiSewer.forecast`](@ref) is `damping_assume`.
The reproduction number and the concentration ahead are tested against EpiSewer's own Stan model where nothing random is in them.

The delays, the flow and the load of one person are not options here.
They go to `sewer_assumptions` and `sewer_data`, and `load_per_case_calibrate` works out the load from case counts.

## Differences from EpiSewer

Results can differ from those of EpiSewer in these places:

- How people shed is supplied and not estimated, so there is no `shedding_dist_estimate`.
- A delay given as a distribution is discretised by double interval censoring.
  With the delays on the [home page](../index.md), shedding and incubation are each about half a day longer on average than in EpiSewer.
  To get the same delays, give the daily probabilities that EpiSewer reports.
- The variation between people is a normal draw at any number of infections, which can differ on days with few of them.
- With replicates, the prior on the first infections reads all of them, which can move it.
- The prior on when a changepoint happens is solved to rounding error, and its weights can differ by up to about 0.0001.
  When `min_distance` equals `max_distance`, the prior is that for one day less.
- `noise_estimate_dPCR_params` takes the error of digital PCR from an exponential.
  The log densities of 35 samples differ by less than 0.01.
- With `noise_estimate_dPCR_params`, the chance of detecting nothing is averaged over a gamma error before the machine, which can differ at low concentrations.
- Outliers are measured against the median flow of the data, whatever the flow on the days to forecast.
- A forecast goes on from the estimated infections, and gives the concentration in the sewer without the error of measuring it.
- `R_estimate_approx` is not here; use `R_estimate_gp`.
- Pathfinder is not an option of this package, but [Wren can run it](@ref pathfinder).
