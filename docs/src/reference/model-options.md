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

- How people shed is supplied and not estimated, so there is no `shedding_dist_estimate`.
- A delay given as a distribution is discretised by double interval censoring.
  EpiSewer does this for the generation time, and takes plain differences for shedding and incubation.
  Give daily probabilities to use its values.
- The variation between people is a normal draw at any number of infections.
  EpiSewer uses an exact gamma for days with few infections.
- With replicates, the prior on the first infections reads all of them, and that of EpiSewer the first.
- The prior on when a changepoint happens is solved exactly.
  The root finder in R stops early, so its weights differ by up to about 0.0001.
  When `min_distance` equals `max_distance`, the prior is that for one day less.
- `noise_estimate_dPCR_params` takes the error of digital PCR from an exponential.
  EpiSewer takes the first terms of its series, averaged over the error before the machine.
  The log densities of 35 samples differ by less than 0.01, and agree when the formula is the same.
- With `noise_estimate_dPCR_params`, the chance of detecting nothing is averaged over a gamma error before the machine, and that of EpiSewer over a log-normal one by default.
- Outliers are measured against the median flow of the data.
  EpiSewer counts the flow of the days to forecast too, so its fit changes a little with them.
- A forecast goes on from the estimated infections.
  EpiSewer draws those of the last generation time again first.
- A forecast gives the concentration in the sewer, and not the error of measuring it.
- `R_estimate_approx` is not here, as EpiSewer has withdrawn it in favour of `R_estimate_gp`.
- Sampling with Pathfinder is not here yet.
