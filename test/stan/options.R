# Made-up data and EpiSewer's model of it for each option, not fitted. Run from
# this folder with EpiSewer and jsonlite installed, before options.py.
suppressMessages(library(EpiSewer))
set.seed(1)
generation <- c(.1, .25, .3, .2, .1, .05) # days 1 to 6
shedding <- c(.1, .25, .25, .2, .1, .1)   # invented, days 0 to 5
n <- 80
lead <- 20
R <- 1 + .25 * sin(2 * pi * (1:(n + lead)) / 70)
infections <- rep(60, length(generation))
for (t in seq_len(n + lead)) {
  expected <- R[t] * sum(generation * rev(tail(infections, 6)))
  infections <- c(infections, rpois(1, expected))
}
infections <- tail(infections, n + lead)
load <- sapply(
  (lead + 1):(n + lead), function(t) sum(shedding * infections[t - 0:5])
) * 1e11
date <- as.Date("2025-01-01") + 0:(n - 1)
flow <- 1.5e11 * exp(rnorm(n, 0, .15))
later <- 14 # days to forecast, with a flow of their own
flow_later <- 1.5e11 * (1 + .2 * sin(1:later))
expected <- load / flow
shape <- 1 / .3^2
sample <- rgamma(n, shape, scale = expected / shape)
kept <- (0:(n - 1)) %% 7 %in% c(0, 2, 4)
missed <- replace(sample, c(3, 5, 24), 0) # nothing detected on three days
partitions <- rep(c(18000, 17000, 19000), length.out = sum(kept))
positive <- rbinom(sum(kept), partitions, 1 - exp(-expected[kept] * 1e-5))

table <- function(x, rows = kept) {
  data.frame(date = date[rows], concentration = x[rows])
}
once <- table(sample)
twice <- rbind(cbind(once, replicate = 1), cbind(once, replicate = 2))
again <- twice$replicate == 2
twice$concentration[again] <- twice$concentration[again] *
  exp(rnorm(sum(again), 0, .1))
counts <- cbind(once, positive_partitions = positive, total = partitions)
counts$concentration <- -log1p(-positive / partitions) / 1e-5
# A machine with 20,000 partitions that loses 10% of them.
fixed <- rbinom(sum(kept), 18000, 1 - exp(-expected[kept] * 1e-5))
implied <- once
implied$concentration <- -log1p(-fixed / 18000) / 1e-5

save <- function(name, measurements = once, residence = c(1), simple = TRUE,
                 R = R_estimate_rw(), seeding = seeding_estimate_constant(),
                 effects = sample_effects_none(), noise = noise_estimate(),
                 concentrations = concentrations_observe(), LOD = LOD_none(),
                 ahead = FALSE) {
  parts <- if (simple) {
    list(
      sampling = model_sampling(
        outliers = outliers_none(), sample_effects = effects
      ),
      shedding = model_shedding(
        load_per_case = load_per_case_assume(),
        load_variation = load_variation_none()
      ),
      infections = model_infections(
        R = R, seeding = seeding, infection_noise = infection_noise_none()
      ),
      measurements = model_measurements(
        concentrations = concentrations, noise = noise, LOD = LOD
      )
    )
  } else {
    list(shedding = model_shedding(load_per_case = load_per_case_assume()))
  }
  flows <- data.frame(date = date, flow = flow)
  if (ahead) {
    days <- max(date) + 1:later
    flows <- rbind(flows, data.frame(date = days, flow = flow_later))
    parts$forecast <- model_forecast(horizon_assume(later), damping_assume(.9))
  }
  job <- do.call(EpiSewer, c(list(
    data = sewer_data(measurements = measurements, flows = flows),
    assumptions = sewer_assumptions(
      generation_dist = generation, shedding_dist = shedding,
      shedding_reference = "infection", incubation_dist = c(1),
      load_per_case = 1e11, residence_dist = residence
    ),
    run_fit = FALSE
  ), parts))$job
  start <- job$init[!grepl("^\\.", names(job$init))]
  cmdstanr::write_stan_json(job$data, paste0("work/", name, "_data.json"))
  cmdstanr::write_stan_json(start, paste0("work/", name, "_start.json"))
}
dir.create("work", showWarnings = FALSE)
save("default", simple = FALSE)
save("ets", R = R_estimate_ets())
save("rw", R = R_estimate_rw(sd_change_distance = 28))
save("splines", R = R_estimate_splines())
save("smooth_derivative", R = R_estimate_smooth_derivative())
save("piecewise", R = R_estimate_piecewise())
save("changepoint_splines", R = R_estimate_changepoint_splines())
save("growth", table(missed), c(.7, .3), seeding = seeding_estimate_growth(),
  LOD = LOD_assume(limit = 60))
save("weekday", table(missed), effects = sample_effects_estimate_weekday(),
  noise = noise_estimate(distribution = "log-normal"),
  LOD = LOD_assume(limit = 60))
save("truncated_normal", noise = noise_estimate(distribution = "truncated normal",
  replicates = FALSE))
save("constant_var", noise = noise_estimate_constant_var(warn = FALSE))
save("replicates", twice, noise = noise_estimate(replicates = TRUE),
  concentrations = concentrations_observe(replicate_col = "replicate"))
save("composite", once[-1, ],
  concentrations = concentrations_observe(composite_window = 3))
save("dPCR", implied,
  noise = noise_estimate_dPCR(max_partitions = 20000), LOD = LOD_estimate_dPCR())
save("partitions", counts, noise = noise_estimate_dPCR(
  total_partitions_observe = TRUE), LOD = LOD_estimate_dPCR(),
  concentrations = concentrations_observe_partitions(
    total_partitions_col = "total"))
save("dPCR_params", noise = noise_estimate_dPCR_params(),
  LOD = LOD_estimate_dPCR())
save("ahead_default", simple = FALSE, ahead = TRUE)
save("ahead_splines", residence = c(.7, .3), R = R_estimate_splines(),
  effects = sample_effects_estimate_weekday(), ahead = TRUE)
save("ahead_changepoint_splines", R = R_estimate_changepoint_splines(),
  ahead = TRUE)
jsonlite::write_json(list(positive = positive, total = partitions),
  "work/counts.json")
