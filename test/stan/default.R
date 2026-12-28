# Made-up data and EpiSewer's default model for it, not fitted. Run from this
# folder with EpiSewer and jsonlite installed, before default.py.
library(EpiSewer)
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
concentration <- load / flow
shape <- 1 / .3^2
sample <- rgamma(n, shape, scale = concentration / shape)
kept <- (0:(n - 1)) %% 7 %in% c(0, 2, 4)
job <- EpiSewer(
  data = sewer_data(
    measurements = data.frame(date = date, concentration = sample)[kept, ],
    flows = data.frame(date = date, flow = flow)
  ),
  assumptions = sewer_assumptions(
    generation_dist = generation, shedding_dist = shedding,
    shedding_reference = "infection", incubation_dist = c(1),
    min_cases = 50, residence_dist = c(1)
  ),
  run_fit = FALSE
)$job
start <- job$init[!grepl("^\\.", names(job$init))]
cmdstanr::write_stan_json(job$data, "default_data.json")
cmdstanr::write_stan_json(start, "default_start.json")
