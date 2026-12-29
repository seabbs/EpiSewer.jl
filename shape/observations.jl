# What the laboratory reports, in EpiSewer's other options, as plain functions
# of the laws in PolymeraseChainReaction. Each takes the expected concentration
# `x` of the measurements and gives a law for each of them.
using ComposableRecurrences: Convolution
using Distributions
using LogExpFunctions: logistic, logit
using PolymeraseChainReaction: detection, digital_pcr, digital_pcr_cv,
    measured_concentration

# --- Before the laboratory ---------------------------------------------------

# Samples taken on some days, such as Mondays, are higher or lower.
with_effects(x, design, effect) = x .* exp.(design * effect)
# Each sample is mixed from the last `days` days.
mixed(x, days) = Convolution(fill(1 / days, days))(x)
# A log-normal error of mean 1 from a standard normal, such as the one that the
# replicates of a sample share: `x .* error_of.(cv, z)[sample]`.
error_of(cv, z) = exp(sqrt(log1p(cv^2)) * z - log1p(cv^2) / 2)

# --- The error of a concentration --------------------------------------------

error(F, x, cv) = measured_concentration.(F, x, cv; check_args = false)
truncated_error(x, cv) =
    truncated.(Normal.(x, cv .* x; check_args = false); lower = 0)
constant_variance(F, x, cv, usual) = error(F, x, cv .* usual ./ x)

# --- With a limit of detection -----------------------------------------------

# `rate` is what `exp(-rate * x)` needs to be the chance of finding nothing.
# EpiSewer takes `cv` to include the zeros, so what is found varies less.
function detected_error(F, x, cv, rate)
    missed = exp.(-rate .* x)
    found = sqrt.(max.(cv .^ 2 .* (1 .- missed) .- missed, 1.0e-5))
    limit = detection.(rate, 1; check_args = false)
    return measured_concentration.(F, x, found, limit; check_args = false)
end
rate_at(limit; probability = 0.95) = -log1p(-probability) / limit

# --- Digital PCR -------------------------------------------------------------

positives(x, cv, z, partitions, volume) =
    digital_pcr.(x .* error_of.(cv, z), partitions; volume, check_args = false)

# The partitions and their volume are estimated, with some partitions lost.
function digital_pcr_error(x, θ; most = logit(0.5))
    below = cdf(
        Normal(), (most - θ.partition_loss_mean) / θ.partition_loss_variation
    )
    lost = logistic.(
        θ.partition_loss_mean .+
            θ.partition_loss_variation .* quantile.(Normal(), θ.lost .* below)
    )
    partitions = θ.max_partitions .* (1 .- lost)
    cv = map((x, m) -> digital_pcr_cv(x, m; θ.volume, θ.cv), x, partitions)
    # Finding nothing, averaged over a gamma error before the machine.
    copies = partitions .* θ.volume .* x
    rate = log1p.(copies .* θ.cv^2) ./ (θ.cv^2 .* x)
    return detected_error(Gamma, x, cv, rate)
end
