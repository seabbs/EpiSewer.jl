# Wastewater models written from the parts in our packages: EpiSewer's default
# model, a change of one part, a joint model with cases, EpiNow2's infections
# under the same sewer, and the first one again with no Wren.
#
# No new types. A line marked `#!` is there only because a package lacks
# something; the number is that of the list in the README beside this file.

using ComposableRecurrences: Convolution, Recurrence, delay_lags, delay_masses
using ComposableTimeSeries: Differencing, HSGP, RandomWalk, add, chain,
    link, simulate
using ReproductionNumber: GrowthRate, InfectionNoise, RenewalSeries, growth_rate
using Wastewater: outlier_load, total_load
using PolymeraseChainReaction: measured_concentration
using ReparameterisedDistributions: reparameterise
using DistributionsInference: to_wren
using CensoredDistributions, Distributions, KernelFunctions, Statistics
using LogExpFunctions: log1pexp
using Wren: @iid, @observe, @track, @wren

# --- Infections --------------------------------------------------------------

@wren function linked(part, f)                                        #! 1
    path = inner ~ part                                               #! 1
    return f.(path)                                                   #! 1
end                                                                   #! 1

@wren function noisy_renewal(rt, seeding, generation, noise)
    path = trend ~ rt
    @track R = path
    log_start = seeds ~ seeding
    start ~ product_distribution(noise.(exp.(log_start)))
    later ~ RenewalSeries(generation, R; history = start, noise)
    return [start; later]
end

@wren function exact_renewal(rt, log_start, renewal, days_before)
    path = trend ~ rt
    @track R = exp.(path)
    start ~ log_start
    rate = growth_rate(GrowthRate(renewal), R[1])
    history = exp.(start .+ rate .* (0:(days_before - 1)))
    return [history; renewal(R; history)]
end

# --- What is seen, given infections ------------------------------------------

@wren function sewer(y, infections, sampled, ill, shed, per_person, usual)
    people = total_load.(ill(infections), 1.0; check_args = false)
    @iid z ~ Normal() size = length(people)                           #! 2
    load = softplus.(mean.(people) .+ z .* std.(people), 10)          #! 2
    @iid extra ~ outlier_load(; scale = 2.0e-8, shape = 4) size =
        length(per_person)
    arriving = last(shed(load), length(per_person))
    @track concentration = per_person .* arriving .+ usual .* extra
    cv ~ positive(0, 1)
    @observe y ~ product_distribution(
        measured_concentration.(concentration[sampled], cv; check_args = false)
    )
end

@wren function cases(y, infections, counted, ill, report, days)
    ascertainment ~ LogNormal(0.0, 0.2)
    overdispersion ~ positive(0, 0.2)
    @track expected = ascertainment .* last(report(ill(infections)), days)
    @observe y ~ product_distribution(
        counts.(expected[counted], overdispersion)
    )
end

# --- The whole models --------------------------------------------------------

@wren function wastewater(y, epidemic, sampled, ill, shed, per_person, usual)
    infections = spread ~ epidemic
    samples ~ sewer(y, infections, sampled, ill, shed, per_person, usual)
end

@wren function joint(
        y, reported, epidemic, sampled, ill, shed, per_person, usual, counted,
        report
    )
    infections = spread ~ epidemic
    samples ~ sewer(y, infections, sampled, ill, shed, per_person, usual)
    reports ~ cases(
        reported, infections, counted, ill, report, length(per_person)
    )
end

# --- Small functions ---------------------------------------------------------

positive(mean, sd) = truncated(Normal(mean, sd); lower = 0)
softplus(x, k) = log1pexp(k * x) / k
counts(mean, overdispersion) = reparameterise(                        #! 3
    NegativeBinomial; mean, overdispersion, check_args = false
)
operator(delay) = Convolution(delay; lags = delay_lags(delay))        #! 4

# --- The Zurich example ------------------------------------------------------

import EpiSewer
using Dates: dayabbr

zurich = EpiSewer.example_data()
flow, y = zurich.flows.flow, zurich.measurements.concentration
twice_a_week = dayabbr.(zurich.measurements.date) .∈ Ref(("Mon", "Thu"))
sampled = findall(twice_a_week .& .!ismissing.(y))
samples = Float64.(y[sampled])
counted = findall(!ismissing, zurich.cases.cases)
reported = round.(Int, zurich.cases.cases[counted])

incubation, shedding = Gamma(8.5, 0.4), Gamma(0.929639, 7.241397)
ill, shed, report = operator.((incubation, shedding, Gamma(2.0, 2.0)))
load_per_case = 1.1e11
plant = (
    sampled, ill, shed, load_per_case ./ flow, load_per_case / median(flow),
)

# Nobody infects others on the day they are infected, as in EpiSewer.
masses = delay_masses(                                                #! 5
    Gamma(0.694, 2.88) + 1, delay_lags(Gamma(0.694, 2.88) + 1)        #! 5
)[2:end]                                                              #! 5
generation = masses ./ sum(masses)                                    #! 5

# Infections start early enough to reach the first sample.
G = length(generation)
n = delay_lags(incubation) + delay_lags(shedding) - 2 +               #! 6
    length(flow) - G                                                  #! 6

first_week = sampled[1]:(sampled[1] + 6)
first_infections = 0.1 + mean(samples[sampled .∈ Ref(first_week)]) *
    mean(flow[first_week]) / load_per_case

# --- (a) EpiSewer's default model --------------------------------------------

gp(shortest) = HSGP(Matern32Kernel(); n, shortest, c = 3)
around_1(x) = softplus(1 + x, 4)
smooth = add(; slow = gp(70), fast = gp(14))
smooth_priors = (;
    slow = (;
        ℓ = truncated(Normal(84, 7), 0, 105), σ = positive(0.25, 0.05),
        β = Normal(),
    ),
    fast = (;
        ℓ = truncated(Normal(21, 3.5), 0, 31.5), σ = positive(0.125, 0.025),
        β = Normal(),
    ),
)
smooth_R = linked(                                                    #! 1
    to_wren(smooth; length = n, priors = smooth_priors), around_1     #! 1
)
seeding = to_wren(
    RandomWalk(); length = G, priors = (; σ = positive(0.05, 0.025)),
    history = [Normal(log(first_infections), log(10) / 2)], centred = true
)
noise = InfectionNoise(; overdispersion = 0.1)
epidemic = noisy_renewal(smooth_R, seeding, generation, noise)
a = wastewater(samples, epidemic, plant...)

# --- (b) A random walk for R -------------------------------------------------

walk_R = to_wren(
    link(RandomWalk(), x -> softplus(x, 4)); length = n,
    priors = (; σ = positive(0, 0.025)), history = [Normal(1, 0.8)]
)
b = wastewater(
    samples,
    noisy_renewal(walk_R, seeding, generation, noise), plant...
)

# --- (c) With reported cases -------------------------------------------------

c = joint(samples, reported, epidemic, plant..., counted, report)

# --- (d) EpiNow2's infections ------------------------------------------------

change_R = to_wren(
    chain(gp(7), Differencing(1)); length = n,
    history = [Normal(params(reparameterise(LogNormal; mean = 1, sd = 1))...)],
    priors = (;
        ℓ = truncated(reparameterise(LogNormal; mean = 21, sd = 7); upper = 60),
        σ = positive(0, 0.01), β = Normal(),
    )
)
d = wastewater(
    samples,
    exact_renewal(
        change_R, Normal(log(first_infections), 2), Recurrence(generation), G
    ),
    plant...
)

# --- (e) The first model with no Wren ----------------------------------------

normals(k) = product_distribution(fill(Normal(), k))
priors = (;
    slow = (; smooth_priors.slow..., β = normals(gp(70).m)),
    fast = (; smooth_priors.fast..., β = normals(gp(14).m)),
    log_start = Normal(log(first_infections), log(10) / 2),
    step_sd = positive(0.05, 0.025), z = normals(n + G),
    extra = product_distribution(
        fill(outlier_load(; scale = 2.0e-8, shape = 4), length(flow))
    ),
    cv = positive(0, 1),
)
logprior(prior::Distribution, θ) = logpdf(prior, θ)                   #! 7
logprior(priors::NamedTuple, θ) =                                     #! 7
    sum(logprior(priors[k], θ[k]) for k in keys(priors))              #! 7

function log_density(θ, y)
    sampled, ill, shed, per_person, usual = plant
    R = around_1.(simulate(smooth, (; θ.slow, θ.fast), nothing))
    log_start = [
        θ.log_start;
        simulate(RandomWalk(), (; σ = 1.0), θ.steps; history = [θ.log_start])
    ]
    start, later = θ.infections[1:G], θ.infections[(G + 1):end]
    people = total_load.(ill(θ.infections), 1.0; check_args = false)
    load = softplus.(mean.(people) .+ θ.z .* std.(people), 10)        #! 2
    arriving = last(shed(load), length(flow))
    concentration = per_person .* arriving .+ usual .* θ.extra
    laws = measured_concentration.(
        concentration[sampled], θ.cv; check_args = false
    )
    return logprior(priors, θ) +                                      #! 7
        sum(logpdf.(Normal(0, θ.step_sd), θ.steps)) +
        sum(logpdf.(noise.(exp.(log_start)), start)) +
        logpdf(RenewalSeries(generation, R; history = start, noise), later) +
        sum(logpdf.(laws, y))
end
