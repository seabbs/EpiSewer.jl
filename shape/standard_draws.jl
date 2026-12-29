# Example (a) with its infections built forward from standard normals, in place
# of infections that are parameters scored by `RenewalSeries`. The noise is
# log-normal, so that the draw is exact, where EpiSewer's is a normal above 0.
include("examples.jl")
using ReproductionNumber: infection_sd

function drawn(noise, mean, z)
    variance = log1p((infection_sd(noise, mean) / mean)^2)
    return mean * exp(sqrt(variance) * z - variance / 2)
end
function renew(noise, generation, R, seeds, z)
    G = length(generation)
    infections = similar(z, promote_type(eltype(z), eltype(R)))
    for t in eachindex(z)
        mean = t <= G ? seeds[t] :
            R[t - G] * sum(l -> generation[l] * infections[t - l], 1:G)
        infections[t] = drawn(noise, mean, z[t])
    end
    return infections
end

@wren function forward(rt, link, seeding, generation, noise, days)
    path = trend ~ rt
    @track R = link.(path)
    log_start = seeds ~ seeding
    @iid z ~ Normal() size = days
    return renew(noise, generation, R, exp.(log_start), z)
end

log_noise = InfectionNoise(; dist = LogNormal, overdispersion = 0.1)
drawn_a = wastewater(
    samples, forward(smooth_R, around_1, seeding, generation, log_noise, n + G),
    plant...
)
