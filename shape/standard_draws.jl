# Example (a) with its infections built forward from standard normals, in place
# of infections that are parameters scored by `RenewalSeries`. The noise is
# EpiSewer's own, a normal above 0, drawn exactly through its quantile.
include("examples.jl")
using ReproductionNumber: PositiveNormal

from_normal(d, z) = quantile(d, cdf(Normal(), z))
function from_normal(d::PositiveNormal, z)
    above = ccdf(Normal(), z) * cdf(Normal(), d.μ / d.σ)
    return d.μ - d.σ * quantile(Normal(), above)
end
function renew(noise, generation, R, seeds, z)
    G = length(generation)
    infections = Vector{promote_type(eltype(z), eltype(R))}(undef, length(z))
    for t in eachindex(z)
        mean = t <= G ? seeds[t] :
            R[t - G] * sum(l -> generation[l] * infections[t - l], 1:G)
        infections[t] = from_normal(noise(mean), z[t])
    end
    return infections
end

@wren function forward(rt, seeding, generation, noise, days)
    path = trend ~ rt
    @track R = path
    log_start = seeds ~ seeding
    @iid z ~ Normal() size = days
    return renew(noise, generation, R, exp.(log_start), z)
end

drawn_a = wastewater(
    samples, forward(smooth_R, seeding, generation, noise, n + G), plant...
)
