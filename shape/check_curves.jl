# Compares each curve in `curves.jl` with the option of EpiSewer.jl that it
# replaces, at a saved point. Prints the largest difference before the link.
include("../test/ADFixtures/src/saved.jl")
include("curves.jl")

unlinked(R) = log(expm1(4R)) / 4
function difference(f, name)
    (; model, points) = saved(name)
    values = EpiSewer.reconstruct_rows(model, points[2].x)
    (; R) = EpiSewer.expected_series(model, values)
    return maximum(abs, unlinked.(R) .- f(values.R, length(R)))
end

# EpiSewer's knots for these 80 days.
println(
    (;
        rw = difference(:rw) do θ, n
            random_walk(θ, n, [6, 43, 71])
        end,
        ets = difference(:ets) do θ, n
            exponential_smoothing(θ, θ.sd + only(θ.sd_change))
        end,
        smooth_derivative = difference(:smooth_derivative) do θ, n
            smooth_steps(θ, n, reverse((n - 14):-14:1))
        end,
        piecewise = difference(:piecewise) do θ, n
            piecewise(θ, n; every = 14, min_distance = 7)
        end,
        changepoint_splines = difference(:changepoint_splines) do θ, n
            piecewise_trend(θ, n; every = 15, min_distance = 6, gap = 3)
        end,
        splines = difference(:splines) do θ, n
            two_curves(
                θ, n; slow_knots = [15, 43, 71, 76, 78, 79, 80, 81, 82, 83],
                fast_knots = [1:7:71; 76; 78; 79; 80; 83], changes = [6, 43, 71]
            )
        end,
    )
)
