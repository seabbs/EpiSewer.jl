# PACKAGE-OWNED — scaffold writes this once and never overwrites it.
#
# Per-backend AD gradient test items. Each backend is its own `@testitem`,
# tagged so the per-backend CI can select it with a tag filter (e.g. `julia
# test/ad/runtests.jl enzyme_reverse`). The scenarios come from `ADFixtures`.
#
# The items call the kit directly and not through `setup.jl`, to compare
# gradients to 1e-6 and not to its 5e-2: the comparison is of whole vectors, so
# an error in a small entry passes at the wider one.

@testitem "ForwardDiff gradients (marginal)" tags = [:ad, :forwarddiff] setup = [ADHelpers] begin
    EpiAwarePackageTools.test_working_backend(
        REG, "ForwardDiff";
        rtol = 1.0e-6, scenario_kwargs = (; category = :marginal)
    )
end

@testitem "ReverseDiff (tape) gradients (marginal)" tags = [:ad, :reversediff] setup = [ADHelpers] begin
    EpiAwarePackageTools.test_working_backend(
        REG, "ReverseDiff (tape)";
        rtol = 1.0e-6, scenario_kwargs = (; category = :marginal)
    )
end

@testitem "ReverseDiff (compiled) gradients (marginal)" tags = [:ad, :reversediff_compiled] setup = [ADHelpers] begin
    EpiAwarePackageTools.test_working_backend(
        REG, "ReverseDiff (compiled)";
        rtol = 1.0e-6, scenario_kwargs = (; category = :marginal)
    )
end

@testitem "Enzyme forward gradients (marginal)" tags = [:ad, :enzyme, :enzyme_forward] setup = [ADHelpers] begin
    EpiAwarePackageTools.test_working_backend(
        REG, "Enzyme forward";
        rtol = 1.0e-6, scenario_kwargs = (; category = :marginal)
    )
end

@testitem "Enzyme reverse gradients (marginal)" tags = [:ad, :enzyme, :enzyme_reverse] setup = [ADHelpers] begin
    EpiAwarePackageTools.test_working_backend(
        REG, "Enzyme reverse";
        rtol = 1.0e-6, scenario_kwargs = (; category = :marginal)
    )
end

@testitem "Mooncake reverse gradients (marginal)" tags = [:ad, :mooncake, :mooncake_reverse] setup = [ADHelpers] begin
    EpiAwarePackageTools.test_working_backend(
        REG, "Mooncake reverse";
        rtol = 1.0e-6, scenario_kwargs = (; category = :marginal)
    )
end

@testitem "Mooncake forward gradients (marginal)" tags = [:ad, :mooncake, :mooncake_forward] setup = [ADHelpers] begin
    EpiAwarePackageTools.test_working_backend(
        REG, "Mooncake forward";
        rtol = 1.0e-6, scenario_kwargs = (; category = :marginal)
    )
end
