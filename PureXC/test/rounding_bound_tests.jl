# The first-order rounding bound of `scans/rounding_bound.jl`, used by the per-entry checks of
# `vdw_df_energy_tests.jl`.

@testmodule RoundingBoundSupport begin
    include(joinpath(@__DIR__, "scans", "rounding_bound.jl"))
end

@testitem "rounding bound: strict signatures" tags = [:checks] setup = [RoundingBoundSupport] begin
    using StrictModeTest
    RB = RoundingBoundSupport.RoundingBound
    sigs = Tuple[]
    for T in (Float32, Float64)
        term = typeof(T === Float32 ? PureXC.vdw_df1(Float32) : PureXC.vdw_df1())
        for Tt in (Float64, RB.TF)
            push!(sigs, (RB.pair_terms, (term, Type{Tt}, NTuple{3, T}, NTuple{3, T}, T, T, T)))
        end
        push!(sigs, (RB.pair_bounds, (term, NTuple{3, T}, NTuple{3, T}, T, T, T)))
        push!(sigs, (RB.entry_bounds, (term, PureXC.NLCWorkspace{T, 1})))
    end
    for N in (RB.Noisy{Float64}, RB.Noisy{RB.TF})
        append!(sigs, Tuple[(+, (N, N)), (-, (N, N)), (*, (N, N)), (/, (N, N)), (sqrt, (N,)), (log, (N,)), (RB.val, (N,)), (RB.tick, (N, Float64))])
    end
    append!(sigs, Tuple[(RB.constant, (Type{Float64}, Float64)), (RB.constant, (Type{RB.TF}, Float64))])
    fs = test_signatures(sigs; guarantees = (:typestable, :noboxing))
    @test iszero(StrictModeTest.StrictMode.nfailures(fs))
end

# The bound of a Float32 grid exceeds that of the same grid in Float64 by about eps(Float32)/eps(Float64) and
# is positive; a sum of independent roundings never reaches it, but the entries it must cover are checked
# against BigFloat in `vdw_df_energy_tests.jl`.
@testitem "rounding bound: scales with the unit roundoff" setup = [RoundingBoundSupport] begin
    using Random
    RB = RoundingBoundSupport.RoundingBound
    rng = MersenneTwister(3)
    N = 10
    r, w = 4 .* rand(rng, 3, N), 0.2 .+ rand(rng, N)
    n, g = exp10.(-2 .+ 2 .* rand(rng, N)), exp10.(-5 .+ 3 .* rand(rng, N))
    ratios = map((Float32, Float64)) do T
        term = T === Float32 ? PureXC.vdw_df1(Float32) : PureXC.vdw_df1()
        ws = nlc_workspace(term, N)
        nlc_prepare!(ws, term, Val(1), T.(r), T.(w), T.(n), T.(g))
        b = RB.entry_bounds(term, ws)
        @test all(>(0), b.e) && all(>(0), b.vrho) && all(>(0), b.vsigma)
        b.vsigma ./ Float64(eps(T))
    end
    @test all(i -> 0.2 < ratios[1][i] / ratios[2][i] < 5, 1:N)
end
