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

# Pair functions of one operation kind each, so that the bound of the pair is known in closed form: a
# logarithm of a squared distance, and a Float64 constant converted to the number type.
@testitem "rounding bound: log and constant-conversion terms equal their closed form" setup = [RoundingBoundSupport] begin
    RB = RoundingBoundSupport.RoundingBound
    struct LogPair end
    struct ConstPair end
    PureXC._nlc_pair(::LogPair, ::Val{1}, R2, pi, pj) = (; phi = log(R2), dphi = (log(R2),))
    PureXC._nlc_pair(::ConstPair, ::Val{1}, R2, pi, pj) = (; phi = typeof(R2)(0.1), dphi = (typeof(R2)(0.1),))
    xi, xj, q = (0.0, 0.0, 0.0), (3.0e3, 4.0e3, 1.0e3), 0.7
    # y = q log(R2), R2 = (dx² + dy²) + dz²: three differences, three squares, two sums, the log (up to 1 ulp,
    # 2u) and the product by q; the log term is most of the sum.
    for T in (Float64, Float32)
        u = Float64(eps(T)) / 2
        d = Float64.(T.(xi) .- T.(xj))
        s = d .^ 2
        R2 = sum(s)
        want = u * q * (3 * log(R2) + (sum(s) + (s[1] + s[2]) + R2 + 2 * sum(s)) / R2)
        got = RB.pair_bounds(LogPair(), T.(xi), T.(xj), one(T), one(T), T(q))
        @test got[3] ≈ want rtol = 1.0e-5
        @test got[4] ≈ want rtol = 1.0e-5
    end
    # A converted constant adds one rounding in Float32 and none in Float64: the bound of q c is u q c times
    # 2 and 1 operations.
    b32 = RB.pair_bounds(ConstPair(), Float32.(xi), Float32.(xj), 1.0f0, 1.0f0, Float32(q))
    b64 = RB.pair_bounds(ConstPair(), xi, xj, 1.0, 1.0, q)
    @test (b32[3] / Float64(eps(Float32))) / (b64[3] / Float64(eps(Float64))) ≈ 2 rtol = 1.0e-3
end

# With many points the additions of a row dominate the bound: it exceeds (K − 1) u Σ|terms| and stays within
# a small multiple of it.
@testitem "rounding bound: the row sum's additions lead for a long row" setup = [RoundingBoundSupport] begin
    using Random
    RB = RoundingBoundSupport.RoundingBound
    N = 200
    rng = MersenneTwister(5)
    r, w = 6 .* rand(rng, 3, N), 0.2 .+ rand(rng, N)
    n, g = exp10.(-2 .+ 2 .* rand(rng, N)), exp10.(-5 .+ 3 .* rand(rng, N))
    for T in (Float64, Float32)
        term = T === Float32 ? PureXC.vdw_df1(Float32) : PureXC.vdw_df1()
        ws = nlc_workspace(term, N)
        nlc_prepare!(ws, term, Val(1), T.(r), T.(w), T.(n), T.(g))
        b = RB.entry_bounds(term, ws)
        K = ws.nkept
        u = Float64(eps(T)) / 2
        scale = Float64(PureXC._nlc_scale(term))
        for s in 1:K
            sA = 0.0
            for j in 1:K
                j == s && continue
                dx, dy, dz = ws.x[s] - ws.x[j], ws.y[s] - ws.y[j], ws.z[s] - ws.z[j]
                v = PureXC._nlc_pair(term, Val(1), dx * dx + dy * dy + dz * dz, (ws.p[1][s],), (ws.p[1][j],))
                sA += abs(Float64(ws.q[j]) * Float64(v.phi))
            end
            adds = abs(Float64(ws.n[s])) * abs(scale) * (K - 1) * u * sA / 2
            @test adds <= b.e[s] <= 2 * adds
        end
    end
end
