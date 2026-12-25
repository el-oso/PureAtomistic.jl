# Tests of `tpss_x` and `tpss` that build on the fixtures of `tpss_tests.jl`: the order-4 output proofs, the
# XC wrapper, the seeded oracle sample and the composite's sum of terms.

# The proofs (JET, AllocCheck) of the functions that handle the 35 outputs of a meta-GGA at order 4
# and of the tpss_x point evaluation at orders 0 to 4.
@testitem "meta-GGA order-4 output handling is proved" tags = [:checks] begin
    using StrictModeTest
    sigs = Tuple{Any, Tuple}[]
    for T in (Float64, Float32)
        out = xc_outputs(tpss_x(T), Val(4), zeros(T, 4), zeros(T, 4), zeros(T, 4))
        O, ins = typeof(out), Tuple{Vector{T}, Vector{T}, Vector{T}}
        TT = Tuple{fieldtypes(O)...}
        push!(sigs, (PureXC._fields, (O,)))
        push!(sigs, (PureXC._pointers, (TT,)))
        push!(sigs, (PureXC._check_views_in_bounds, (O, Vector{T}, Vector{T}, Vector{T})))
        push!(sigs, (PureXC._require_one_based_indexing, (O, Vector{T}, Vector{T}, Vector{T})))
        push!(sigs, (PureXC._check_no_overlap, (TT, ins)))
        push!(sigs, (PureXC._any_overlap, (TT, ins)))
        for K in 0:4
            push!(sigs, (xc_derivatives, (typeof(tpss_x(T)), Val{K}, T, T, T)))
            push!(sigs, (xc_derivatives, (typeof(tpss_x(T)), Val{K}, NTuple{2, T}, NTuple{3, T}, NTuple{2, T})))
        end
    end
    fs = test_signatures(sigs; guarantees = (:typestable, :noboxing))
    @test length(fs) == 2 * length(sigs) && iszero(StrictModeTest.StrictMode.nfailures(fs))
end

# An XC of tpss_x terms is a meta-GGA, rejects an LDA or GGA term, and equals its weighted terms:
# each term evaluated in the evaluation type of the XC and the sum rounded once to the result type
# (exact: 1·a and 0.5·b are exact, then one rounding of the sum and one to T).
@testitem "tpss_x in an XC" setup = [MGGAFixtures, MGGAArrays, TPSSArrays] begin
    using .TPSSArrays: inputs
    @test family(XC(((1, tpss_x()),))) === :mgga
    @test_throws "xc: an XC of meta-GGA terms cannot hold an LDA or GGA term" XC(((1, tpss_x()), (1, pbe_x())))
    for T in (Float64, Float32), polarized in (false, true), K in 0:2
        a = tpss_x(T)
        f = XC(((1, a), (0.5, a)))
        S = PureXC._evaluation_type(f, T, Val(K))
        ae = PureXC._functional_in(a, T, S)
        y = inputs(T, 20; polarized)
        out = xc_evaluate!(xc_outputs(f, Val(K), y...), f, Val(K), y...)
        oa = xc_evaluate!(xc_outputs(ae, Val(K), y...), ae, Val(K), y...)
        @test all(n -> out[n] == T.(oa[n] .+ S(0.5) .* oa[n]), keys(out))
    end
end

# Per entry (`PerEntry.entries_ok`) on a seeded sample of the oracle grid (`test/libxc/grid.jl`):
# 250 restricted and 250 polarized points above the thresholds, orders 0 to 2, in Float64 and, at
# the points that stay above the Float32 thresholds and in the domain, in Float32.
@testitem "tpss_x per entry on a seeded sample of the oracle grid" setup = [PerEntry] begin
    using Random: Xoshiro
    Base.include(@__MODULE__, joinpath(@__DIR__, "libxc", "grid.jl"))
    to32(p) = map(x -> x isa Tuple ? Float32.(x) : Float32(x), p)
    for (spin, seed) in ((:restricted, 20261212), (:polarized, 20261213))
        f, f32 = tpss_x(), tpss_x(Float32)
        above = filter(p -> is_above(p, thresholds_of(f)), grid_points(:mgga, spin))
        sample = above[rand(Xoshiro(seed), eachindex(above), 250)]
        for p in sample, K in 0:2
            @test PerEntry.entries_ok(f, Val(K), p...)
            q = to32(p)
            if is_above(q, thresholds_of(f32)) && PureXC._inputs_ok(f32, Val(K), q...)
                @test PerEntry.entries_ok(f32, Val(K), q...)
            end
        end
    end
end

# tpss() is tpss_x + tpss_c with weights 1: each output entry is the sum of the two terms, each
# evaluated in the evaluation type S of the XC at that order (Float64 for Float32 above
# `_float32_max_order`), rounded once to T. Bound (b), per entry: |out − (x + c)| ≤ eps(T)·(|x| + |c|),
# with x + c formed exactly, which covers the rounding of the sum in S and the rounding to T (each
# within eps/2 of |x| + |c|); measured against |x| + |c|, not the result, which exchange and
# correlation of opposite signs can make far smaller. Where both terms are 0 the entry must be 0; where
# x + c is beyond floatmax(T) the entry is the infinity of its sign. floatmin(T) is subtracted from
# each difference: an entry far below it (5e-50 against Float32) rounds to 0 or a subnormal.
@testitem "tpss equals the sum of its terms" setup = [TPSSCReference] begin
    @test family(tpss()) === :mgga
    @test tpss() === XC(((1, tpss_x()), (1, tpss_c())))
    @test tpss(Float32) isa PureXC.XC{Float32}
    flat(v) = v isa Tuple ? v : (v,)
    for T in (Float64, Float32), K in 0:3, x in TPSSCReference.points()
        f = tpss(T)
        S = PureXC._evaluation_type(f, T, Val(K))
        xt = map(a -> a isa Tuple ? T.(a) : T(a), x)
        xs = map(a -> a isa Tuple ? S.(a) : S(a), xt)
        PureXC._inputs_ok(f, Val(K), xt...) || continue
        out = xc_derivatives(f, Val(K), xt...)
        rx = xc_derivatives(PureXC._functional_in(tpss_x(T), T, S), Val(K), xs...)
        rc = xc_derivatives(PureXC._functional_in(tpss_c(T), T, S), Val(K), xs...)
        @test keys(out) == keys(rx) == keys(rc)
        ok = true
        for n in keys(out), (g, a, b) in zip(flat(out[n]), flat(rx[n]), flat(rc[n]))
            want, scale = big(a) + big(b), abs(big(a)) + abs(big(b))
            # A sum beyond floatmax(T) rounds to the infinity of its sign.
            over = abs(want) > floatmax(T)
            good = over ? isinf(g) && sign(g) == sign(want) : max(abs(big(g) - want) - floatmin(T), 0) <= eps(T) * scale
            good || println("tpss{", T, "} K = ", K, " ", n, " at ", xt, ": ", g, " against ", Float64(want))
            ok &= good
        end
        @test ok
    end
end

# The call of a term that the point call of a sum makes, with the types of tpss(Float32) at order 2.
@testitem "the terms of a sum are called without allocation" tags = [:checks] begin
    using StrictModeTest
    f, ρ, σ, τ = tpss(Float32), (0.3f0, 0.1f0), (0.02f0, 0.005f0, 0.01f0), (0.1f0, 0.05f0)
    terms = PureXC._terms_in(f, Float32, Float64)
    x = (typeof(ρ), typeof(σ), typeof(τ))
    sigs = Any[(PureXC._evaluate_unrounded_call, (typeof(t[2]), Val{2}, x...)) for t in terms]
    push!(sigs, (PureXC._terms_called, (Val{2}, x...)), (xc_derivatives, (typeof(f), Val{2}, x...)))
    fs = test_signatures(sigs; guarantees = (:typestable, :noboxing))
    @test length(fs) == 2 * length(sigs) && iszero(StrictModeTest.StrictMode.nfailures(fs))
    xc_derivatives(f, Val(2), ρ, σ, τ)
    @test PureXC._terms_called(Val(2), ρ, σ, τ) && !PureXC._terms_called(Val(1), ρ, σ, τ) && !PureXC._terms_called(Val(2), ρ, σ)
    @test (@test_noalloc xc_derivatives(f, Val(2), ρ, σ, τ)) isa NamedTuple
end
