@testmodule ArrayFixtures begin
    using PureXC
    using Random

    # Every shipped functional: the point functionals and the composites pbe, b3lyp, b2plyp, dsd_pbep86
    # and mpw2plyp.
    functionals(T) = (
        lda_x(T), lda_c_pw(T), lda_c_pw_mod(T), lda_c_vwn(T), lda_c_vwn_rpa(T), lda_c_pz(T), pbe_x(T), pbe_c(T), b88_x(T), lyp_c(T), p86_c(T), mpw91_x(T), pbe(T), b3lyp(T), b2plyp(T), dsd_pbep86(T), mpw2plyp(T),
    )
    # One functional per code path of the point loop: the LDAs, each GGA that tests its seeds, sums of them and the hybrids.
    paths(T) = (lda_x(T), lda_c_pw(T), pbe_x(T), pbe_c(T), b88_x(T), lyp_c(T), p86_c(T), mpw91_x(T), pbe(T), b3lyp(T), dsd_pbep86(T))
    # One functional per code path of the point loop's input test: an LDA, a GGA with reduced-gradient
    # limits, and a sum of an LDA and a GGA term (the merged keys and limits of a sum). The domain code
    # of each shipped functional is checked per point by "the input predicate agrees with the input
    # checks" and "the loop's input excess implies the input predicate".
    loop_functionals(T) = (lda_x(T), lyp_c(T), XC(((1, lda_x(T)), (1, lyp_c(T)))))
    isgga(f) = PureXC.family(f) == :gga

    # n ≥ 4 points: restricted vectors, polarized matrices with σαβ inside its bound. Point 1 has
    # zero density, point 2 a nonzero density below every density threshold (1e-15, 1e-14 and 1e-12),
    # point 3 one between them (below that of pbe_c only); polarized, point 4 has an empty β
    # channel (ρβ = σαβ = σββ = 0). In Float32, the σ components of point 3 are 1e-30 and 5e-31
    # (σαβ), so that its reduced gradient lies inside the domain limit of b88_x at orders 1 and 2
    # (s² at most 2.8e14); with σ near 1 it is about 5e32.
    function inputs(T, n; polarized)
        rng = MersenneTwister(5)
        if polarized
            ρ = T.(0.01 .+ 2 .* rand(rng, 2, n))
            g = T.(0.05 .+ rand(rng, 3, n))
            g[2, :] .= T(0.5) .* sqrt.(g[1, :] .* g[3, :])
            ρ[:, 1] .= 0
            g[:, 1] .= 0
            ρ[:, 2] .= T(1.0e-16)
            ρ[:, 3] .= T(1.0e-13)
            T === Float32 && (g[:, 3] .= (1.0f-30, 5.0f-31, 1.0f-30))
            ρ[2, 4] = 0
            g[2:3, 4] .= 0
            return ρ, g
        end
        ρ = T.(0.01 .+ 2 .* rand(rng, n))
        σ = T.(0.05 .+ rand(rng, n))
        ρ[1] = 0
        σ[1] = 0
        ρ[2] = T(1.0e-16)
        ρ[3] = T(1.0e-13)
        T === Float32 && (σ[3] = 1.0f-30)
        return ρ, σ
    end

    pt(ρ::AbstractVector, i) = ρ[i]
    pt(ρ::AbstractMatrix, i) = Tuple(ρ[:, i])

    # The expected field values of point i, as a Tuple or a number.
    function reference(f, k, ρ, σ, i)
        isgga(f) ? xc_derivatives(f, k, pt(ρ, i), pt(σ, i)) : xc_derivatives(f, k, pt(ρ, i))
    end

    # Compare a filled output with the point calls, exactly.
    function agrees(out, f, k, ρ, σ, pts)
        ok = true
        for i in pts
            r = reference(f, k, ρ, σ, i)
            for n in keys(r)
                a = out[n]
                got = r[n] isa Real ? a[1, i] : Tuple(a[:, i])
                ok &= got == r[n]
            end
        end
        return ok
    end

    call(f, k, ρ, σ) = isgga(f) ? (f, k, ρ, σ) : (f, k, ρ)
end

# The array layer equals the point calls (==), both spins, over 209 points (three blocks of 64 and a rest, with points at the density
# thresholds): through Array and a strided view in Float64 at orders 0 to 2, for one functional per code path of the loop (the LDAs, each
# GGA that tests its seeds, sums of them and the hybrids). The wrapper code and the evaluation type do not depend on the functional, so
# order 3, Float32, OffsetArray and reshaped vectors are checked for pbe_c alone.
@testitem "array layer equals the point calls" setup = [ArrayFixtures] begin
    using .ArrayFixtures
    using OffsetArrays
    cases = Tuple[(Float64, f, K) for f in ArrayFixtures.paths(Float64) for K in 0:2]
    push!(cases, (Float64, pbe_c(Float64), 3))
    append!(cases, [(Float32, pbe_c(Float32), K) for K in 0:3])
    for polarized in (false, true), (T, f, K) in cases
        ρ, σ = ArrayFixtures.inputs(T, 209; polarized)
        args = ArrayFixtures.call(f, Val(K), ρ, σ)
        out = xc_outputs(args...)
        @test xc_evaluate!(out, args...) === out
        @test ArrayFixtures.agrees(out, f, Val(K), ρ, σ, axes(ρ, ndims(ρ)))
        vargs = (args[1], args[2], map(a -> view(a, axes(a)...), args[3:end])...)
        outv = xc_evaluate!(xc_outputs(vargs...), vargs...)
        @test all(n -> outv[n] == out[n], keys(out))
        if f isa PureXC.PBECorrelation
            oargs = (args[1], args[2], map(a -> OffsetArray(a, ntuple(d -> d == ndims(a) ? 6 : 0, ndims(a))...), args[3:end])...)
            outo = xc_evaluate!(xc_outputs(oargs...), oargs...)
            @test all(n -> parent(outo[n]) == out[n], keys(out))
            rargs = (args[1], args[2], map(a -> reshape(view(vec(copy(a)), :), size(a)), args[3:end])...)
            outr = xc_evaluate!(xc_outputs(rargs...), rargs...)
            @test all(n -> outr[n] == out[n], keys(out))
        end
    end
end

@testitem "array layer on OffsetArray and view inputs" setup = [ArrayFixtures] begin
    using .ArrayFixtures
    using OffsetArrays
    for polarized in (false, true), f in ArrayFixtures.functionals(Float64)
        ρ, σ = ArrayFixtures.inputs(Float64, 30; polarized)
        args = ArrayFixtures.call(f, Val(2), ρ, σ)
        base = xc_evaluate!(xc_outputs(args...), args...)
        # Offset points; the spin dimension is offset as well.
        ro = polarized ? OffsetArray(ρ, -1, 6) : OffsetArray(ρ, 6)
        so = polarized ? OffsetArray(σ, 4, 6) : OffsetArray(σ, 6)
        argso = ArrayFixtures.call(f, Val(2), ro, so)
        out = xc_outputs(argso...)
        xc_evaluate!(out, argso...)
        for n in keys(base)
            @test axes(out[n], 2) == axes(ro, ndims(ro))
            @test parent(out[n]) == base[n]
        end
        # Views of a larger buffer, with a stride.
        big = polarized ? hcat(ρ, ρ) : vcat(ρ, ρ)
        gig = polarized ? hcat(σ, σ) : vcat(σ, σ)
        rv = polarized ? view(big, :, 1:2:60) : view(big, 1:2:60)
        sv = polarized ? view(gig, :, 1:2:60) : view(gig, 1:2:60)
        argsv = ArrayFixtures.call(f, Val(2), rv, sv)
        outv = xc_evaluate!(xc_outputs(argsv...), argsv...)
        argsc = ArrayFixtures.call(f, Val(2), collect(rv), collect(sv))
        copy_out = xc_evaluate!(xc_outputs(argsc...), argsc...)
        for n in keys(base)
            @test outv[n] == copy_out[n]
        end
    end
end

# The inputs are checked inside the point loop, and the call throws after it: the outputs are then

# unspecified, and the docstring says so.

@testitem "xc_evaluate! documents unspecified outputs after a throw" begin
    using PureXC
    doc = string(@doc xc_evaluate!)
    @test occursin("the contents of the output arrays are then unspecified", doc)
end

# Point axes near the top of `Int`: the blocks of the loop with checked loads and of its raised-point

# pass end at the last point without overflowing, so that every point is evaluated and an invalid one

# throws. For b88_x the last point raises a seed at order 1 (y above 2^639), in the last block.

@testitem "array layer on OffsetArrays near the top of Int" setup = [ArrayFixtures] begin
    using .ArrayFixtures
    using OffsetArrays
    for offset in (2^62, typemax(Int) - 100, typemax(Int) - 70), f in (lda_x(), b88_x(), pbe_c(), pbe()), K in 0:2
        ρ0, σ0 = ArrayFixtures.inputs(Float64, 70; polarized = false)
        if f isa PureXC.B88Exchange && K == 1
            ρ0[70], σ0[70] = 1.0, 1.0e206
            @test PureXC._seeds_raised(f, Val(1), ρ0[70], σ0[70])
        end
        x = ArrayFixtures.isgga(f) ? (ρ0, σ0) : (ρ0,)
        xo = map(a -> OffsetArray(a, offset), x)
        ref = xc_outputs(f, Val(K), x...)
        xc_evaluate!(ref, f, Val(K), x...)
        out = xc_outputs(f, Val(K), xo...)
        foreach(a -> fill!(a, 7), values(out))
        xc_evaluate!(out, f, Val(K), xo...)
        @test all(parent(out[m]) == ref[m] for m in keys(out))
        ρb = copy(xo[1])
        ρb[offset + 3] = -1
        @test_throws "xc: ρ = -1.0 is negative" xc_evaluate!(out, f, Val(K), ρb, Base.tail(xo)...)
    end
end

@testitem "array layer rejects mismatched axes" setup = [ArrayFixtures] begin
    using .ArrayFixtures
    f = pbe_x()
    ρ, σ = ArrayFixtures.inputs(Float64, 10; polarized = false)
    out = xc_outputs(f, Val(1), ρ, σ)
    @test_throws DimensionMismatch xc_evaluate!(out, f, Val(1), ρ, σ[1:9])
    @test_throws DimensionMismatch xc_evaluate!(map(a -> a[:, 1:9], out), f, Val(1), ρ, σ)
    @test_throws "must both be vectors" xc_evaluate!(out, f, Val(1), ρ, reshape(repeat(σ, 3), 3, :))
    ρp, σp = ArrayFixtures.inputs(Float64, 10; polarized = true)
    outp = xc_outputs(f, Val(1), ρp, σp)
    @test_throws DimensionMismatch xc_evaluate!(outp, f, Val(1), ρp, σp[:, 1:9])
    @test_throws "two rows" xc_evaluate!(outp, f, Val(1), ρp[1:1, :], σp)
    @test_throws "three rows" xc_evaluate!(outp, f, Val(1), ρp, σp[1:2, :])
    @test_throws "rows, the field has" xc_evaluate!(merge(outp, (; vrho = outp.vrho[1:1, :])), f, Val(1), ρp, σp)
    @test_throws "which differ" xc_evaluate!((; e = out.e), f, Val(1), ρ, σ)
end

@testitem "zk divides by the density" begin
    @test zk(-0.5, 2.0) == -0.25
    @test zk(-0.5, 0.0) == 0.0
    @test zk(-0.5, (1.0, 1.0)) == -0.25
    @test zk(1.0f0, 0.0f0) isa Float32
end

@testitem "plain disjoint Arrays take the dense point loop" setup = [ArrayFixtures] begin
    using .ArrayFixtures
    # The dense method of `_evaluate_points!` has no other branch, so plain Arrays that pass the
    # overlap check run the dense loop; a view runs the checked loop.
    for f in ArrayFixtures.functionals(Float64), polarized in (false, true)
        ρ, σ = ArrayFixtures.inputs(Float64, 12; polarized)
        args = ArrayFixtures.call(f, Val(1), ρ, σ)
        out = xc_outputs(args...)
        @test isnothing(PureXC._check_no_overlap(values(out), args[3:end]))
        dense = which(PureXC._evaluate_points!, typeof.((out, args...)))
        vargs = (args[1], args[2], view(args[3], axes(args[3])...), args[4:end]...)
        checked = which(PureXC._evaluate_points!, typeof.((out, vargs...)))
        generic = which(PureXC._evaluate_points!, Tuple{NamedTuple, Any, Val, AbstractArray})
        @test checked === generic && dense !== generic
        xc_evaluate!(out, args...)
        @test ArrayFixtures.agrees(out, f, Val(1), ρ, σ, axes(ρ, ndims(ρ)))
    end
end

# Outputs that are views with a logical index over the points, and a GGA without domain limits

# (its input predicate is the default); exact: the same point calls.

@testitem "array layer on logical-index output views and a GGA without domain limits" setup = [TestFunctionals] begin
    using .TestFunctionals: _TestGGA
    f = lda_x()
    ρ = [0.1, 0.2, 0.3]
    mask = [true, false, true, false, true]
    out = (; e = view(fill(NaN, 1, 5), :, mask), vrho = view(fill(NaN, 1, 5), :, mask))
    @test xc_evaluate!(out, f, Val(1), ρ) === out
    for j in eachindex(ρ)
        r = xc_derivatives(f, Val(1), ρ[j])
        @test (out.e[1, j], out.vrho[1, j]) == (r.e, r.vrho)
    end
    g = _TestGGA()
    σ = [0.5, 0.25, 0.125]
    outg = xc_evaluate!(xc_outputs(g, Val(1), ρ, σ), g, Val(1), ρ, σ)
    for j in eachindex(ρ)
        r = xc_derivatives(g, Val(1), ρ[j], σ[j])
        @test (outg.e[1, j], outg.vrho[1, j], outg.vsigma[1, j]) == (r.e, r.vrho, r.vsigma)
    end
end
