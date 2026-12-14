# The meta-GGA array layer against the point calls, on dense and wrapped arrays, with its input
# errors (fixtures of mgga_tests.jl).

@testitem "meta-GGA array layer equals the point calls" setup = [MGGAFixtures, MGGAArrays] begin
    using OffsetArrays
    using .MGGAArrays: functionals, inputs, agrees, istoy
    for T in (Float64, Float32), polarized in (false, true), f in functionals(T), K in 0:(istoy(f) || f isa PureXC.TPSSExchange ? 3 : 2)
        x = inputs(T, 30; polarized, thresholds = !istoy(f))
        k = Val(K)
        out = xc_outputs(f, k, x...)
        @test xc_evaluate!(out, f, k, x...) === out
        @test agrees(out, f, k, x...)
        # Views of a larger buffer with a stride, inputs and outputs.
        sv(a) = view(ndims(a) == 2 ? hcat(a, a) : vcat(a, a), ntuple(d -> d == ndims(a) ? (1:2:60) : Colon(), ndims(a))...)
        xv = map(sv, x)
        outv = map(sv, xc_outputs(f, k, xv...))
        xc_evaluate!(outv, f, k, xv...)
        @test agrees(outv, f, k, xv...)
        # OffsetArrays: offset points, and an offset spin dimension.
        xo = map(a -> ndims(a) == 1 ? OffsetArray(a, 6) : OffsetArray(a, -1, 6), x)
        outo = map(a -> OffsetArray(a, 3, 6), xc_outputs(f, k, x...))
        xc_evaluate!(outo, f, k, xo...)
        @test all(n -> parent(outo[n]) == out[n], keys(out))
        @test axes(xc_outputs(f, k, xo...).e, 2) == axes(xo[1], ndims(xo[1]))
        # Reshaped views of vectors.
        rs(a) = reshape(view(vec(copy(a)), :), size(a))
        xr = map(rs, x)
        outr = map(rs, xc_outputs(f, k, x...))
        xc_evaluate!(outr, f, k, xr...)
        @test all(n -> outr[n] == out[n], keys(out))
        # Several blocks of points, the last one ragged.
        y = inputs(T, 209; polarized, thresholds = !istoy(f))
        @test agrees(xc_evaluate!(xc_outputs(f, k, y...), f, k, y...), f, k, y...)
    end
end

# The dense loop (`Array`s) and the checked loop (views of them) give the same outputs, bit for
# bit, at point counts that are not multiples of the vector width times the interleave count, and
# over several blocks of the raised-seed test.
@testitem "meta-GGA dense and checked loops agree" setup = [MGGAFixtures, MGGAArrays] begin
    using .MGGAArrays: functionals, inputs, istoy
    for T in (Float64, Float32), polarized in (false, true), f in functionals(T), K in 0:2, n in (1, 7, 63, 65, 16385)
        x = inputs(T, n; polarized, thresholds = !istoy(f))
        k = Val(K)
        dense = xc_evaluate!(xc_outputs(f, k, x...), f, k, x...)
        xv = map(a -> view(a, axes(a)...), x)
        checked = xc_evaluate!(xc_outputs(f, k, xv...), f, k, xv...)
        @test isequal(dense, checked)
    end
end

@testitem "meta-GGA array layer rejects mismatched τ and outputs over τ" setup = [MGGAFixtures, MGGAArrays] begin
    using .MGGAFixtures: ToyTau
    using .MGGAArrays: inputs
    f = ToyTau()
    ρ, σ, τ = inputs(Float64, 10; polarized = false)
    out = xc_outputs(f, Val(1), ρ, σ, τ)
    @test_throws "ρ and τ must have the same axes" xc_evaluate!(out, f, Val(1), ρ, σ, τ[1:9])
    @test_throws "must all be vectors" xc_evaluate!(out, f, Val(1), ρ, σ, reshape(repeat(τ, 2), 2, :))
    @test_throws "xc: an output shares memory" xc_evaluate!(merge(out, (; vtau = reshape(τ, 1, :))), f, Val(1), ρ, σ, τ)
    @test_throws "xc: an output shares memory" xc_evaluate!(merge(out, (; e = reshape(view(τ, :), 1, :))), f, Val(1), ρ, σ, τ)
    ρp, σp, τp = inputs(Float64, 10; polarized = true)
    outp = xc_outputs(f, Val(1), ρp, σp, τp)
    @test_throws DimensionMismatch xc_evaluate!(outp, f, Val(1), ρp, σp, τp[:, 1:9])
    @test_throws "a polarized τ has two rows" xc_evaluate!(outp, f, Val(1), ρp, σp, τp[1:1, :])
    @test_throws "must all be vectors" xc_evaluate!(outp, f, Val(1), ρp, σp, τ)
    @test_throws "xc: an output shares memory" xc_evaluate!(merge(outp, (; vrho = τp)), f, Val(1), ρp, σp, τp)
    @test_throws "xc: an output shares memory" xc_evaluate!(merge(outp, (; vtau = view(τp, :, :))), f, Val(1), ρp, σp, τp)
    # Disjoint rows of one matrix are not shared memory.
    buf = zeros(4, 10)
    @test xc_evaluate!(merge(outp, (; vrho = view(buf, 1:2, :), vtau = view(buf, 3:4, :))), f, Val(1), ρp, σp, τp) isa NamedTuple
end

# An invalid τ at a point throws the message of `xc_derivatives` for the first invalid point, from
# the dense loop and from the checked one.
@testitem "meta-GGA array layer throws the input error of the first invalid τ" setup = [MGGAFixtures, MGGAArrays] begin
    using .MGGAArrays: functionals, inputs, istoy
    for T in (Float64, Float32), f in functionals(T)
        ρ, σ, τ = inputs(T, 70; polarized = false, thresholds = !istoy(f))
        τ[66], τ[68] = T(-1), T(NaN)
        @test_throws "xc: τ = -1.0 is negative" xc_evaluate!(xc_outputs(f, Val(1), ρ, σ, τ), f, Val(1), ρ, σ, τ)
        @test_throws "xc: τ = -1.0 is negative" xc_evaluate!(xc_outputs(f, Val(1), ρ, σ, τ), f, Val(1), ρ, σ, view(τ, :))
        ρp, σp, τp = inputs(T, 70; polarized = true, thresholds = !istoy(f))
        τp[2, 66], τp[1, 68] = T(-Inf), T(-1)
        @test_throws "xc: τβ = -Inf is not finite" xc_evaluate!(xc_outputs(f, Val(1), ρp, σp, τp), f, Val(1), ρp, σp, τp)
        @test_throws "xc: τβ = -Inf is not finite" xc_evaluate!(xc_outputs(f, Val(1), ρp, σp, τp), f, Val(1), ρp, σp, view(τp, :, :))
    end
end
