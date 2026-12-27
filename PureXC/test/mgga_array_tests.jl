# The meta-GGA array layer against the point calls, on dense and wrapped arrays, with its input
# errors (fixtures of mgga_tests.jl).

# The shipped meta-GGAs and the toys, one functional per code path of the loop (tpss_x, tpss_c, scan_x, scan_c, m06l_x, m06l_c, and sums
# of terms of one type or of two), both spins, over 209 points: three blocks of 64 and a rest, with points at the density thresholds.
# Every functional is checked with Array and strided view inputs and outputs in Float64 at orders 0 to 2. The wrapper code does not
# depend on the functional, so OffsetArray and reshaped inputs and outputs, Float32 and order 3 are checked for tpss_x alone. The
# output axes follow the inputs.
@testitem "meta-GGA array layer equals the point calls" setup = [MGGAFixtures, MGGAArrays] begin
    using .MGGAArrays: functionals, inputs, check_layer, istoy
    # The last of `functionals` is m062x_c, which differs from m06l_c in its parameters only; it enters through the sum below.
    shipped(T) = (
        Base.front(functionals(T))..., scan_x(T), XC(((1, scan_x(T)), (0.5, scan_x(T)))), m06l_x(T), XC(((1, m06l_x(T)), (0.5, m06l_x(T)))),
        XC(((1, m06l_c(T)), (0.5, m062x_c(T)))),
    )
    for polarized in (false, true), f in shipped(Float64), K in 0:2
        check_layer(f, Val(K), inputs(Float64, 209; polarized, thresholds = !istoy(f)); wrapped = false)
    end
    for T in (Float64, Float32), polarized in (false, true), K in 0:3
        check_layer(tpss_x(T), Val(K), inputs(T, 209; polarized, thresholds = true))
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
