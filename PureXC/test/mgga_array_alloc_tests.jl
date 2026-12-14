# The meta-GGA array layer allocates nothing (fixtures of mgga_tests.jl).

@testitem "meta-GGA array layer allocates nothing" tags = [:checks] setup = [MGGAFixtures, MGGAArrays] begin
    using StrictModeTest
    using .MGGAArrays: functionals, inputs, istoy
    # A function barrier, so that `@allocated` measures the call alone.
    allocated(out, f, k, x) = @allocated xc_evaluate!(out, f, k, x...)
    for T in (Float64, Float32), polarized in (false, true), f in functionals(T), wrap in (identity, a -> view(a, axes(a)...))
        ρ, σ, τ = map(wrap, inputs(T, 50; polarized, thresholds = !istoy(f)))
        out = xc_outputs(f, Val(2), ρ, σ, τ)
        xc_evaluate!(out, f, Val(2), ρ, σ, τ)
        @test allocated(out, f, Val(2), (ρ, σ, τ)) == 0
        # @test_noalloc throws a StrictViolation unless AllocCheck proves the call allocation-free.
        @test (@test_noalloc xc_evaluate!(out, f, Val(2), ρ, σ, τ)) === out
    end
    # Outputs that are views, OffsetArrays and reshapes, for one toy and one shipped meta-GGA.
    using OffsetArrays
    using .MGGAFixtures: ToyTau
    for T in (Float64, Float32), polarized in (false, true), f in (ToyTau(T), tpss_x(T))
        x = inputs(T, 50; polarized, thresholds = !istoy(f))
        for outwrap in (a -> view(a, axes(a)...), a -> OffsetArray(a, 0, 0), a -> reshape(view(vec(a), :), size(a)))
            out = map(outwrap, xc_outputs(f, Val(2), x...))
            xc_evaluate!(out, f, Val(2), x...)
            @test allocated(out, f, Val(2), x) == 0
            @test (@test_noalloc xc_evaluate!(out, f, Val(2), x[1], x[2], x[3])) === out
        end
    end
end
