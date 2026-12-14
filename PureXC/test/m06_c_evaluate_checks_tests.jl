# `xc_evaluate!` of `m06l_c` allocates nothing on dense and wrapped arrays.

# `xc_evaluate!` of m06l_c and m062x_c on dense and wrapped arrays of both number types and spin cases, at both
# orders the point layer is proved at.
@testitem "m06l_c xc_evaluate! allocates nothing" tags = [:checks] begin
    using StrictModeTest
    for T in (Float64, Float32), build in (m06l_c, m062x_c), polarized in (false, true), K in (1, 2), wrap in (identity, a -> view(a, axes(a)...))
        f = build(T)
        ρ = polarized ? repeat(T[0.2, 0.1], 1, 8) : fill(T(0.3), 8)
        σ = polarized ? repeat(T[0.01, 0.002, 0.005], 1, 8) : fill(T(0.02), 8)
        τ = polarized ? repeat(T[0.25, 0.15], 1, 8) : fill(T(0.5), 8)
        out = map(wrap, xc_outputs(f, Val(K), ρ, σ, τ))
        xc_evaluate!(out, f, Val(K), ρ, σ, τ)
        # @test_noalloc throws a StrictViolation unless AllocCheck proves the call allocation-free.
        @test (@test_noalloc xc_evaluate!(out, f, Val(K), ρ, σ, τ)) === out
    end
end
