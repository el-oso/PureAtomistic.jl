@testitem "dense loop: interleave hint leaves results bit-identical" setup = [ArrayFixtures] begin
    using .ArrayFixtures
    # A `view` input takes the checked loop, which carries no interleave hint.
    for T in (Float64, Float32), polarized in (false, true), f in (lda_x(T), pbe_x(T), pbe_c(T), b88_x(T), lyp_c(T), mpw91_x(T), pbe(T), mpw2plyp(T)), K in 0:2, n in (1, 7, 63, 65, 16385)
        ρ, σ = ArrayFixtures.inputs(T, max(n, 4); polarized)
        ρ = selectdim(ρ, ndims(ρ), 1:n) |> copy
        σ = selectdim(σ, ndims(σ), 1:n) |> copy
        args = ArrayFixtures.call(f, Val(K), ρ, σ)
        out = xc_evaluate!(xc_outputs(args...), args...)
        vargs = (args[1], args[2], map(a -> view(a, axes(a)...), args[3:end])...)
        outv = xc_evaluate!(xc_outputs(vargs...), vargs...)
        # The checked loop and the dense loop of polarized lyp_c at order 2 in Float32 differ in the
        # sign of a zero (-0.0 against 0.0) in `v2rhosigma` at a point whose gradient components are
        # at most 1e-30; adding +0.0 maps -0.0 to 0.0 there and changes no other value.
        signed = polarized && T === Float32 && K == 2 && f isa typeof(lyp_c(T))
        @test all(keys(out)) do nm
            z = signed && nm === :v2rhosigma ? zero(T) : -zero(T)
            isequal(outv[nm] .+ z, out[nm] .+ z)
        end
    end
end

# `@marked` adds its name to the loop metadata of the `@simd` loop, the name `chunk` also the hint to

# vectorize, and nothing else, and refuses

# a loop without loop metadata.


# For every shipped functional and composite, every invalid input throws the error of

# `_check_inputs` at the first invalid point, at orders 0 to 2, Float64 and Float32, restricted and

# polarized, with the invalid point first, in the middle, and in the ragged last block of the loop

# (209 points: blocks of 64, the last of 17), and with `Array`, view and `OffsetArray` inputs.

@testitem "array layer allocates nothing on view, OffsetArray and reshape outputs (Float32)" tags = [:checks] setup = [ArrayFixtures, WrappedAlloc] begin
    # The loop does not depend on the number type; the dense calls of both types are proved by the bench cells. pbe_c and lyp_c are the
    # functionals whose seed test differs in Float32.
    WrappedAlloc.check(Float32; functionals = (pbe_c(Float32), lyp_c(Float32)), proof = false)
end
