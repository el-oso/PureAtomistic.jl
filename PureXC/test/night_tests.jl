# The compact items of the nightly job (`test/night.toml`): one functional of each kind for the array layer, whose
# full versions run when their sources change.

# The array layer equals the point calls (==), both spins, over 209 points: pbe_c, b3lyp, tpss_x and scan_c, orders 0 to 2, through
# Array and a strided view, and the meta-GGAs also through OffsetArray and reshaped arrays.
@testitem "night: array layer equals the point calls" setup = [ArrayFixtures, MGGAFixtures, MGGAArrays] begin
    using .ArrayFixtures
    for polarized in (false, true), f in (pbe_c(Float64), b3lyp(Float64)), K in 0:2
        ρ, σ = ArrayFixtures.inputs(Float64, 209; polarized)
        args = ArrayFixtures.call(f, Val(K), ρ, σ)
        out = xc_outputs(args...)
        @test xc_evaluate!(out, args...) === out
        @test ArrayFixtures.agrees(out, f, Val(K), ρ, σ, axes(ρ, ndims(ρ)))
        vargs = (args[1], args[2], map(a -> view(a, axes(a)...), args[3:end])...)
        outv = xc_evaluate!(xc_outputs(vargs...), vargs...)
        @test all(n -> outv[n] == out[n], keys(out))
    end
    for polarized in (false, true), f in (tpss_x(Float64), scan_c(Float64)), K in 0:2
        MGGAArrays.check_layer(f, Val(K), MGGAArrays.inputs(Float64, 209; polarized, thresholds = true))
    end
end

# The checked loop (view, OffsetArray and reshaped outputs) allocates nothing: pbe_c and tpss_x at orders 0 and 2.
@testitem "night: the wrapped array layer allocates nothing" setup = [ArrayFixtures, WrappedAlloc, MGGAFixtures, MGGAArrays] begin
    using OffsetArrays
    WrappedAlloc.check(Float64; functionals = (pbe_c(Float64),), proof = false)
    allocated(out, f, k, x) = @allocated xc_evaluate!(out, f, k, x...)
    view_of(a) = view(a, axes(a)...)
    for polarized in (false, true), wrap in (view_of, a -> OffsetArray(a, 0, 0), a -> reshape(view(vec(a), :), size(a))), K in (0, 2)
        f = tpss_x(Float64)
        x = view_of.(MGGAArrays.inputs(Float64, 50; polarized, thresholds = false))
        out = map(wrap, xc_outputs(f, Val(K), x...))
        xc_evaluate!(out, f, Val(K), x...)
        @test allocated(out, f, Val(K), x) == 0
    end
end
