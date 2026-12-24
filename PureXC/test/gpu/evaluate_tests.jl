@testitem "gpu: values" tags = [:gpu] setup = [GPUBackend] begin
    using KernelAbstractions: supports_float64
    using PureXC: _evaluation_type
    for T in precisions
        ρ, σ, τ = T[0.3, 0.01], T[0.2, 0.5], T[0.2, 3.0]
        ρ2, σ2, τ2 = T[0.2 0.3; 0.1 0.3], T[0.01 0.1; 0.005 0.05; 0.02 0.1], T[0.1 0.2; 0.1 0.2]
        for (f, points) in (
                    (pbe_x(T), ((ρ, σ), (ρ2, σ2))), (pbe_c(T), ((ρ, σ), (ρ2, σ2))), (scan_x(T), ((ρ, σ, τ), (ρ2, σ2, τ2))),
                ), x in points, k in (Val(0), Val(1), Val(2))
            host = xc_evaluate!(xc_outputs(f, k, x...), f, k, x...)
            device = map(a -> upload(fill!(copy(a), T(NaN))), host)
            if _evaluation_type(f, T, k) === Float64 && !supports_float64(backend)
                @test_throws "this device has no Float64" xc_evaluate!(backend, device, f, k, map(upload, x)...)
                continue
            end
            @test xc_evaluate!(backend, device, f, k, map(upload, x)...) === device
            for (d, h) in zip(device, host)
                @test isapprox(Array(d), h; rtol = 100 * eps(T))
            end
        end
    end
end

@testitem "gpu: errors" tags = [:gpu] setup = [GPUBackend] begin
    T = first(precisions)
    f, k = pbe_x(T), Val(1)
    ρ, σ = T[0.1, 0.2, -1, 0.4], T[0.1, 0.1, 0.1, 0.1]
    host = xc_evaluate!(xc_outputs(f, k, abs.(ρ), σ), f, k, abs.(ρ), σ)
    message(g) = try
        g()
        "no error"
    catch err
        sprint(showerror, err)
    end
    # The host evaluates the invalid point again and throws the error of the CPU.
    expected = message(() -> xc_evaluate!(xc_outputs(f, k, ρ, σ), f, k, ρ, σ))
    @test expected != "no error"
    @test message(() -> xc_evaluate!(backend, map(upload, host), f, k, upload(ρ), upload(σ))) == expected
    @test_throws DimensionMismatch xc_evaluate!(backend, map(upload, host), f, k, upload(ρ), upload(σ[1:3]))
    none = map(a -> upload(a[:, 1:0]), host)
    @test xc_evaluate!(backend, none, f, k, upload(T[]), upload(T[])) === none
    # The points that the host evaluates are written back to the device, and no others.
    ext = Base.get_extension(PureXC, :PureXCGPUExt)
    device = map(a -> upload(zero(a)), host)
    ext.Launch.evaluate_on_host(device, f, k, [2, 4], (upload(ρ), upload(σ)))
    @test all(((d, h),) -> Array(d)[:, [2, 4]] == h[:, [2, 4]] && iszero(Array(d)[:, [1, 3]]), zip(device, host))
end

@testitem "gpu: strict scan" tags = [:gpu] setup = [GPUBackend] begin
    using StrictMode, StrictModeTest
    ext = Base.get_extension(PureXC, :PureXCGPUExt)
    T = first(precisions)
    f, k, ρ, σ = pbe_x(T), Val(1), T[0.1, 0.2], T[0.1, 0.1]
    out = map(upload, xc_outputs(f, k, ρ, σ))
    xc_evaluate!(backend, out, f, k, upload(ρ), upload(σ))
    ext.Launch.evaluate_on_host(out, f, k, [1], (upload(ρ), upload(σ)))
    passes(fs, names) = all(f -> f.status !== :fail, fs) && names ⊆ [Symbol(f.func) for f in fs if f.status === :pass]
    @test passes(audit(ext.Launch; sweep = true, guarantees = (:typestable,), dispatch_suggest = false), [:has_float64, :xc_evaluate!, :evaluate_on_host])
    @test iszero(StrictMode.nfailures(test_signatures([(ext._evaluate_item!, s) for s in ext._ITEM_SIGNATURES]; guarantees = (:typestable, :noboxing, :noalloc))))
    sums = [(S, typeof(g)) for S in (Float32, Float64) for g in (pbe_c(S), pbe(S))]
    sigs = Any[(ext._check_precision, (Bool, Type{S}, F, Val{2})) for (S, F) in sums]
    append!(sigs, [(ext._needs_float64, (Type{S}, F, Val{2})) for (S, F) in sums])
    append!(sigs, [(ext._host_points, (A, Vector{Int})) for S in (Float32, Float64) for A in (Vector{S}, Matrix{S})])
    @test iszero(StrictMode.nfailures(test_signatures(sigs; guarantees = (:typestable, :noboxing))))
    # Of a sum, one term in Float64 is enough.
    @test ext._needs_float64(Float32, pbe(Float32), Val(2)) && ext._needs_float64(Float64, pbe_x(Float64), Val(0))
    @test !ext._needs_float64(Float32, pbe_x(Float32), Val(2))
end

# A functional of each class of special function of the generated formulas: a root by Newton's method, the exponential
# integral, a Bessel function with an integral, the Lambert W function, the error function of the screened exchange, erfc,
# the attenuation of an exchange functional, a sine, and a power that is not a third.
@testitem "gpu: generated functionals" tags = [:gpu] setup = [GPUBackend] begin
    names = (:am05_x, :ft97_c, :soft_1d_x, :prhg07_2d_x, :hse06_xc, :lypr_c, :ityh_x, :revtca_c, :hl_c)
    T, k = Float64, Val(1)
    ρ2, σ2, τ2, l2 = T[0.2 0.3 0.4; 0.1 0.3 0.05], T[0.01 0.1 0.3; 0.005 0.05 0.01; 0.02 0.1 0.004], T[0.1 0.2 0.5; 0.1 0.2 0.3], T[0.1 -0.2 0.3; 0.2 0.1 -0.1]
    for name in (T in precisions ? names : ())
        f = math_functional(Val(name), T)
        x = family(f) === :lda ? (ρ2,) : family(f) === :gga ? (ρ2, σ2) : f isa PureXC.AbstractLaplacianMGGA ? (ρ2, σ2, l2, τ2) : (ρ2, σ2, τ2)
        host = xc_evaluate!(xc_outputs(f, k, x...), f, k, x...)
        device = xc_evaluate!(backend, map(a -> upload(fill!(copy(a), T(NaN))), host), f, k, map(upload, x)...)
        for (d, h) in zip(device, host)
            @test isapprox(Array(d), h; rtol = 1.0e4 * eps(T))
        end
    end
end
