@testitem "gpu: values" tags = [:gpu] setup = [GPUBackend] begin
    using KernelAbstractions: supports_float64
    using PureXC: _evaluation_type
    for T in precisions, polarized in (false, true)
        for (f, n) in ((pbe_x(T), 2), (pbe_c(T), 2), (pbe(T), 2), (scan_x(T), 3), (tpss_x(T), 3)), k in (Val(0), Val(1), Val(2))
            x = inputs(T, n, polarized)
            host = xc_evaluate!(xc_outputs(f, k, x...), f, k, x...)
            out = map(blank, host)
            if !supports_float64(backend) && Base.get_extension(PureXC, :PureXCGPUExt)._needs_float64(T, f, k)
                @test_throws "this device has no Float64" xc_evaluate!(device, out, f, k, map(upload, x)...)
                continue
            end
            @test xc_evaluate!(device, out, f, k, map(upload, x)...) === out
            @test all(((d, h),) -> Array(d) == h, zip(out, host))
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
    expected = message(() -> xc_evaluate!(xc_outputs(f, k, ρ, σ), f, k, ρ, σ))
    @test expected != "no error"
    @test message(() -> xc_evaluate!(device, map(upload, host), f, k, upload(ρ), upload(σ))) == expected
    # The next call of the same device does not see the point of the last one.
    out = map(blank, host)
    xc_evaluate!(device, out, f, k, upload(abs.(ρ)), upload(σ))
    @test all(((d, h),) -> Array(d) == h, zip(out, host))
    @test iszero(Array(device.status)[1])
    @test_throws DimensionMismatch xc_evaluate!(device, out, f, k, upload(ρ), upload(σ[1:3]))
    # An integral that has no form for a device in Float32, alone and in a sum, is refused on every device.
    for name in (:soft_1d_x, :exponential_1d_x, :fd_lb94_x)
        g = math_functional(Val(name), Float32, Float32)
        x = inputs(Float32, family(g) === :lda ? 1 : 2, false)
        for h in (g, XC(((0.5f0, g), (1.0f0, pbe_x(Float32)))))
            y = h === g ? x : inputs(Float32, 2, false)
            @test_throws "integral of this functional does not compile" xc_evaluate!(device, map(blank, xc_outputs(h, k, y...)), h, k, map(upload, y)...)
        end
    end
    none = map(a -> upload(a[:, 1:0]), host)
    @test xc_evaluate!(device, none, f, k, upload(T[]), upload(T[])) === none
    # A call allocates no array: its host bytes, those of the launch, are far below one byte per point.
    n = 200_000
    many = map(upload, inputs(T, 2, false; m = n))
    out = map(upload, xc_outputs(f, k, inputs(T, 2, false; m = n)...))
    xc_evaluate!(device, out, f, k, many...)
    bytes = minimum(_ -> @allocated(xc_evaluate!(device, out, f, k, many...)), 1:3)
    println("gpu: host bytes of a call: ", bytes)
    @test bytes < n ÷ 2
end

# An invalid value in any input at any place gives the CPU's error, and the outputs at that point keep what they held.
@testitem "gpu: invalid points" tags = [:gpu] setup = [GPUBackend] begin
    T, k, m = first(precisions), Val(1), 3
    message(g) = try
        g()
        "no error"
    catch err
        sprint(showerror, err)
    end
    for (f, n) in ((pbe_x(T), 2), (scan_x(T), 3)), polarized in (false, true)
        x = inputs(T, n, polarized; m)
        host = xc_evaluate!(xc_outputs(f, k, x...), f, k, x...)
        for i in 1:n, place in eachindex(x[i]), v in T[-1, NaN, Inf]
            y = map(copy, x)
            y[i][place] = v
            expected = message(() -> xc_evaluate!(xc_outputs(f, k, y...), f, k, y...))
            out = map(blank, host)
            @test expected != "no error"
            @test message(() -> xc_evaluate!(device, out, f, k, map(upload, y)...)) == expected
            @test iszero(Array(device.status)[1])
            j = polarized ? cld(place, size(x[i], 1)) : place
            others = setdiff(1:m, j)
            @test all(((d, h),) -> all(isnan, Array(d)[:, j]) && Array(d)[:, others] == h[:, others], zip(out, host))
        end
    end
end

# Valid points that the comparisons without roots do not accept: a density of −0.0, and a reduced gradient close below its limit.
@testitem "gpu: valid points near a limit" tags = [:gpu] setup = [GPUBackend] begin
    ext = Base.get_extension(PureXC, :PureXCGPUExt)
    for T in precisions
        f, k = pbe_x(T), Val(1)
        n = T(1.0e-3)
        c, limit = PureXC._pbe_x_c3(T), PureXC._exchange_s2_max(f, T, k)
        σ = T(0.99) * limit * (c * T(cbrt(big(n))^8))
        x = (T[-0.0, n, n], T[0.1, σ, 0.1])
        @test [ext._inputs_sure(f, k, x[1][j], x[2][j]) for j in 1:3] == [false, false, true]
        @test all(j -> PureXC._inputs_ok(f, k, x[1][j], x[2][j]), 1:3)
        host = xc_evaluate!(xc_outputs(f, k, x...), f, k, x...)
        out = xc_evaluate!(device, map(blank, host), f, k, map(upload, x)...)
        @test all(((d, h),) -> Array(d) == h, zip(out, host))
    end
    # At every valid point of the oracle grid, below the limits, they do.
    Base.include(@__MODULE__, joinpath(pkgdir(PureXC), "test", "libxc", "grid.jl"))
    for T in precisions, (family, f) in ((:gga, pbe_c(T)), (:mgga, tpss_c(T))), spin in (:restricted, :polarized)
        points = filter(p -> is_above(p, thresholds_of(f)) && PureXC._inputs_ok(f, Val(1), p...), [map(y -> T.(y), p) for p in grid_points(family, spin)])
        @test all(p -> ext._inputs_sure(f, Val(1), p...), points)
    end
end

# σ at and above 2^64 in either channel, where pbe_x in Float64 leaves the generated formula: the values are those of the CPU.
@testitem "gpu: pbe_x at large gradients" tags = [:gpu] setup = [GPUBackend] begin
    for T in precisions, k in (Val(1), Val(2))
        f, a, b = pbe_x(T), T(0x1p64), nextfloat(T(0x1p64))
        !(Float64 in precisions) && PureXC._evaluation_type(f, T, k) === Float64 && continue
        for x in (
                (T[1, 1, 0.3], T[a, b, 0.1]),
                (T[1 1 1 0.3; 1 1 1 0.2], T[a b 0.1 0.1; 0 0 0 0; 0.1 a b 0.1]),
            )
            host = xc_evaluate!(xc_outputs(f, k, x...), f, k, x...)
            out = xc_evaluate!(device, map(blank, host), f, k, map(upload, x)...)
            @test all(((d, h),) -> Array(d) == h, zip(out, host))
        end
    end
end

@testitem "gpu: potentials" tags = [:gpu] setup = [GPUBackend] begin
    for T in precisions, polarized in (false, true), (name, n) in ((:tih_xc, 1), (:lb_x, 2), (:lbm_x, 2), (:bj06_x, 4), (:rpp09_x, 4), (:tb09_x, 4), (:prhg07_prp10_2d_x, 4))
        x = inputs(T, n, polarized)
        P = Float64 in precisions ? Float64 : T
        f = math_functional(Val(name), T, P)
        if name === :prhg07_prp10_2d_x && P === Float32
            @test_throws "this device has no Float64" xc_potential!(device, blank(zeros(T, polarized ? 2 : 1, 3)), f, map(upload, x)...)
            continue
        end
        host = [p for v in xc_potential.(Ref(f), (polarized ? map(Tuple, eachcol(a)) : a for a in x)...) for p in v]
        v = blank(zeros(T, polarized ? 2 : 1, 3))
        @test xc_potential!(device, v, f, map(upload, x)...) === v
        @test isapprox(vec(Array(v)), host; rtol = 1.0e3 * eps(T))
        @test_throws "takes the first $n of" xc_potential!(device, v, f, map(upload, inputs(T, n == 1 ? 2 : 1, polarized))...)
        P === T || continue
        x[end][2] = T(NaN)
        @test_throws "is not finite" xc_potential!(device, v, f, map(upload, x)...)
        @test iszero(Array(device.status)[1])
    end
    T = Float32
    f = math_functional(Val(:tih_xc), T)
    Float64 in precisions || @test_throws "this device has no Float64" xc_potential!(device, blank(zeros(T, 1, 3)), f, map(upload, inputs(T, 1, false))...)
    @test_throws "has 2 rows" xc_potential!(device, blank(zeros(T, 2, 3)), f, map(upload, inputs(T, 1, false))...)
    none = upload(zeros(T, 1, 0))
    P = Float64 in precisions ? Float64 : T
    @test xc_potential!(device, none, math_functional(Val(:tih_xc), T, P), upload(T[])) === none
end

@testitem "gpu: strict scan" tags = [:gpu] setup = [GPUBackend] begin
    using StrictMode, StrictModeTest
    ext = Base.get_extension(PureXC, :PureXCGPUExt)
    T = first(precisions)
    f, k, x = pbe_x(T), Val(1), inputs(T, 2, false)
    out = map(upload, xc_outputs(f, k, x...))
    xc_evaluate!(device, out, f, k, map(upload, x)...)
    v = math_functional(Val(:tih_xc), T, T)
    xc_potential!(device, upload(zeros(T, 1, 3)), v, upload(x[1]))
    @test isnothing(ext.Launch.check_points(v, (x[1],)))
    passes(fs, names) = all(f -> f.status !== :fail, fs) && names ⊆ [Symbol(f.func) for f in fs if f.status === :pass]
    names = [:has_float64, :xc_evaluate!, :read_status!, :xc_device, :xc_potential!, :check_points]
    @test passes(audit(ext.Launch; sweep = true, guarantees = (:typestable,), dispatch_suggest = false), names)
    all_of(f, signatures) = [(f, s) for s in signatures]
    proved(sigs, guarantees) = iszero(StrictMode.nfailures(test_signatures(sigs; guarantees)))
    @test proved([all_of(ext._evaluate_item!, ext._ITEM_SIGNATURES); all_of(ext._potential_item!, ext._POTENTIAL_SIGNATURES)], (:typestable, :noboxing, :noalloc))
    sums = [(S, typeof(g)) for S in (Float32, Float64) for g in (pbe_c(S), pbe(S))]
    sigs = Any[(ext._check_precision, (Bool, Type{S}, F, Val{2})) for (S, F) in sums]
    append!(sigs, [(ext._needs_float64, (Type{S}, F, Val{2})) for (S, F) in sums])
    append!(sigs, [(PureXC._check_potential_arrays, (typeof(v), Int)), (ext._potential_ok, (Float64,)), (ext._potential_ok, (NTuple{2, T}, NTuple{3, T}, NTuple{2, T}, NTuple{2, T}))])
    @test proved(sigs, (:typestable, :noboxing))
    # Of a sum, one term in Float64 is enough.
    @test ext._needs_float64(Float32, pbe(Float32), Val(2)) && ext._needs_float64(Float64, pbe_x(Float64), Val(0))
    @test !ext._needs_float64(Float32, pbe_x(Float32), Val(2)) && ext._needs_float64(Float32, mpw91_x(Float32), Val(0))
end

# A functional of each class of special function of the generated formulas: a root by Newton's method, the exponential
# integral, a Bessel function with an integral, the Lambert W function, the error function of the screened exchange, erfc,
# the attenuation of an exchange functional, a sine, and a power that is not a third.
# The device has its own exp, log and sin, which may round differently from those of Julia.
@testitem "gpu: generated functionals" tags = [:gpu] setup = [GPUBackend] begin
    T, k = Float64, Val(1)
    for name in (T in precisions ? (:am05_x, :ft97_c, :soft_1d_x, :prhg07_2d_x, :hse06_xc, :lypr_c, :ityh_x, :revtca_c, :hl_c) : ())
        f = math_functional(Val(name), T)
        x = inputs(T, family(f) === :lda ? 1 : family(f) === :gga ? 2 : f isa PureXC.AbstractLaplacianMGGA ? 4 : 3, true)
        host = xc_evaluate!(xc_outputs(f, k, x...), f, k, x...)
        out = xc_evaluate!(device, map(blank, host), f, k, map(upload, x)...)
        @test all(((d, h),) -> isapprox(Array(d), h; rtol = 1.0e4 * eps(T)), zip(out, host))
    end
    # The two energies of hl_c, at ζ = 0 and 1, are equal, and the second derivative of the factor beside their difference is 6e9 here.
    if T in precisions
        f, x = math_functional(Val(:hl_c), T), (reshape([1.3976879784595914e-14, 125.89254117941674], 2, 1),)
        host = xc_evaluate!(xc_outputs(f, Val(2), x...), f, Val(2), x...)
        out = xc_evaluate!(device, map(blank, host), f, Val(2), map(upload, x)...)
        @test all(((d, h),) -> Array(d) == h, zip(out, host))
        @test isapprox(host.v2rho2[1], -5.922553610220482e-5; rtol = 1.0e-13)
    end
end

# The extension on CUDA, which no other backend loads. Without it the values above differ on CUDA.
@testitem "gpu: compiler options of CUDA" tags = [:gpu] setup = [GPUBackend] begin
    using KernelAbstractions, StrictMode, StrictModeTest
    ext = Base.get_extension(PureXC, :PureXCCUDAExt)
    @test isnothing(ext) == (nameof(typeof(backend)) !== :CUDABackend)
    if !isnothing(ext)
        launch = Base.get_extension(PureXC, :PureXCGPUExt).Launch
        for kernel in (launch.evaluate_kernel!(backend), launch.potential_kernel!(backend))
            @test KernelAbstractions.compiler_options(kernel) == (; fma_contraction = false)
            @test iszero(StrictMode.nfailures(test_signatures([(KernelAbstractions.compiler_options, (typeof(kernel),))]; guarantees = (:typestable, :noboxing))))
        end
    end
end
