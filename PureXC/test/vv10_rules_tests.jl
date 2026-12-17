# The VV10 term: its parameters and pointwise ingredients (κ, ω₀ and their first partials).

# The closed forms (V3), (V4), (V7) of the VV10 spec in 256-bit BigFloat at exact inputs, and the rows
# of its section 11 (decimal inputs, printed as Float64).
@testmodule VV10Reference begin
    using PureTaylor
    export closed_point, ROWS, big_constants, exact_vv10, vv10_gradient, G3, g3_grid

    const PI = big(pi)

    # K_κ b and β(b) at 256 bits.
    big_constants(b) = setprecision(BigFloat, 256) do
        (3 * PI / 2 * (9 * PI)^(-big(1) / 6) * big(b), (3 / big(b)^2)^(big(3) / 4) / 32)
    end

    # (κ, ω₀, ∂κ/∂n, ∂ω₀/∂n, ∂ω₀/∂γ) from the closed forms, with the parameters kb = K_κ b, C and
    # fp3 = 4π/3 given as BigFloats (rounded constants of a functional, or exact).
    function closed_point(n, g, kb, C, fp3 = 4 * PI / 3)
        return setprecision(BigFloat, 256) do
            n, g, kb, C = big(n), big(g), big(kb), big(C)
            κ = kb * sqrt(cbrt(n))
            x = g / n^2
            ω = sqrt(C * x^2 + fp3 * n)
            (κ, ω, κ / (6n), (fp3 - 4C * x^2 / n) / (2ω), C * x / (n^2 * ω))
        end
    end

    # (E, e, vrho, vsigma, A, U, W) of (V10) in 256-bit BigFloat at the exact inputs of the grid; points
    # with n below `thr` are dropped (zero entries).
    function exact_vv10(r, w, n, g, b, C, thr)
        return setprecision(BigFloat, 256) do
            N = length(w)
            keep = [i for i in 1:N if n[i] >= thr]
            bb, CC, pi_ = big(b), big(C), big(pi)
            kb = 3 * pi_ / 2 * (9 * pi_)^(-big(1) / 6) * bb
            beta = (3 / bb^2)^(big(3) / 4) / 32
            κ = Dict(i => kb * sqrt(cbrt(big(n[i]))) for i in keep)
            ω = Dict(i => sqrt(CC * (big(g[i]) / big(n[i])^2)^2 + 4 * pi_ * big(n[i]) / 3) for i in keep)
            A, U, W, e, vrho, vsigma = (zeros(BigFloat, N) for _ in 1:6)
            for i in keep, j in keep
                R2 = sum((big(r[d, i]) - big(r[d, j]))^2 for d in 1:3)
                gi, gj = ω[i] * R2 + κ[i], ω[j] * R2 + κ[j]
                phi = -3 / (2 * gi * gj * (gi + gj))
                q = big(w[j]) * big(n[j])
                A[i] += q * phi
                U[i] -= q * phi * (1 / gi + 1 / (gi + gj))
                W[i] -= q * R2 * phi * (1 / gi + 1 / (gi + gj))
            end
            for i in keep
                x = big(g[i]) / big(n[i])^2
                dk = κ[i] / (6 * big(n[i]))
                dwn = (4 * pi_ / 3 - 4 * CC * x^2 / big(n[i])) / (2 * ω[i])
                dwg = CC * x / (big(n[i])^2 * ω[i])
                e[i] = big(n[i]) * (beta + A[i] / 2)
                vrho[i] = beta + A[i] + big(n[i]) * (dk * U[i] + dwn * W[i])
                vsigma[i] = big(n[i]) * dwg * W[i]
            end
            (sum(big(w[i]) * e[i] for i in 1:N), e, vrho, vsigma, A, U, W)
        end
    end

    # The discrete energy β Σ w n + ½ Σ_ij q_i q_j Φ_ij of (V10) in the number type of n and g (BigFloat
    # or a series over BigFloat), for the derivative oracle.
    function vv10_energy(r, w, n, g, b, C, thr)
        keep = [i for i in eachindex(n) if PureTaylor.value(n[i]) >= thr]
        pi_ = big(pi)
        kb = 3 * pi_ / 2 * (9 * pi_)^(-big(1) / 6) * b
        beta = (3 / b^2)^(big(3) / 4) / 32
        κ = Dict(i => kb * sqrt(cbrt(n[i])) for i in keep)
        ω = Dict(i => sqrt(C * (g[i] / n[i]^2)^2 + 4 * pi_ * n[i] / 3) for i in keep)
        E = zero(first(values(κ)) + first(values(ω)))
        for i in keep
            E += beta * w[i] * n[i]
            for j in keep
                R2 = sum((big(r[d, i]) - big(r[d, j]))^2 for d in 1:3)
                gi, gj = ω[i] * R2 + κ[i], ω[j] * R2 + κ[j]
                E += -3 * w[i] * n[i] * w[j] * n[j] / (4 * gi * gj * (gi + gj))
            end
        end
        return E
    end

    # ∂E/∂n_i and ∂E/∂γ_i of `vv10_energy`, by a first-order series in (n_i, γ_i) at each point.
    function vv10_gradient(r, w, n, g, b, C, thr)
        B = BigFloat
        nb, gb, wb = B.(n), B.(g), B.(w)
        dn, dg = similar(nb), similar(gb)
        for i in eachindex(nb)
            ns = [PureTaylor.variable(Val(2), Val(1), Val(1), nb[j], j == i ? one(B) : zero(B)) for j in eachindex(nb)]
            gs = [PureTaylor.variable(Val(2), Val(1), Val(2), gb[j], j == i ? one(B) : zero(B)) for j in eachindex(gb)]
            d = PureTaylor.derivatives(vv10_energy(r, wb, ns, gs, B(b), B(C), thr), (one(B), one(B)))
            dn[i], dg[i] = d[2], d[3]
        end
        return dn, dg
    end

    # The three-point grid G3 of the spec.
    const G3 = (
        r = [0.0 1.5 0.0; 0.0 0.0 2.0; 0.0 0.0 1.0],
        w = [0.5, 1.25, 2.0],
        n = [0.3, 0.05, 0.001],
        g = [0.2, 1.0e-3, 1.0e-7],
    )
    g3_grid() = (r = copy(G3.r), w = copy(G3.w), n = copy(G3.n), g = copy(G3.g))

    # (n, γ, κ, ω₀, ∂κ/∂n, ∂ω₀/∂n, ∂ω₀/∂γ) at b = 6, C = 0.01, section 11 of the spec.
    const ROWS = (
        (0.1, 0.01, 11.036388630025076, 0.6548885557700936, 18.393981050041795, 2.8926984380808833, 1.5269773630783399),
        (0.3, 0.2, 13.254006957481373, 1.1428122231956133, 7.363337198600762, 1.544590580647971, 0.21605787480683064),
        (0.001, 1.0e-6, 5.122637822853543, 0.11911670833592738, 853.7729704755906, -150.3198430157275, 83951.27887347648),
        (10.0, 0.0, 23.777178517199484, 6.472086375185664, 0.39628630861999137, 0.3236043187592832, 0.0),
        (1.0e-13, 4.0e-26, 0.11036388630025076, 0.4000000000005236, 1.8393981050041794e11, -7.999999999984292e12, 9.99999999998691e24),
    )
end

@testitem "VV10 constants" setup = [VV10Reference] begin
    using .VV10Reference
    # K_κ of the spec, and β at the three parameter sets: (b) within 4 eps of the spec's value.
    @test vv10(b = 1.0).kb == 2.6998671913905574
    for (b, C, beta) in ((5.9, 0.0093, 0.0049706472663956095), (6.0, 0.01, 0.0048469003078234355), (6.3, 0.0089, 0.004504847965694437))
        t = vv10(; b, C)
        @test abs(t.beta - beta) <= 4 * eps(beta)
        @test t.beta == Float64(big_constants(b)[2])
        @test t.kb == Float64(big_constants(b)[1])
        @test (t.b, t.C) == (b, C) == nlc_parameters(t)
    end
    @test round(vv10().beta; sigdigits = 3) == 0.00497
    # The defaults are those of Libxc's gga_xc_vv10.
    @test (vv10().b, vv10().C, vv10().density) == (5.9, 0.0093, 1.0e-15)
    # Constants are rounded once from 256 bits, in every number type.
    for T in (Float32, Float64, BigFloat)
        t = vv10(T; b = T(6), C = T(0.01))
        @test t.kb == T(big_constants(6)[1]) && t.beta == T(big_constants(6)[2])
    end
    for T in (Float32, Float64)
        @test PureXC._vv10_fp3(T) == T(4 * big(pi) / 3)
    end
    # The Float32 threshold is at least floatmin(Float32).
    @test vv10(Float32; density_threshold = 1.0e-45).density == floatmin(Float32)
    @test vv10(Float32).density == 1.0f-15
    @test vv10(Float64; density_threshold = 0.0).density == floatmin(Float64)
    @test vv10(BigFloat).density == parse(BigFloat, "1e-15")
end

# The Float32 and Float64 constants come from double-double arithmetic; they equal the 256-bit values rounded
# once over the whole exponent range, subnormal β and the overflow of kb included.
@testitem "VV10 constants over the range of b" setup = [VV10Reference] begin
    using .VV10Reference, Random
    rng = MersenneTwister(4)
    for T in (Float32, Float64)
        lo, hi = log(nextfloat(zero(T))), log(floatmax(T))
        bs = [T[5.9, 6, 6.3, 1, 2, 4, floatmin(T), nextfloat(zero(T)), floatmax(T), prevfloat(T(4))]; [T(exp(lo + (hi - lo) * rand(rng))) for _ in 1:3000]]
        for b in bs
            kb, beta = big_constants(b)
            @test PureXC._vv10_constants(T, b) === (T(kb), T(beta))
        end
    end
end

@testitem "VV10 point rows at Float64" setup = [VV10Reference] begin
    using .VV10Reference
    t = vv10(b = 6.0, C = 0.01)
    for (n, g, k, w, dk, dw, dg) in ROWS
        want = (k, w, dk, dw, dg)
        # Closed forms at the exact Float64 inputs.
        exact = closed_point(n, g, t.kb, t.C)
        p0 = PureXC._nlc_point(t, Val(0), n, g)
        p1 = PureXC._nlc_point(t, Val(1), n, g)
        got = (p1.p[1], p1.p[2], p1.dn[1], p1.dn[2], p1.dg[2])
        @test p0.p == p1.p
        @test iszero(p1.dg[1])
        for (a, b, c) in zip(got, want, exact)
            # (a) 1e-6 against the spec row; (b) 16 eps against the closed form at the exact inputs:
            # a chain of at most ten operations of half an eps each, at conditions below 3.
            @test abs(a - b) <= 1.0e-6 * abs(b)
            @test abs(a - c) <= 16 * eps(Float64) * abs(c)
        end
    end
    @test iszero(PureXC._nlc_point(t, Val(1), 10.0, 0.0).dg[2])
end

@testitem "VV10 point identities" setup = [VV10Reference] begin
    using .VV10Reference
    t = vv10(b = 6.0, C = 0.01)
    # ∂κ/∂n = κ/(6n) over the whole density range, within 8 eps (series arithmetic of a sqrt and a cbrt).
    for n in exp10.(range(-15, 3; length = 61))
        p = PureXC._nlc_point(t, Val(1), n, 0.3 * n^2)
        @test abs(p.dn[1] - p.p[1] / (6n)) <= 8 * eps() * abs(p.dn[1])
    end
    # The point function runs on BigFloat (the series arithmetic of PureTaylor), as the oracles of the
    # grid tests need, and agrees with the closed forms to 1e-70.
    tb = vv10(BigFloat; b = big(6), C = parse(BigFloat, "0.01"))
    for (n, g, _...) in ROWS
        pb = PureXC._nlc_point(tb, Val(1), big(n), big(g))
        exact = closed_point(big(n), big(g), tb.kb, tb.C)
        got = (pb.p[1], pb.p[2], pb.dn[1], pb.dn[2], pb.dg[2])
        @test all(((a, c),) -> abs(a - c) <= 1.0e-70 * abs(c), zip(got, exact))
    end
    # C = 0: ω₀ = √(4πn/3), no γ dependence.
    t0 = vv10(b = 6.0, C = 0.0)
    for (n, g) in ((0.1, 0.01), (1.0e-6, 3.0), (10.0, 0.0))
        p = PureXC._nlc_point(t0, Val(1), n, g)
        @test abs(p.p[2] - Float64(sqrt(4 * big(pi) * big(n) / 3))) <= 4 * eps() * p.p[2]
        @test iszero(p.dg[2])
    end
end

@testitem "VV10 point rows at Float32" setup = [VV10Reference] begin
    using .VV10Reference
    t = vv10(Float32; b = 6.0f0, C = 0.01f0)
    fp3 = big(PureXC._vv10_fp3(Float32))
    worst = zeros(5)
    for (n, g) in ((0.1f0, 0.01f0), (0.3f0, 0.2f0), (1.0f-3, 1.0f-6), (10.0f0, 0.0f0), (1.0f-13, 4.0f-26), (1.0f-13, 4.0f-20), (1.0f-13, 1.0f-20))
        exact = closed_point(n, g, big(t.kb), big(t.C), fp3)
        p = PureXC._nlc_point(t, Val(1), n, g)
        got = (p.p[1], p.p[2], p.dn[1], p.dn[2], p.dg[2])
        @test all(isfinite, got) && all(isfinite, p.dn) && all(isfinite, p.dg)
        for (i, (a, c)) in enumerate(zip(got, exact))
            err = iszero(c) ? abs(big(a)) : abs(big(a) - c) / abs(c) / eps(Float32)
            worst[i] = max(worst[i], Float64(err))
        end
    end
    # Counts in eps(Float32): κ = kb·√∛n is a cbrt, a sqrt (halving the cbrt's error) and a product,
    # about 2 eps; ω₀ forms x = γ/n/n, Cx², 4πn/3, their sum and a root, about 4 eps; each partial is
    # a series quotient, product and root of those, 16 eps.
    @test worst[1] <= 2
    @test worst[2] <= 4
    @test all(<=(16), worst[3:5])
end

@testitem "VV10 term errors and types" setup = [VV10Reference] begin
    using PureTaylor: Taylor
    @test_throws "xc: VV10 needs b > 0 and finite, got b = 0.0" vv10(b = 0.0)
    @test_throws "xc: VV10 needs b > 0 and finite, got b = -1" vv10(b = -1)
    @test_throws "xc: VV10 needs b > 0 and finite, got b = Inf" vv10(b = Inf)
    @test_throws "xc: VV10 needs C >= 0 and finite, got C = -0.001" vv10(C = -1.0e-3)
    @test_throws "xc: VV10 needs C >= 0 and finite, got C = NaN" vv10(C = NaN)
    @test_throws "xc: VV10 needs a finite density threshold" vv10(density_threshold = -1.0)
    @test_throws "xc: VV10 needs a number type that is not a Taylor" PureXC.VV10Correlation{Taylor{1, 1, 1, Float64, 2}}(6.0, 0.01, 1.0e-13)
    @test_throws MethodError xc_derivatives(vv10(), Val(0), 0.1, 0.01)
    @test iszero(vv10(C = 0.0).C)
    @test vv10() isa PureXC.NonlocalCorrelation{Float64} && !(vv10() isa AbstractFunctional)
    for T in (Float32, Float64)
        t = vv10(T)
        p = PureXC._nlc_point(t, Val(1), T(0.1), T(0.01))
        @test typeof(p.p) == NTuple{2, T} && typeof(p.dn) == NTuple{2, T} && typeof(p.dg) == NTuple{2, T}
        @test typeof(PureXC._nlc_point(t, Val(0), T(0.1), T(0.01)).p) == NTuple{2, T}
    end
    @test PureXC.VV10Correlation(6, 0.01, 1.0e-13) isa PureXC.VV10Correlation{Float64}
end

@testitem "VV10 point methods: StrictMode signatures" tags = [:checks] begin
    using StrictModeTest
    sigs = Tuple[]
    for T in (Float32, Float64), k in (Val{0}, Val{1})
        push!(sigs, (PureXC._nlc_point, (PureXC.VV10Correlation{T}, k, T, T)))
    end
    for T in (Float32, Float64)
        push!(sigs, (PureXC._vv10_kappa, (PureXC.VV10Correlation{T}, T)))
        push!(sigs, (PureXC._vv10_omega0, (PureXC.VV10Correlation{T}, T, T)))
    end
    fs = test_signatures(sigs; guarantees = (:typestable, :noboxing, :noalloc))
    @test iszero(StrictModeTest.StrictMode.nfailures(fs))
end

@testitem "VV10 Float32 outputs stay finite and accurate at extreme gamma/n²" setup = [VV10Reference] begin
    using .VV10Reference
    T = Float32
    g = g3_grid()
    term = vv10(T; b = T(6), C = T(0.01), density_threshold = T(1.0e-13))
    # One point with density n and γ = x n² beside the two points of G3. The rows cover the branch of
    # ω₀ for large γ/n², the cap of g in the pair kernel, and the range up to where ∂ω₀/∂n is
    # representable.
    for (n1, x) in ((1.0f-13, 1.0f14), (1.0f-13, 1.0f20), (1.0f-13, 1.0f24), (1.0f-6, 1.0f18), (1.0f0, 1.0f30), (1.0f2, 1.0f34))
        n = T[n1, 0.05, 0.001]
        γ = T[n1 * n1 * x, 1.0e-3, 1.0e-7]
        r, w = T.(g.r), T.(g.w)
        out = (; e = zeros(T, 3), vrho = zeros(T, 3), vsigma = zeros(T, 3))
        nlc_evaluate!(out, nlc_workspace(term, 3), term, Val(1), r, w, n, γ)
        @test all(isfinite, out.e) && all(isfinite, out.vrho) && all(isfinite, out.vsigma)
        _, e, vrho, vsigma = exact_vv10(Float64.(r), Float64.(w), Float64.(n), Float64.(γ), 6.0, 0.01, Float64(term.density))
        for (got, want) in ((out.e, e), (out.vrho, vrho), (out.vsigma, vsigma))
            @test maximum(abs.(BigFloat.(got) .- want)) <= 2.0e-5 * maximum(abs, want)
        end
    end
end
