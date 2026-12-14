# Tests of the M06 functionals from the spec `docs/superpowers/specs/2026-12-05-purexc-m06.md` and the
# per-functional specs `mgga/mgga_x_m06_l.md`. Restricted rows give (n, σ, τ); polarized rows give
# ((n_α, n_β), (σ_αα, σ_αβ, σ_ββ), (τ_α, τ_β)), and vector fields are tuples in the layout of
# `xc_derivatives`.
@testmodule M06Reference begin
    using PureXC
    using ForwardDiff

    # `mgga/mgga_x_m06_l.md` section 9, Libxc 7.0.0, Float64: restricted (n, σ, τ, (zk, vrho, vsigma,
    # vtau)).
    const X_RESTRICTED = (
        (1.0e-6, 1.0e-14, 2.0e-9, (-0.007930178888952375, -0.007965738720608328, -171400.80344423532, 0.5888564881554217)),
        (0.01, 0.001, 0.02, (-0.2521309493652404, 0.09979156757168631, -0.33589091068897653, -0.1039185771624822)),
        (1.0, 0.5, 3.0, (-0.7346032357988115, -1.2299883159767782, -0.005889474960234238, 0.05167399363840167)),
        (100.0, 1.0e4, 7000.0, (-3.341959888374017, -5.560127844007577, -1.285059089464891e-5, 0.009493784146406805)),
        (1.0, 0.0, 0.0, (-1.5764550682719491, -2.1019400910292654, -0.009636727390076932, 16.040046932480262)),
    )
    # Polarized: the point and (zk, vrho, vsigma, vtau).
    const X_POLARIZED = (
        (
            ((0.3, 0.1), (0.02, 0.005, 0.01), (0.5, 0.2)),
            (-0.5850496810592255, (-1.0698418857461272, -0.6493795574467093), (-0.02328672049867914, 0.0, -0.1039020803019261), (0.07384230451651154, 0.04902435512343022)),
        ),
        (
            ((1.0, 0.001), (0.5, 1.0e-4, 1.0e-6), (2.0, 1.0e-3)),
            (-1.017663619716415, (-1.4313942997152718, 0.1570034682258655), (-0.004512557043316385, 0.0, -53.298907715693815), (0.02380724340137658, -0.12181183643258411)),
        ),
    )

    reldiff(got::Real, want::Real) = iszero(want) ? (iszero(got) ? 0.0 : Inf) : abs(got - want) / abs(want)
    reldiff(got::Tuple, want::Tuple) = maximum(map(reldiff, got, want))
    total(ρ::Real) = ρ
    total(ρ::Tuple) = ρ[1] + ρ[2]
    flat(field) = field isa Tuple ? field : (field,)
    zeros_at(f, K, x...) = all(x -> all(iszero, flat(x)), values(xc_derivatives(f, Val(K), x...)))

    # Spec section 6 in BigFloat.
    const X_PARAMS = (
        a = parse.(BigFloat, ("0.3987756", "0.2548219", "0.3923994", "-2.103655", "-6.302147", "10.97615", "30.97273", "-23.18489", "-56.73480", "21.60364", "34.21814", "-9.049762")),
        d = parse.(BigFloat, ("0.6012244", "0.004748822", "-0.008635108", "-9.308062e-6", "4.482811e-5", "0")),
        αx = big"0.00186726", κ = big"0.804", μ = big"0.2195149727645171",
    )

    # e_σ of (X1)–(X6) at a channel's (n, σ, τ), written from the spec independently of the package's
    # code: t = τ^LSDA/τ, w = (t − 1)/(t + 1), z = τ/n^(5/3)·2 − C_F, F_x with s² = x²/(4(6π²)^(2/3)),
    # f by explicit powers and h by explicit division by γ, γ², γ³.
    function spec_channel(n, σ, τ; p = X_PARAMS)
        CF = 3 * cbrt(6 * big(π)^2)^2 / 5
        tl = CF / 2 * n^(big(5) / 3)
        w = iszero(τ) ? one(n) : (tl / τ - 1) / (tl / τ + 1)
        x2 = σ / n^(big(8) / 3)
        z = 2 * τ / n^(big(5) / 3) - CF
        s2 = x2 / (4 * cbrt(6 * big(π)^2)^2)
        Fx = 1 + p.κ - p.κ / (1 + p.μ * s2 / p.κ)
        fw = sum(p.a[i + 1] * w^i for i in 0:11)
        γ = 1 + p.αx * (x2 + z)
        d = p.d
        h = d[1] / γ + (d[2] * x2 + d[3] * z) / γ^2 + (d[4] * x2^2 + d[5] * x2 * z + d[6] * z^2) / γ^3
        return -3 * cbrt(6 / big(π)) / 4 * n^(big(4) / 3) * (Fx * fw + h)
    end
    # (X6) at a restricted (n, σ, τ) or over the seven polarized inputs, no rule active.
    spec_e(v::AbstractVector) = length(v) == 3 ? 2 * spec_channel(v[1] / 2, v[2] / 4, v[3] / 2) :
        spec_channel(v[1], v[3], v[6]) + spec_channel(v[2], v[5], v[7])

    function spec_outputs(x)
        v = big.(collect(Iterators.flatten(x)))
        return spec_e(v), ForwardDiff.gradient(spec_e, v), ForwardDiff.hessian(spec_e, v)
    end
    const PAIRS3 = [(1, 1), (1, 2), (1, 3), (2, 2), (2, 3), (3, 3)]
    const PAIRS7 = [
        (1, 1), (1, 2), (2, 2), (1, 3), (1, 4), (1, 5), (2, 3), (2, 4), (2, 5), (1, 6), (1, 7), (2, 6), (2, 7),
        (3, 3), (3, 4), (3, 5), (4, 4), (4, 5), (5, 5), (3, 6), (3, 7), (4, 6), (4, 7), (5, 6), (5, 7), (6, 6), (6, 7), (7, 7),
    ]
    flat_outputs(r) = (
        r.e, collect(Iterators.flatten(map(flat, (r.vrho, r.vsigma, r.vtau)))),
        collect(Iterators.flatten(map(flat, (r.v2rho2, r.v2rhosigma, r.v2rhotau, r.v2sigma2, r.v2sigmatau, r.v2tau2)))),
    )
    function flat_spec(x)
        e, g, H = setprecision(() -> spec_outputs(x), BigFloat, 512)
        return e, g, [H[i, j] for (i, j) in (length(g) == 3 ? PAIRS3 : PAIRS7)]
    end

    # One channel's σ at the density nσ with reduced gradient s, and τ = τ^W + a·τ^LSDA, exact.
    channel_sigma(nσ, s) = big(s)^2 * 4 * cbrt(6 * big(π)^2)^2 * big(nσ)^(big(8) / 3)
    channel_tau(nσ, σσ, a) = big(σσ) / (8 * big(nσ)) + big(a) * 3 * cbrt(6 * big(π)^2)^2 / 10 * big(nσ)^(big(5) / 3)
    # The restricted totals of the same channel state at n/2: σ = 4σ_σ, τ = 2τ_σ.
    sigma_at(n, s) = 4 * channel_sigma(big(n) / 2, s)
    tau_at(n, σ, a) = 2 * channel_tau(big(n) / 2, big(σ) / 4, a)
    tau_lsda(n) = tau_at(n, 0, 1)

    # The points of the per-entry items, in the type T: restricted at the densities `ns`, the reduced
    # gradients s ∈ {0, 1e-3, 0.3, 1, 10, 100} and a ∈ {0, 0.01, 0.5, 1, 3, 1e4} (w from 1 to near −1),
    # and a capped point (τ = ½τ^W); polarized at the splits (n/2, n/2), (3n/4, n/4) and
    # (n(1 − 10⁻⁶), 10⁻⁶·n), each channel at the same s and a. A point outside the domain at the order
    # is left out.
    function sweep(build, T, K, check; ns = (2.5e-15, 1.0e-9, 1.0e-3, 1.0, 1.0e3))
        f = build(T)
        conv(x) = map(y -> y isa Tuple ? map(T, y) : T(y), x)
        fin(x) = all(y -> all(isfinite, flat(y)), x) && PureXC._inputs_ok(f, Val(K), x...)
        for n in ns, s in (0, 1.0e-3, 0.3, 1, 10, 100)
            for a in (0, 0.01, 0.5, 1, 3, 1.0e4)
                σ = sigma_at(n, s)
                x = conv((n, σ, tau_at(n, σ, a)))
                fin(x) && check(f, Val(K), x...)
                for fr in ((big(1) / 2, big(1) / 2), (big(3) / 4, big(1) / 4), (1 - big(1.0e-6), big(1.0e-6)))
                    na, nb = big(n) * fr[1], big(n) * fr[2]
                    sa, sb = channel_sigma(na, s), channel_sigma(nb, s)
                    y = conv(((na, nb), (sa, zero(sa), sb), (channel_tau(na, sa, a), channel_tau(nb, sb, a))))
                    y = (y[1], (y[2][1], sqrt(y[2][1]) * sqrt(y[2][3]) / 2, y[2][3]), y[3])
                    fin(y) && check(f, Val(K), y...)
                end
            end
            σ = sigma_at(n, s)
            x = conv((n, σ, tau_at(n, σ, 0) / 2))
            fin(x) && s > 0 && check(f, Val(K), x...)
        end
        return
    end

    # The skewed τ splits: polarized τ = (1e-20, 2), (2, 1e-20) and (τ_thr, 1e6·τ^LSDA(n_β)) at
    # (n_α, n_β) from just above n_thr to 1e3, each channel at s = 0.3.
    function skewed(build, T, K, check)
        f = build(T)
        ns = (1.0000001e-15, 1.0e-10, 1.0e-5, 1.0e-2, 1.0, 1.0e3)
        for na in ns, nb in ns
            sa, sb = channel_sigma(na, big"0.3"), channel_sigma(nb, big"0.3")
            for (ta, tb) in ((big(1.0e-20), big(2)), (big(2), big(1.0e-20)), (big(1.0e-20), 1.0e6 * channel_tau(nb, 0, 1)))
                x = map(y -> map(T, y), ((big(na), big(nb)), (sa, zero(sa), sb), (ta, tb)))
                all(y -> all(isfinite, y), x) && PureXC._inputs_ok(f, Val(K), x...) && check(f, Val(K), x...)
            end
        end
        return
    end
end

# Oracle: the spec's Libxc 7.0.0 reference rows of `m06l_x`, restricted and polarized, orders 0 and 1.
# Tolerance (a): 1e-6 relative; the spec measured (X1)–(X6) in BigFloat against these rows at
# ≤ 2.2e-12 over orders 0–2. vsigma_αβ is an exact zero. Order 2 at the same rows is compared with
# the spec formula ("m06l_x in BigFloat equals the spec formula").
@testitem "reference values of m06l_x" setup = [M06Reference] begin
    using .M06Reference: X_RESTRICTED, X_POLARIZED, reldiff, total
    f = m06l_x()
    for (n, σ, τ, w) in X_RESTRICTED, K in 0:2
        r = xc_derivatives(f, Val(K), n, σ, τ)
        @test reldiff(r.e / n, w[1]) <= 1.0e-6
        K >= 1 && @test reldiff((r.vrho, r.vsigma, r.vtau), w[2:4]) <= 1.0e-6
    end
    for (x, w) in X_POLARIZED, K in 0:2
        r = xc_derivatives(f, Val(K), x...)
        @test reldiff(r.e / total(x[1]), w[1]) <= 1.0e-6
        K >= 1 && @test all(reldiff.((r.vrho, r.vsigma, r.vtau), w[2:4]) .<= 1.0e-6)
        K >= 1 && @test r.vsigma[2] === 0.0
    end
end

# The code in BigFloat against (X1)–(X6) written independently from the spec (`spec_outputs`, nested
# ForwardDiff) at 512 bits, orders 0 to 2, at the section-9 rows above the floors and at points with
# w near ±1. Bound (b): 64·2^-256 relative to the largest entry of each order. In Float64 every entry
# within 1e-6 relative of the spec formula, (a); an entry that (X6) makes exactly zero is `== 0`.
@testitem "m06l_x in BigFloat equals the spec formula" setup = [M06Reference] begin
    using .M06Reference: X_RESTRICTED, X_POLARIZED, flat_outputs, flat_spec, sigma_at, tau_at
    σ1 = Float64(sigma_at(1, 0.3))
    pts = Any[[(r[1], r[2], r[3]) for r in X_RESTRICTED[1:4]]; [p[1] for p in X_POLARIZED]]
    push!(pts, (1.0, σ1, Float64(tau_at(1, σ1, 1.0e-3))), (1.0, σ1, Float64(tau_at(1, σ1, 1.0e4))))
    scaled(a, b) = Float64(maximum(abs.(big.(a isa Real ? [a] : a) .- b)) / maximum(abs, b))
    for x in pts
        want = flat_spec(x)
        bx = map(y -> y isa Tuple ? big.(y) : big(y), x)
        r = setprecision(() -> xc_derivatives(m06l_x(BigFloat), Val(2), bx...), BigFloat, 256)
        @test all(map((a, b) -> scaled(a, b isa Real ? [b] : b), flat_outputs(r), want) .<= 64 * ldexp(1.0, -256))
        got = flat_outputs(xc_derivatives(m06l_x(), Val(2), x...))
        for (a, b) in zip(got, want), (u, v) in zip(a isa Real ? (a,) : a, b isa Real ? (b,) : b)
            @test iszero(v) ? iszero(u) : abs(big(u) - v) <= 1.0e-6 * abs(v)
        end
    end
end

# Spec section 6: the parameters are the decimals rounded once to the type (BigFloat: to 256 bits);
# the derived constants of the kernels are their 256-bit values rounded once.
@testitem "m06l_x constants" setup = [M06Reference] begin
    using .M06Reference: X_PARAMS
    for T in (Float64, Float32)
        f = m06l_x(T)
        @test f.a === map(T, Float64.(X_PARAMS.a))
        @test f.d === map(T, Float64.(X_PARAMS.d))
        @test (f.αx, f.κ, f.μ, f.exx) === map(T, (0.00186726, 0.804, 0.2195149727645171, 0.0))
        @test f.tau_threshold === T(1.0e-20)
    end
    b = m06l_x(BigFloat)
    @test b.a == X_PARAMS.a && b.d == X_PARAMS.d && (b.αx, b.κ, b.μ) == (X_PARAMS.αx, X_PARAMS.κ, X_PARAMS.μ)
    @test iszero(exx_fraction(m06l_x())) && exx_fraction(m06l_x(Float32)) === 0.0f0
    # The uniform-gas constraint a₀ + d₀ = 1 holds in the decimals.
    @test b.a[1] + b.d[1] == 1
end

# Per entry (`PerEntry.entries_ok`: 1e-6 relative in Float64; `float32_bound` in Float32, (b)) over
# the points of `sweep` and of the skewed τ splits, orders 0 to 3.
@testitem "m06l_x per entry at orders 0 to 3" setup = [M06Reference, PerEntry] begin
    using .M06Reference: sweep, skewed
    for T in (Float64, Float32), K in 0:3
        sweep(m06l_x, T, K, (x...) -> (@test PerEntry.entries_ok(x...)))
        skewed(m06l_x, T, K, (x...) -> (@test PerEntry.entries_ok(x...)))
    end
end

# The same at order 4. Run only with PUREXC_SWEEP=1.
@testitem "m06l_x per entry at order 4" tags = [:sweep] setup = [M06Reference, PerEntry] begin
    for T in (Float64, Float32)
        M06Reference.sweep(m06l_x, T, 4, (x...) -> (@test PerEntry.entries_ok(x...)))
        M06Reference.skewed(m06l_x, T, 4, (x...) -> (@test PerEntry.entries_ok(x...)))
    end
end

# ∂e/∂d₂ with d₂ a Taylor variable; oracle the same functional in BigFloat with the same
# Taylor{BigFloat} parameter, (b): the coefficient within 100 eps of its own value and the value
# within 8κ eps, κ the condition of e through f(w) (`PerEntry.m06_x_ratio`); restricted and polarized.
@testitem "m06l_x parameter gradient" setup = [PerEntry] begin
    using PureTaylor
    using .PerEntry: m06_x_ratio, exact_spec
    function build(v)
        d = m06l_x(PureTaylor.value(v) isa BigFloat ? BigFloat : Float64)
        return PureXC.M06Exchange{typeof(v)}(d.a, Base.setindex(d.d, v, 3), d.αx, d.κ, d.μ, d.exx, d.thresholds, d.tau_threshold)
    end
    p = m06l_x().d[3]
    f = build(variable(Val(1), Val(1), Val(1), p))
    fb = build(variable(Val(1), Val(1), Val(1), big(p)))
    for x in ((0.01, 1.0e-3, 0.02), (1.0, 0.5, 3.0), ((0.3, 0.1), (0.02, 0.005, 0.01), (0.5, 0.2)))
        e = energy_density(f, x...)
        eb = energy_density(fb, map(y -> y isa Tuple ? big.(y) : big(y), x)...)
        @test e isa Taylor
        d, db = PureTaylor.coefficient(e, (1,)), PureTaylor.coefficient(eb, (1,))
        @test !iszero(db) && abs(d - db) <= 100 * eps() * abs(db)
        @test abs(PureTaylor.value(e) - PureTaylor.value(eb)) <= 8 * m06_x_ratio(exact_spec(m06l_x()), x...) * eps() * abs(PureTaylor.value(eb))
    end
    @test_throws "xc: xc_derivatives needs a functional whose number type is not a Taylor" xc_derivatives(f, Val(1), 0.3, 0.1, 0.2)
end

@testitem "m06l_x result types" begin
    x = ((0.3f0, 0.1f0), (0.02f0, 0.005f0, 0.01f0), (0.1f0, 0.05f0))
    r = @inferred xc_derivatives(m06l_x(Float32), Val(3), x...)
    @test r.e isa Float32 && all(v -> v isa Tuple{Vararg{Float32}}, values(r)[2:end])
    @test (@inferred xc_derivatives(m06l_x(Float32), Val(1), 0.3f0, 0.02f0, 0.1f0)).vtau isa Float32
    @test (@inferred xc_derivatives(m06l_x(Float32), Val(2), 0.3f0, 0.02f0, 0.1f0)).v2tau2 isa Float32
    @test (@inferred xc_derivatives(m06l_x(), Val(2), 0.3f0, 0.02f0, 0.1f0)).v2tau2 isa Float64
    @test (@inferred energy_density(m06l_x(Float32), 0.3f0, 0.02f0, 0.1f0)) isa Float32
    @test (@inferred xc_derivatives(m06l_x(BigFloat), Val(2), 0.3, 0.02, 0.1)).v2tau2 isa BigFloat
    @test family(m06l_x()) === :mgga && kind(m06l_x()) === :exchange
end

@testitem "m06l_x widens to its default" begin
    f = m06l_x(Float32)
    w = PureXC._widened(f, Float64)
    d = m06l_x()
    @test (w.a, w.d, w.αx, w.κ, w.μ, w.exx) === (d.a, d.d, d.αx, d.κ, d.μ, d.exx)
    @test w.thresholds == PureXC._thresholds_in(Float64, f.thresholds)
    @test w.tau_threshold === Float64(1.0f-20)
    g = PureXC.M06Exchange{Float32}(f.a, f.d, f.αx, 0.9f0, f.μ, f.exx, f.thresholds, f.tau_threshold)
    @test PureXC._widened(g, Float64).κ == Float64(0.9f0)
end

# The array layer for the M06 functionals: the meta-GGA inputs of `MGGAArrays` with points at the
# density thresholds (a zero density, a density at n_thr, an empty β channel).
@testmodule M06Arrays begin
    using PureXC
    using ..MGGAArrays: MGGAArrays
    functionals(T) = (m06l_x(T), XC(((1, m06l_x(T)), (0.5, m06l_x(T)))))
    function inputs(::Type{T}, n; polarized) where {T}
        x = MGGAArrays.inputs(T, n; polarized)
        n >= 5 || return x
        ρ, σ, τ = x
        if polarized
            ρ[:, 3] .= 0
            ρ[:, 4] .= T(4.0e-16)
            ρ[2, 5] = 0
            σ[2:3, 5] .= 0
            τ[2, 5] = 0
        else
            ρ[3] = 0
            ρ[4] = T(1.0e-15)
        end
        return ρ, σ, τ
    end
end

# The array call equals the point calls (==), restricted and polarized, at ordinary points, a capped
# point, τ at the floor and a channel at n_thr.
@testitem "m06l_x array call equals the point calls" setup = [M06Reference] begin
    for T in (Float64, Float32), K in 0:3
        f = m06l_x(T)
        ρ = T[0.3, 0.01, 1.0, 1.0e-3, 0.1, 1.0e-3, 1.0, 2.0e-15]
        σ = T[0.02, 1.0e-3, 1.0e4, 1.0e-30, 0.1, 0.0, 0.5, 0.0]
        τ = T[0.1, 0.05, 50.0, 0.0, 0.05, 5.0, 3.0, 1.0e-10]
        out = xc_outputs(f, Val(K), ρ, σ, τ)
        xc_evaluate!(out, f, Val(K), ρ, σ, τ)
        for j in eachindex(ρ)
            r = xc_derivatives(f, Val(K), ρ[j], σ[j], τ[j])
            @test all(name -> out[name][1, j] === getfield(r, name), keys(r))
        end
        ρp = T[0.3 1.0 0.1; 0.1 1.0e-6 1.0e-15]
        σp = T[0.02 1.0e4 1.0e-3; 0.005 0 0; 0.01 0 1.0e-3]
        τp = T[0.1 50.0 0.00125; 0.05 0.0 1.0]
        outp = xc_outputs(f, Val(K), ρp, σp, τp)
        xc_evaluate!(outp, f, Val(K), ρp, σp, τp)
        for j in axes(ρp, 2)
            r = xc_derivatives(f, Val(K), (ρp[1, j], ρp[2, j]), (σp[1, j], σp[2, j], σp[3, j]), (τp[1, j], τp[2, j]))
            @test all(name -> Tuple(outp[name][:, j]) === M06Reference.flat(getfield(r, name)), keys(r))
        end
    end
end

# Equal to the point calls (==) with Array, strided view, OffsetArray and reshaped inputs and
# outputs, both spins, orders 0 to 3, over several blocks of points (209); the output axes follow
# the inputs.
@testitem "m06l_x array layer equals the point calls" setup = [MGGAFixtures, MGGAArrays, M06Arrays] begin
    using OffsetArrays
    using .MGGAArrays: agrees
    using .M06Arrays: functionals, inputs
    for T in (Float64, Float32), polarized in (false, true), f in functionals(T), K in 0:3
        x = inputs(T, 30; polarized)
        k = Val(K)
        out = xc_outputs(f, k, x...)
        @test xc_evaluate!(out, f, k, x...) === out
        @test agrees(out, f, k, x...)
        sv(a) = view(ndims(a) == 2 ? hcat(a, a) : vcat(a, a), ntuple(d -> d == ndims(a) ? (1:2:60) : Colon(), ndims(a))...)
        xv = map(sv, x)
        outv = map(sv, xc_outputs(f, k, xv...))
        xc_evaluate!(outv, f, k, xv...)
        @test agrees(outv, f, k, xv...)
        xo = map(a -> ndims(a) == 1 ? OffsetArray(a, 6) : OffsetArray(a, -1, 6), x)
        outo = map(a -> OffsetArray(a, 3, 6), xc_outputs(f, k, x...))
        xc_evaluate!(outo, f, k, xo...)
        @test all(n -> parent(outo[n]) == out[n], keys(out))
        @test all(a -> axes(a, 2) == axes(xo[1], ndims(xo[1])), values(xc_outputs(f, k, xo...)))
        rs(a) = reshape(view(vec(copy(a)), :), size(a))
        xr = map(rs, x)
        outr = map(rs, xc_outputs(f, k, x...))
        xc_evaluate!(outr, f, k, xr...)
        @test all(n -> outr[n] == out[n], keys(out))
        y = inputs(T, 209; polarized)
        @test agrees(xc_evaluate!(xc_outputs(f, k, y...), f, k, y...), f, k, y...)
    end
end

# An XC of m06l_x terms equals its weighted terms: each term evaluated in the evaluation type of the
# XC and the sum rounded once to the result type (exact: 1·a and 0.5·b are exact, then one rounding
# of the sum and one to T).
@testitem "m06l_x in an XC" setup = [MGGAFixtures, MGGAArrays, M06Arrays] begin
    using .M06Arrays: inputs
    @test family(XC(((1, m06l_x()),))) === :mgga
    @test iszero(exx_fraction(XC(((1, m06l_x()),))))
    for T in (Float64, Float32), polarized in (false, true), K in 0:2
        a = m06l_x(T)
        f = XC(((1, a), (0.5, a)))
        S = PureXC._evaluation_type(f, T, Val(K))
        ae = PureXC._functional_in(a, T, S)
        y = inputs(T, 20; polarized)
        out = xc_evaluate!(xc_outputs(f, Val(K), y...), f, Val(K), y...)
        oa = xc_evaluate!(xc_outputs(ae, Val(K), y...), ae, Val(K), y...)
        @test all(n -> out[n] == T.(oa[n] .+ S(0.5) .* oa[n]), keys(out))
    end
end
