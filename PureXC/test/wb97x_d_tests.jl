# Tests of `wb97x_d` and of the attenuation function of `lda/lda_x_erf.md` from the specs
# `hyb/hyb_gga_xc_wb97x_d.md` and `lda/lda_x_erf.md`. Polarized rows give ((n_α, n_β), (σ_αα, σ_αβ,
# σ_ββ)); vector fields are tuples in the layout of `xc_derivatives`.
@testmodule WB97Reference begin
    using PureXC
    using ForwardDiff

    # Spec section 9, Libxc 7.0.0, Float64: restricted (n, σ, (zk, vrho, vsigma)) and polarized
    # ((n_α, n_β), σ, (zk, vrho_α, vrho_β, vsigma_αα, vsigma_αβ, vsigma_ββ)).
    const RESTRICTED = (
        (1.0e-6, 1.0e-14, (-0.0018841112520594143, -0.0069211572593275905, 169450.2393039983)),
        (0.01, 0.001, (-0.12025742988695612, -0.009574509819498365, -0.6863294197900752)),
        (1.0, 0.5, (-0.5478303458129848, -0.7503488405986508, 0.004307409687572674)),
        (100.0, 1.0e4, (-2.6882153885762174, -3.5969871157081923, 4.0575935676248704e-5)),
    )
    const POLARIZED = (
        ((0.3, 0.1), (0.02, 0.005, 0.01), (-0.4141795228871716, -0.6178765205867559, -0.4547729714167822, 0.08555045429409053, 0.0, -0.03035298500698852)),
        ((1.0, 0.001), (0.5, 1.0e-4, 1.0e-6), (-0.662908938265311, -0.9231285152866657, -0.5364168676679762, 0.012640700521817509, 0.0, 88.81193721435469)),
    )

    # The decimals of spec section 5.
    const CX = ("0.777964", "0.66116", "0.574541", "-5.25671", "11.6386")
    const CSS = ("1.0", "-6.90539", "31.3343", "-51.0533", "26.4423")
    const COS = ("1.0", "1.79413", "-12.0477", "14.0847", "-8.50809")
    big_tuple(t) = map(s -> parse(BigFloat, s), t)

    # erfc(x), x ≥ 5/3, by the backward continued fraction with `terms` terms: written here, not
    # taken from the package.
    function erfc_big(x, terms)
        f = x
        for k in terms:-1:1
            f = x + k / (2f)
        end
        return exp(-x^2) / (sqrt(big(π)) * f)
    end

    # F of (E2) and (E3) at x = 1/(2a) in the current BigFloat precision: the series (E3) for x ≤ 4 (300
    # terms, y ≤ 16) and the closed form (E2) with `erfc_big` above.
    function F_spec(x)
        if x <= 4
            y = x^2
            return sum((-1)^(j + 1) * 2 / (factorial(big(j + 2)) * (2j + 1)) * y^j for j in 1:300)
        end
        e = 1 - erfc_big(x, 3 * precision(x))
        return 1 - 4 / (3x) * (sqrt(big(π)) * e - 3 / (2x) + 1 / (2x^3) + (1 / x - 1 / (2x^3)) * exp(-x^2))
    end

    # g(c, γ, s²) = Σ c_i u^i with u = γs²/(1 + γs²) of (E6)–(E8).
    g(c, γ, s2) = sum(c[i + 1] * (γ * s2 / (1 + γ * s2))^i for i in 0:4)

    # (E2) in BigFloat from the spec with the plain difference of (E10), at channels n_a, n_b and
    # σ_aa, σ_bb at or above every threshold; ε_c of `lda_c_pw(BigFloat)`. With `cutb` channel b is cut (rule 3 of
    # section 7): it has no term of its own, and its same-spin energy is not taken from the opposite-spin energy.
    function spec_e(na, nb, saa, sbb; cutb = false)
        pw = lda_c_pw(BigFloat)
        cx, css, cos = big_tuple(CX), big_tuple(CSS), big_tuple(COS)
        ω = parse(BigFloat, "0.2")
        rs(n) = cbrt(3 / (4 * big(π) * n))
        function channel(n, σ)
            s2 = σ / n^(big(8) / 3)
            ex = -(big(3) / 2) * cbrt(3 / (4 * big(π))) * n^(big(4) / 3) * F_spec(cbrt(6 * big(π)^2 * n) / ω)
            ec = n * PureXC._pw92_G(rs(n), sqrt(rs(n)), pw.params[2])
            return ex * g(cx, big(1) / 250, s2) + ec * g(css, big(1) / 5, s2), s2, ec
        end
        ta, s2a, ea = channel(na, saa)
        tb, s2b, eb = channel(nb, sbb)
        n = na + nb
        ζ = (na - nb) / n
        ec = n * PureXC._pw92_eps(pw, rs(n), ζ, 2 * na / n, 2 * nb / n, big(2.220446049250313e-16))
        cutb && return ta + (ec - ea) * g(cos, big(6) / 1000, (s2a + s2b) / 2)
        return ta + tb + (ec - ea - eb) * g(cos, big(6) / 1000, (s2a + s2b) / 2)
    end

    # (e, vrho, vsigma, v2rho2, v2rhosigma, v2sigma2) of `spec_e` polarized, by nested ForwardDiff on
    # BigFloat over (n_α, n_β, σ_αα, σ_ββ), in the layout of `xc_derivatives`.
    function spec_polarized(ρ, σ; cutb = false)
        x = [big(ρ[1]), big(ρ[2]), big(σ[1]), big(σ[3])]
        e(v) = spec_e(v[1], v[2], v[3], v[4]; cutb)
        gr = ForwardDiff.gradient(e, x)
        H = ForwardDiff.hessian(e, x)
        z = zero(gr[1])
        return (
            e = e(x), vrho = (gr[1], gr[2]), vsigma = (gr[3], z, gr[4]),
            v2rho2 = (H[1, 1], H[1, 2], H[2, 2]),
            v2rhosigma = (H[1, 3], z, H[1, 4], H[2, 3], z, H[2, 4]),
            v2sigma2 = (H[3, 3], z, H[3, 4], z, z, H[4, 4]),
        )
    end

    # The same restricted over (n, σ): n_σ = n/2, σ_σσ = σ/4.
    function spec_restricted(n, σ)
        x = [big(n), big(σ)]
        e(v) = spec_e(v[1] / 2, v[1] / 2, v[2] / 4, v[2] / 4)
        gr = ForwardDiff.gradient(e, x)
        H = ForwardDiff.hessian(e, x)
        return (e = e(x), vrho = gr[1], vsigma = gr[2], v2rho2 = H[1, 1], v2rhosigma = H[1, 2], v2sigma2 = H[2, 2])
    end

    flat(field) = field isa Tuple ? field : (field,)

    # The largest per-entry relative difference |got − want|/|want| over the keys of `want`; an entry
    # whose exact value is zero must be zero (else Inf).
    function worst(got, want)
        w = 0.0
        for k in keys(want), (a, b) in zip(flat(got[k]), flat(want[k]))
            if iszero(b)
                iszero(a) || return Inf
            else
                w = max(w, Float64(abs(big(a) - b) / abs(b)))
            end
        end
        return w
    end

    # The k-th derivative (k ≤ 4) of a function of one BigFloat variable at x from a 9-point stencil
    # (relative step 1e-40), exact to about 1e-80 at 1024 bits.
    function derivatives_at(f, x, K)
        h = x * big(10)^-40
        nodes = -4:4
        A = [big(j)^p for j in nodes, p in 0:8]
        c = A \ [f(x + j * h) for j in nodes]
        return [c[p + 1] * factorial(p) / h^p for p in 0:K]
    end
end

# Oracle 1: the spec's Libxc 7.0.0 reference rows, tolerance (a) of 1e-6 relative (the spec measured
# (E2) in BigFloat within 1.2e-13 of them).
@testitem "reference values of wb97x_d" setup = [WB97Reference] begin
    using .WB97Reference: RESTRICTED, POLARIZED
    f = wb97x_d()
    for (n, σ, (zk, vrho, vsigma)) in RESTRICTED
        r = xc_derivatives(f, Val(1), n, σ)
        @test r.e / n ≈ zk rtol = 1.0e-6
        @test r.vrho ≈ vrho rtol = 1.0e-6
        @test r.vsigma ≈ vsigma rtol = 1.0e-6
        @test energy_density(f, n, σ) == r.e
    end
    for (ρ, σ, (zk, va, vb, saa, sab, sbb)) in POLARIZED
        r = xc_derivatives(f, Val(1), ρ, σ)
        @test r.e / (ρ[1] + ρ[2]) ≈ zk rtol = 1.0e-6
        @test r.vrho[1] ≈ va rtol = 1.0e-6
        @test r.vrho[2] ≈ vb rtol = 1.0e-6
        @test r.vsigma[1] ≈ saa rtol = 1.0e-6
        @test r.vsigma[3] ≈ sbb rtol = 1.0e-6
        @test r.vsigma[2] === sab
    end
end

# Oracle 2: (E2) written from the spec in BigFloat (F of `F_spec`, the plain difference of (E10)),
# differentiated by nested ForwardDiff, against orders 0 to 2 of the package in Float64 at the points
# of a grid in density, polarization and reduced gradient; every entry within 1e-6 of its own exact
# value, entries whose exact value is zero zero.
@testitem "wb97x_d agrees with the spec in BigFloat to order 2" setup = [WB97Reference] begin
    using .WB97Reference: spec_polarized, spec_restricted, worst
    setprecision(BigFloat, 512) do
        f = wb97x_d()
        w = Ref(0.0)
        for n in (1.0e-6, 1.0e-3, 0.3, 4.0, 200.0), s2 in (0.0, 0.01, 1.0, 100.0)
            σ = n^(8 / 3) * s2
            w[] = max(w[], worst(xc_derivatives(f, Val(2), n, σ), spec_restricted(n, σ)))
        end
        for n in (1.0e-5, 0.02, 1.0, 50.0), ζ in (0.0, 0.5, 0.95, 1 - 1.0e-4), s2 in (0.0, 0.3, 30.0)
            ρ = (n * (1 + ζ) / 2, n * (1 - ζ) / 2)
            σ = (s2 * ρ[1]^(8 / 3), zero(n), 0.7 * s2 * ρ[2]^(8 / 3))
            w[] = max(w[], worst(xc_derivatives(f, Val(2), ρ, σ), spec_polarized(ρ, σ)))
        end
        @test w[] <= 1.0e-6
    end
end

# Orders 3 and 4: Float64 against the package's own functional in BigFloat (its AD path is the one
# checked against the spec above), at restricted and polarized points that include the extremes of
# the attenuation (large and small a) and of the reduced gradient.
@testitem "wb97x_d orders 3 and 4 agree with BigFloat" setup = [WB97Reference] begin
    using .WB97Reference: worst
    f, fb = wb97x_d(), wb97x_d(BigFloat)
    w = Ref(0.0)
    for K in (3, 4)
        for n in (1.0e-12, 1.0e-6, 0.1, 1.0, 1.0e3, 1.0e6), s2 in (0.0, 1.0e-3, 1.0, 1.0e4)
            σ = n^(8 / 3) * s2
            w[] = max(w[], worst(xc_derivatives(f, Val(K), n, σ), xc_derivatives(fb, Val(K), big(n), big(σ))))
        end
        for ρ in ((0.3, 0.1), (1.0, 1.0e-3), (1.0e-3, 4.0e-4), (50.0, 20.0), (1.0e-8, 6.0e-9)), s2 in (0.0, 0.5, 20.0)
            σ = (s2 * ρ[1]^(8 / 3), zero(s2), 0.5 * s2 * ρ[2]^(8 / 3))
            w[] = max(w[], worst(xc_derivatives(f, Val(K), ρ, σ), xc_derivatives(fb, Val(K), map(big, ρ), map(big, σ))))
        end
    end
    @test w[] <= 1.0e-6
end

# Independent check of orders 3 and 4 along each axis of a restricted point: the derivatives of the
# spec's (E2) by a high-order stencil in BigFloat, against the package.
@testitem "wb97x_d axis derivatives of orders 3 and 4 agree with the spec" setup = [WB97Reference] begin
    using .WB97Reference: spec_e, derivatives_at
    setprecision(BigFloat, 1024) do
        f = wb97x_d()
        n, σ = big(3) / 10, big(1) / 5
        dn = derivatives_at(x -> spec_e(x / 2, x / 2, σ / 4, σ / 4), n, 4)
        ds = derivatives_at(x -> spec_e(n / 2, n / 2, x / 4, x / 4), σ, 4)
        r = xc_derivatives(f, Val(4), Float64(n), Float64(σ))
        for (got, want) in ((r.v3rho3, dn[4]), (r.v4rho4, dn[5]), (r.v3sigma3, ds[4]), (r.v4sigma4, ds[5]))
            @test abs(got - want) <= 1.0e-6 * abs(want)
        end
    end
end

# Float32: every entry within one eps(Float32) of its own exact value at orders 0 to 2 (the
# evaluation is in Float64 and rounded once).
@testitem "wb97x_d in Float32 is within an eps of the exact values" setup = [WB97Reference] begin
    using .WB97Reference: worst
    f, fb = wb97x_d(Float32), wb97x_d(BigFloat)
    w = Ref(0.0)
    for K in 0:2
        for n in (1.0f-6, 0.1f0, 3.0f0), σ in (0.0f0, 0.01f0, 2.0f0)
            w[] = max(w[], worst(xc_derivatives(f, Val(K), n, σ), xc_derivatives(fb, Val(K), big(n), big(σ))))
        end
        ρ, σ = (0.3f0, 0.1f0), (0.02f0, 0.005f0, 0.01f0)
        w[] = max(w[], worst(xc_derivatives(f, Val(K), ρ, σ), xc_derivatives(fb, Val(K), map(big, ρ), map(big, σ))))
    end
    @test w[] <= Float64(eps(Float32))
    @test PureXC._float32_max_order(typeof(f)) == -1
end

# The attenuation function against `F_spec` (the series (E3) for x ≤ 4, the closed form above), values
# and derivatives to order 3, over x from 5e-3 (a = 100) to 40 (a = 0.0125), across the switch at
# x = 5/3; and finite, in (0, 1) and increasing at extreme arguments.
@testitem "attenuation function agrees with the spec" setup = [WB97Reference] begin
    using .WB97Reference: F_spec, derivatives_at
    using PureTaylor: variable
    setprecision(BigFloat, 1024) do
        w = Ref(0.0)
        for x in exp.(range(log(5.0e-3), log(25.0), length = 50))
            F = PureXC._attenuation(variable(Val(1), Val(4), Val(1), x))
            ref = derivatives_at(F_spec, big(x), 4)
            for k in 0:4
                w[] = max(w[], Float64(abs(F.c[k + 1] * factorial(k) - ref[k + 1]) / abs(ref[k + 1])))
            end
        end
        @test w[] <= 1.0e-12
    end
    # Extremes, orders 0 to 4: the small-x series F = x²/9 – x⁴/60 + … and the large-x expansion
    # F = 1 – 4√π/(3x) + 2/x² + O(x⁻³), differentiated term by term.
    for x in (1.0e-8, 1.0e-4)
        F = PureXC._attenuation(variable(Val(1), Val(4), Val(1), x))
        want = (x^2 / 9 - x^4 / 60, 2x / 9 - 4x^3 / 60, 2 / 9 - 12x^2 / 60, -24x / 60, -24 / 60)
        for k in 0:4
            @test F.c[k + 1] * factorial(k) ≈ want[k + 1] rtol = 1.0e-6
        end
    end
    for x in (1.0e3, 1.0e5)
        F = PureXC._attenuation(variable(Val(1), Val(4), Val(1), x))
        a = 4 * sqrt(π) / 3
        want = (1 - a / x + 2 / x^2, a / x^2 - 4 / x^3, -2a / x^3 + 12 / x^4, 6a / x^4 - 48 / x^5, -24a / x^5 + 240 / x^6)
        for k in 0:4
            @test F.c[k + 1] * factorial(k) ≈ want[k + 1] rtol = 1.0e-5
        end
    end
    for x in (1.0e-8, 1.0e-3, 5 / 3, nextfloat(5 / 3), 100.0, 1.0e5, 1.0e12)
        F = PureXC._attenuation(variable(Val(1), Val(4), Val(1), x))
        @test all(isfinite, F.c) && 0 < F.c[1] < 1 && F.c[2] > 0
    end
    # Float32 values within a few eps of the Float64 ones.
    for x in (0.1f0, 1.0f0, 1.6f0, 1.7f0, 5.0f0, 50.0f0)
        @test PureXC._attenuation(x) ≈ PureXC._attenuation(Float64(x)) rtol = 4 * eps(Float32)
    end
end

# erf for x ≥ 5/3 against the BigFloat erf series, and its series derivatives (2/√π) exp(−x²), (−2x)
# times that, …
@testitem "erf of the attenuation function" begin
    using PureTaylor: variable
    setprecision(BigFloat, 600) do
        for x in (5 / 3, 2.0, 3.5, 3.99, 4.0, 5.0, 7.0, 12.0)
            bx = big(x)
            erf_series = 2 / sqrt(big(π)) * sum((-1)^j * bx^(2j + 1) / (factorial(big(j)) * (2j + 1)) for j in 0:1200)
            @test PureXC._erf_large(x) ≈ Float64(erf_series) rtol = 4 * eps()
            erfc_exact = 1 - erf_series
            @test PureXC._erfc_large(x) ≈ Float64(erfc_exact) rtol = 5.0e-14
            @test PureXC._erfc_large(Float32(x)) ≈ Float32(erfc_exact) rtol = 8 * eps(Float32)
            e = PureXC._erf_large(variable(Val(1), Val(3), Val(1), x))
            g = 2 / sqrt(big(π)) * exp(-bx^2)
            @test e.c[2] ≈ Float64(g) rtol = 1.0e-12
            @test e.c[3] ≈ Float64(-bx * g) rtol = 1.0e-12
            @test e.c[4] ≈ Float64((2bx^2 - 1) * g / 3) rtol = 1.0e-12
        end
    end
end

# Exact-exchange data: ω = 0.2, short-range fraction 1 − c_x0 = 0.222036 and long-range fraction 1 in
# the number type; `exx_fraction` of a range-separated functional throws; a global functional has ω = 0.
@testitem "wb97x_d exact-exchange data" begin
    for T in (Float64, Float32, BigFloat)
        x = exact_exchange(wb97x_d(T))
        @test x isa PureXC.ExactExchange{T}
        want = T === BigFloat ? parse(BigFloat, "0.222036") : T(0.222036)
        @test x.omega ≈ (T === BigFloat ? parse(BigFloat, "0.2") : T(0.2)) rtol = 2 * eps(T)
        @test isone(x.long_range)
        @test x.short_range ≈ want rtol = 2 * eps(T)
    end
    @test_throws "range-separated" exx_fraction(wb97x_d())
    x = exact_exchange(lda_x())
    @test iszero(x.omega) && iszero(x.short_range) && iszero(x.long_range)
    @test exact_exchange(m062x_x()).short_range == 0.54
    @test_throws "ω > 0" PureXC.WB97XD{Float64}((1, 0, 0, 0, 0), (1, 0, 0, 0, 0), (1, 0, 0, 0, 0), 0.0, lda_c_pw(), wb97x_d().thresholds)
end

# The rules of spec section 7: rule 1 (below n_thr every output is zero, at n_thr it is not), rule 2 (a
# polarized channel is raised to n_thr, the energy takes the caller's n), rule 3 (a channel at or below
# n_thr contributes nothing of its own; restricted n ≤ 2 n_thr), rule 4 (σ is raised to the floor and
# the restricted floor is a quarter of the polarized one), σ_αβ unused.
@testitem "wb97x_d threshold rules" setup = [WB97Reference] begin
    using .WB97Reference: spec_polarized, worst
    f = wb97x_d()
    t = f.thresholds
    nthr = t.density
    zero_at(args...) = all(x -> all(iszero, x isa Tuple ? x : (x,)), values(xc_derivatives(f, Val(2), args...)))
    @test zero_at(prevfloat(nthr), 0.0)
    @test zero_at((0.3 * nthr, 0.6 * nthr), (0.0, 0.0, 0.0))
    @test !zero_at(nthr, 0.0)
    # Rule 4: σ at and below the floor give identical outputs; above it they do not.
    fl = t.sigma_floor
    @test xc_derivatives(f, Val(2), 1.0e-12, 0.0) == xc_derivatives(f, Val(2), 1.0e-12, fl)
    @test xc_derivatives(f, Val(2), 1.0e-12, fl / 2) == xc_derivatives(f, Val(2), 1.0e-12, fl)
    @test xc_derivatives(f, Val(2), 1.0e-12, 1.5 * fl) != xc_derivatives(f, Val(2), 1.0e-12, fl)
    @test xc_derivatives(f, Val(1), (0.01, 1.0e-12), (1.0e-3, 0.0, 0.0)) == xc_derivatives(f, Val(1), (0.01, 1.0e-12), (1.0e-3, 0.0, fl))
    # Rules 2 and 3: a channel at or below n_thr is raised to n_thr and cut off, so every channel
    # value up to n_thr gives the same outputs. The seed scales of σ depend on the caller's total density and
    # move the last bits, so the outputs are compared at a density whose sum with n_thr rounds to itself.
    @test 200.0 + nthr == 200.0
    @test xc_derivatives(f, Val(2), (200.0, 0.0), (1.0e-3, 0.0, 0.0)) == xc_derivatives(f, Val(2), (200.0, nthr), (1.0e-3, 0.0, 0.0))
    # The cut channel has no term of its own: every output is that of the spec without it, (a) within 1e-6 relative. Its own
    # term would be 1.1e-4 of vrho[2].
    setprecision(BigFloat, 512) do
        ρ, σ = (0.01, nthr), (1.0e-3, 0.0, fl)
        @test worst(xc_derivatives(f, Val(2), ρ, σ), spec_polarized(ρ, σ; cutb = true)) <= 1.0e-6
    end
    # At a density where the sum differs the scales move the outputs by about 1 eps; the bound is 2 eps. The energy
    # takes the caller's n.
    a = xc_derivatives(f, Val(2), (0.01, 0.0), (1.0e-3, 0.0, 0.0))
    b = xc_derivatives(f, Val(2), (0.01, nthr), (1.0e-3, 0.0, 0.0))
    @test all(k -> all(((u, v),) -> abs(u - v) <= 2 * eps() * abs(v), zip(a[k], b[k])), (:vrho, :vsigma, :v2rho2))
    @test a.e * (0.01 + nthr) / 0.01 ≈ b.e rtol = 1.0e-13
    c = xc_derivatives(f, Val(2), (0.01, 1.0000001 * nthr), (1.0e-3, 0.0, 0.0))
    @test c.vrho[2] != b.vrho[2]
    # Restricted n at or below 2 n_thr cuts both channels: the energy is the opposite-spin term alone.
    lo, hi = 2 * nthr, 2.001 * nthr
    @test xc_derivatives(f, Val(1), lo, 0.0).e / lo != xc_derivatives(f, Val(1), hi, 0.0).e / hi
    @test xc_derivatives(f, Val(1), lo, 4.0e-30).e ≈ xc_derivatives(f, Val(1), (nthr, nthr), (1.0e-30, 0.0, 1.0e-30)).e rtol = 1.0e-13
    @test energy_density(f, (0.01, 0.0), (1.0e-3, 0.0, 0.0)) ≈ xc_derivatives(f, Val(1), (0.01, 0.0), (1.0e-3, 0.0, 0.0)).e rtol = 1.0e-14
    @test PureXC._energy_density(f, (0.01, 0.0), (1.0e-3, 0.0, 0.0)) ≈ xc_derivatives(f, Val(1), (0.01, 0.0), (1.0e-3, 0.0, 0.0)).e rtol = 1.0e-14
    # σ_αβ is not an input of the functional.
    p = xc_derivatives(f, Val(2), (0.3, 0.1), (0.02, 0.005, 0.01))
    q = xc_derivatives(f, Val(2), (0.3, 0.1), (0.02, -0.003, 0.01))
    @test p == q && iszero(p.vsigma[2]) && all(iszero, (p.v2rhosigma[2], p.v2rhosigma[5], p.v2sigma2[2], p.v2sigma2[4], p.v2sigma2[5]))
    # Symmetry: exchanging the spins exchanges the outputs.
    s = xc_derivatives(f, Val(2), (0.1, 0.3), (0.01, 0.005, 0.02))
    r = xc_derivatives(f, Val(2), (0.3, 0.1), (0.02, 0.005, 0.01))
    @test s.e ≈ r.e rtol = 1.0e-13
    @test s.vrho[1] ≈ r.vrho[2] rtol = 1.0e-13
    @test s.vsigma[3] ≈ r.vsigma[1] rtol = 1.0e-13
    # The restricted point equals the unpolarized polarized point.
    u = xc_derivatives(f, Val(2), 0.4, 0.08)
    v = xc_derivatives(f, Val(2), (0.2, 0.2), (0.02, 0.02, 0.02))
    @test u.e ≈ v.e rtol = 1.0e-13
    @test u.vrho ≈ v.vrho[1] rtol = 1.0e-13
end

# The array layer gives the outputs of the point evaluations bit for bit, Float64 and Float32, restricted and
# polarized.
@testitem "wb97x_d array layer agrees with the points" begin
    for T in (Float64, Float32)
        f = wb97x_d(T)
        ρ = T.([1.0e-3, 0.5, 2.0, 1.0e-16, 30.0])
        σ = T.([1.0e-4, 0.3, 1.0, 0.0, 1.0e3])
        out = xc_outputs(f, Val(2), ρ, σ)
        xc_evaluate!(out, f, Val(2), ρ, σ)
        for i in eachindex(ρ)
            r = xc_derivatives(f, Val(2), ρ[i], σ[i])
            @test out.e[i] == r.e && out.vrho[i] == r.vrho && out.vsigma[i] == r.vsigma && out.v2sigma2[i] == r.v2sigma2
        end
        ρp = T[0.3 1.0 1.0e-3; 0.1 1.0e-3 1.0e-3]
        σp = T[0.02 0.5 1.0e-6; 0.005 1.0e-4 0.0; 0.01 1.0e-6 1.0e-6]
        o = xc_outputs(f, Val(2), ρp, σp)
        xc_evaluate!(o, f, Val(2), ρp, σp)
        for i in axes(ρp, 2)
            r = xc_derivatives(f, Val(2), (ρp[1, i], ρp[2, i]), (σp[1, i], σp[2, i], σp[3, i]))
            @test o.e[i] == r.e && o.vrho[:, i] == collect(r.vrho) && o.v2rhosigma[:, i] == collect(r.v2rhosigma)
        end
    end
end

# The erfc interpolation coefficients of `PureXC._ERFC_FLOAT64` and `_ERFC_FLOAT32`: the polynomials
# through Ψ(x) = x/cf(x), cf the continued fraction of erfc, at the Chebyshev nodes of each interval,
# fitted in 384-bit BigFloat and rounded once.
@testitem "erfc coefficients" begin
    setprecision(BigFloat, 384) do
        function psi(x)
            f = x
            for k in 1500:-1:1
                f = x + (big(k) / 2) / f
            end
            return x / f
        end
        function fit(g, a, b, c, D)
            nodes = [(a + b) / 2 + (b - a) / 2 * cospi(big(2j + 1) / (2D)) for j in 0:(D - 1)]
            V = [(s - c)^i for s in nodes, i in 0:(D - 1)]
            return V \ [g(s) for s in nodes]
        end
        split = big(PureXC._ERFC_SPLIT)
        mid = fit(t -> psi(inv(t)), 1 / split, big(3) / 5, big(PureXC._ERFC_CENTER), 17)
        tail = fit(w -> psi(inv(sqrt(w))), big(0), 1 / split^2, big(0), 13)
        for (R, c) in ((Float64, PureXC._ERFC_FLOAT64), (Float32, PureXC._ERFC_FLOAT32))
            @test collect(c.mid) == R.(mid)
            @test collect(c.tail) == R.(tail)
        end
    end
end
