# Tests of `wb97m_v` from the spec `hyb/hyb_mgga_xc_wb97m_v.md`. Polarized rows give ((n_α, n_β),
# (σ_αα, σ_αβ, σ_ββ), (τ_α, τ_β)); vector fields are tuples in the layout of `xc_derivatives`.
@testmodule WB97MVReference begin
    using PureXC
    using ForwardDiff

    # Spec section 9, Libxc 7.0.0, Float64: restricted (n, σ, τ, (zk, vrho, vsigma, vtau)) and
    # polarized ((n_α, n_β), σ, τ, (zk, vrho_α, vrho_β, vsigma_αα, vsigma_ββ, vtau_α, vtau_β)).
    const RESTRICTED = (
        (1.0e-6, 1.0e-14, 2.0e-9, (-0.00422893249497955, -0.0043009837324435125, 197871.83373479516, -1.8893546226660893)),
        (0.01, 0.001, 0.05, (-0.13476376425649825, -0.126687578088471, -0.07946240227939379, -0.005012945369337072)),
        (1.0, 0.5, 3.0, (-0.5484979694413714, -0.7918915026712914, -0.003582910271186095, 0.007430157190568238)),
        (100.0, 1.0e4, 200.0, (-3.415745966285068, -4.677221035839951, -9.300103197340436e-6, 0.008859473601877232)),
    )
    const POLARIZED = (
        ((0.3, 0.1), (0.02, 0.005, 0.01), (0.1, 0.05), (-0.38685638937791333, -0.562408581934357, -0.5259352628644686, -0.012836451891241264, 0.031420711846626016, -0.026658233256804078, -0.03410345857314289)),
        ((1.0, 0.001), (0.5, 1.0e-4, 1.0e-6), (1.0, 0.002), (-0.6418567506370138, -0.8690445125366751, -0.6839123991966939, -0.003181123163467501, 59.545586397404556, -0.038719658012187845, -0.002590832729712516)),
    )

    # The decimals of spec section 5.
    const CX = ("0.85", "0.259", "1.007")
    const CSS = ("0.443", "-4.535", "-3.39", "4.278", "-1.437")
    const COS = ("1.0", "1.358", "2.924", "-1.39", "-8.812", "9.142")
    big_tuple(t) = map(s -> parse(BigFloat, s), t)

    # The coefficients' sums of w^i u^j of (E5)–(E7), written from the spec's exponent tables.
    gx(c, w, u) = c[1] + c[2] * w + c[3] * u
    gss(c, w, u) = c[1] + c[2] * w + c[3] * w^2 + c[4] * w^4 * u^3 + c[5] * u^4
    gos(c, w, u) = c[1] + c[2] * w + c[3] * w^2 + c[4] * w^6 + c[5] * w^2 * u + c[6] * w^6 * u

    # (E2) in BigFloat from the spec, with the plain difference of (E7), w and w_αβ as (E5) and (E7)
    # write them, at channels above every threshold; ε_c of `lda_c_pw_mod(BigFloat)`.
    function spec_e(F_spec, na, nb, saa, sbb, τa, τb)
        pw = lda_c_pw_mod(BigFloat)
        cx, css, cos = big_tuple(CX), big_tuple(CSS), big_tuple(COS)
        ω = parse(BigFloat, "0.3")
        rs(n) = cbrt(3 / (4 * big(π) * n))
        function channel(n, σ, τ)
            s2 = σ / n^(big(8) / 3)
            kf = cbrt(6 * big(π)^2 * n)
            ex = -(big(3) / 2) * cbrt(3 / (4 * big(π))) * n^(big(4) / 3) * F_spec(kf / ω)
            ec = n * PureXC._pw92_G(rs(n), sqrt(rs(n)), pw.params[2])
            τu = 3 * kf^2 * n / 10
            w = (τu - τ) / (τu + τ)
            u(γ) = γ * s2 / (1 + γ * s2)
            return ex * gx(cx, w, u(big(1) / 250)) + ec * gss(css, w, u(big(1) / 5)), s2, ec, τu / τ
        end
        ta, s2a, ea, tra = channel(na, saa, τa)
        tb, s2b, eb, trb = channel(nb, sbb, τb)
        n = na + nb
        ζ = (na - nb) / n
        ec = n * PureXC._pw92_eps(pw, rs(n), ζ, 2 * na / n, 2 * nb / n, big(2.220446049250313e-16))
        t = (tra + trb) / 2
        wab = (t - 1) / (t + 1)
        s2 = (s2a + s2b) / 2
        return ta + tb + (ec - ea - eb) * gos(cos, wab, big(6) / 1000 * s2 / (1 + big(6) / 1000 * s2))
    end

    # The outputs of orders 0 to 2 of `spec_e` polarized over (n_α, n_β, σ_αα, σ_ββ, τ_α, τ_β), by nested
    # ForwardDiff on BigFloat, in the layout of `xc_derivatives`.
    function spec_polarized(F_spec, ρ, σ, τ)
        x = [big(ρ[1]), big(ρ[2]), big(σ[1]), big(σ[3]), big(τ[1]), big(τ[2])]
        e(v) = spec_e(F_spec, v...)
        gr = ForwardDiff.gradient(e, x)
        H = ForwardDiff.hessian(e, x)
        z = zero(gr[1])
        return (
            e = e(x), vrho = (gr[1], gr[2]), vsigma = (gr[3], z, gr[4]), vtau = (gr[5], gr[6]),
            v2rho2 = (H[1, 1], H[1, 2], H[2, 2]),
            v2rhosigma = (H[1, 3], z, H[1, 4], H[2, 3], z, H[2, 4]),
            v2rhotau = (H[1, 5], H[1, 6], H[2, 5], H[2, 6]),
            v2sigma2 = (H[3, 3], z, H[3, 4], z, z, H[4, 4]),
            v2sigmatau = (H[3, 5], H[3, 6], z, z, H[4, 5], H[4, 6]),
            v2tau2 = (H[5, 5], H[5, 6], H[6, 6]),
        )
    end

    # The same restricted over (n, σ, τ): n_σ = n/2, σ_σσ = σ/4, τ_σ = τ/2.
    function spec_restricted(F_spec, n, σ, τ)
        x = [big(n), big(σ), big(τ)]
        e(v) = spec_e(F_spec, v[1] / 2, v[1] / 2, v[2] / 4, v[2] / 4, v[3] / 2, v[3] / 2)
        gr = ForwardDiff.gradient(e, x)
        H = ForwardDiff.hessian(e, x)
        return (
            e = e(x), vrho = gr[1], vsigma = gr[2], vtau = gr[3], v2rho2 = H[1, 1], v2rhosigma = H[1, 2],
            v2rhotau = H[1, 3], v2sigma2 = H[2, 2], v2sigmatau = H[2, 3], v2tau2 = H[3, 3],
        )
    end
end

# The spec's Libxc 7.0.0 reference rows. The polarized rows are within 1e-6 relative of (E2) in
# BigFloat by section 9 (the second row's weak channel is Libxc's error, 1.2e-13).
@testitem "reference values of wb97m_v" setup = [WB97Reference, WB97MVReference] begin
    using .WB97MVReference: RESTRICTED, POLARIZED
    f = wb97m_v()
    for (n, σ, τ, (zk, vrho, vsigma, vtau)) in RESTRICTED
        r = xc_derivatives(f, Val(1), n, σ, τ)
        @test r.e / n ≈ zk rtol = 1.0e-6
        @test r.vrho ≈ vrho rtol = 1.0e-6
        @test r.vsigma ≈ vsigma rtol = 1.0e-6
        @test r.vtau ≈ vtau rtol = 1.0e-6
        @test energy_density(f, n, σ, τ) == r.e
    end
    for (ρ, σ, τ, (zk, va, vb, saa, sbb, ta, tb)) in POLARIZED
        r = xc_derivatives(f, Val(1), ρ, σ, τ)
        @test r.e / (ρ[1] + ρ[2]) ≈ zk rtol = 1.0e-6
        @test r.vrho[1] ≈ va rtol = 1.0e-6
        @test r.vrho[2] ≈ vb rtol = 1.0e-6
        @test r.vsigma[1] ≈ saa rtol = 1.0e-6
        @test r.vsigma[3] ≈ sbb rtol = 1.0e-6
        @test iszero(r.vsigma[2])
        @test r.vtau[1] ≈ ta rtol = 1.0e-6
        @test r.vtau[2] ≈ tb rtol = 1.0e-6
    end
end

# (E2) from the spec in BigFloat, differentiated by nested ForwardDiff, against orders 0 to 2 of the
# package in Float64 on a grid of density, polarization, reduced gradient and τ/τ^unif (from 1e-3 to
# 1e3); every entry within 1e-6 of its own exact value, entries whose exact value is zero zero.
@testitem "wb97m_v agrees with the spec in BigFloat to order 2" setup = [WB97Reference, WB97MVReference] begin
    using .WB97MVReference: spec_polarized, spec_restricted
    using .WB97Reference: worst, F_spec
    setprecision(BigFloat, 512) do
        f = wb97m_v()
        w = Ref(0.0)
        for n in (1.0e-6, 1.0e-3, 0.3, 4.0, 200.0), s2 in (0.0, 0.01, 1.0, 100.0), r in (1.0e-3, 0.3, 2.0, 1.0e3)
            σ0 = n^(8 / 3) * s2
            τu = 0.3 * (6 * π^2)^(2 / 3) * (n / 2)^(5 / 3) * 2
            τ = τu * r
            σ = min(σ0, 8 * n * τ * 0.9)
            w[] = max(w[], worst(xc_derivatives(f, Val(2), n, σ, τ), spec_restricted(F_spec, n, σ, τ)))
        end
        for n in (1.0e-5, 0.02, 1.0, 50.0), ζ in (0.0, 0.5, 0.95, 1 - 1.0e-4), s2 in (0.0, 0.3, 30.0), r in (0.01, 1.7, 40.0)
            ρ = (n * (1 + ζ) / 2, n * (1 - ζ) / 2)
            τu(m) = 0.3 * (6 * π^2)^(2 / 3) * m^(5 / 3)
            τ = (r * τu(ρ[1]), 0.6 * r * τu(ρ[2]))
            σ = (min(s2 * ρ[1]^(8 / 3), 7 * ρ[1] * τ[1]), zero(n), min(0.7 * s2 * ρ[2]^(8 / 3), 7 * ρ[2] * τ[2]))
            w[] = max(w[], worst(xc_derivatives(f, Val(2), ρ, σ, τ), spec_polarized(F_spec, ρ, σ, τ)))
        end
        @test w[] <= 1.0e-6
    end
end

# Orders 3 and 4: Float64 against the package's own functional in BigFloat (its AD path is the one
# checked against the spec above), at points that include the extremes of the attenuation, of the
# reduced gradient and of τ/τ^unif.
@testitem "wb97m_v orders 3 and 4 agree with BigFloat" setup = [WB97Reference, WB97MVReference] begin
    using .WB97Reference: worst
    f, fb = wb97m_v(), wb97m_v(BigFloat)
    w = Ref(0.0)
    for K in (3, 4)
        for n in (1.0e-10, 1.0e-6, 0.1, 1.0, 1.0e3), s2 in (0.0, 1.0e-3, 1.0), r in (1.0e-3, 0.7, 30.0)
            τ = r * 0.3 * (3 * π^2)^(2 / 3) * n^(5 / 3)
            σ = min(n^(8 / 3) * s2, 4 * n * τ)
            w[] = max(w[], worst(xc_derivatives(f, Val(K), n, σ, τ), xc_derivatives(fb, Val(K), big(n), big(σ), big(τ))))
        end
        for ρ in ((0.3, 0.1), (1.0, 1.0e-3), (1.0e-3, 4.0e-4), (50.0, 20.0)), s2 in (0.0, 0.5), r in (0.05, 3.0)
            τ = (r * 0.3 * (6 * π^2)^(2 / 3) * ρ[1]^(5 / 3), 0.6 * r * 0.3 * (6 * π^2)^(2 / 3) * ρ[2]^(5 / 3))
            σ = (min(s2 * ρ[1]^(8 / 3), 4 * ρ[1] * τ[1]), zero(s2), min(0.5 * s2 * ρ[2]^(8 / 3), 4 * ρ[2] * τ[2]))
            w[] = max(w[], worst(xc_derivatives(f, Val(K), ρ, σ, τ), xc_derivatives(fb, Val(K), map(big, ρ), map(big, σ), map(big, τ))))
        end
    end
    @test w[] <= 1.0e-6
end

# Independent check of orders 3 and 4 along each axis of a restricted point: the derivatives of the
# spec's (E2) by a high-order stencil in BigFloat, against the package.
@testitem "wb97m_v axis derivatives of orders 3 and 4 agree with the spec" setup = [WB97Reference, WB97MVReference] begin
    using .WB97MVReference: spec_e
    using .WB97Reference: derivatives_at, F_spec
    setprecision(BigFloat, 1024) do
        f = wb97m_v()
        n, σ, τ = big(3) / 10, big(1) / 5, big(1) / 2
        e(n, σ, τ) = spec_e(F_spec, n / 2, n / 2, σ / 4, σ / 4, τ / 2, τ / 2)
        dn = derivatives_at(x -> e(x, σ, τ), n, 4)
        ds = derivatives_at(x -> e(n, x, τ), σ, 4)
        dt = derivatives_at(x -> e(n, σ, x), τ, 4)
        r = xc_derivatives(f, Val(4), Float64(n), Float64(σ), Float64(τ))
        for (got, want) in (
                (r.v3rho3, dn[4]), (r.v4rho4, dn[5]), (r.v3sigma3, ds[4]), (r.v4sigma4, ds[5]),
                (r.v3tau3, dt[4]), (r.v4tau4, dt[5]),
            )
            @test abs(got - want) <= 1.0e-6 * abs(want)
        end
    end
end

# Float32: every entry within one eps(Float32) of its own exact value at orders 0 to 2 (the
# evaluation is in Float64 and rounded once).
@testitem "wb97m_v in Float32 is within an eps of the exact values" setup = [WB97Reference, WB97MVReference] begin
    using .WB97Reference: worst
    f, fb = wb97m_v(Float32), wb97m_v(BigFloat)
    w = Ref(0.0)
    for K in 0:2
        for n in (1.0f-6, 0.1f0, 3.0f0), τr in (0.3f0, 3.0f0)
            τ = τr * 0.3f0 * 9.0f0 * n^(5.0f0 / 3)
            for σ in (0.0f0, 0.01f0 * n)
                w[] = max(w[], worst(xc_derivatives(f, Val(K), n, σ, τ), xc_derivatives(fb, Val(K), big(n), big(σ), big(τ))))
            end
        end
        ρ, σ, τ = (0.3f0, 0.1f0), (0.02f0, 0.005f0, 0.01f0), (0.1f0, 0.05f0)
        w[] = max(w[], worst(xc_derivatives(f, Val(K), ρ, σ, τ), xc_derivatives(fb, Val(K), map(big, ρ), map(big, σ), map(big, τ))))
    end
    @test w[] <= Float64(eps(Float32))
    @test PureXC._float32_max_order(typeof(f)) == -1
end

# The parameters of spec section 5 and the exact-exchange data: ω = 0.3, short-range 0.15, long-range 1,
# VV10 b = 6 and C = 0.01 as data.
@testitem "wb97m_v data and exact-exchange fractions" begin
    for T in (Float64, Float32, BigFloat)
        f = wb97m_v(T)
        x = exact_exchange(f)
        d(s) = parse(BigFloat, s)
        tol = T === BigFloat ? 1.0e-70 : 2 * eps(T)
        @test x.omega ≈ T(d("0.3")) rtol = tol
        @test x.short_range ≈ T(d("0.15")) rtol = tol
        @test isone(x.long_range)
        @test f.nlc_b == 6
        @test f.nlc_C ≈ T(d("0.01")) rtol = tol
        @test f.cx[1] + x.short_range ≈ 1 rtol = tol
    end
    @test_throws "range-separated" exx_fraction(wb97m_v())
    @test_throws "ω > 0" PureXC.WB97MV{Float64}(
        (1, 0, 0), (1, 0, 0, 0, 0), (1, 0, 0, 0, 0, 0), 0.0, 6.0, 0.01, lda_c_pw_mod(), wb97m_v().thresholds, 1.0e-20,
    )
end

# The rules of spec section 7 with the probes of its "Libxc behavior" list: R1 and P1 (below n_thr every
# output is zero, at n_thr it is not), R2 (σ floor, τ floor, the σ ≤ 8nτ bound), R3 and P2–P4 (channels
# at or below n_thr, the energy takes the caller's n), σ_αβ unused.
@testitem "wb97m_v threshold rules" begin
    f = wb97m_v()
    t = f.thresholds
    nthr = t.density
    zero_at(args...) = all(x -> all(iszero, x isa Tuple ? x : (x,)), values(xc_derivatives(f, Val(2), args...)))
    @test zero_at(prevfloat(nthr), 0.0, 1.0e-10)
    @test zero_at((0.49 * nthr, 0.5 * nthr), (0.0, 0.0, 0.0), (1.0e-10, 1.0e-10))
    @test !zero_at(nthr, 0.0, 1.0e-10)
    # Libxc's values at the threshold (spec section 7): restricted zk at n = n_thr; polarized (n_thr/2,
    # n_thr/2) and (0, n_thr).
    @test xc_derivatives(f, Val(0), nthr, 0.0, 1.0e-10).e / nthr ≈ -3.717107201658603e-5 rtol = 1.0e-6
    @test xc_derivatives(f, Val(0), (nthr / 2, nthr / 2), (0.0, 0.0, 0.0), (1.0e-10, 1.0e-10)).e / nthr ≈ -4.6625319273391804e-5 rtol = 1.0e-6
    @test xc_derivatives(f, Val(0), (0.0, nthr), (0.0, 0.0, 0.0), (1.0e-10, 1.0e-10)).e / nthr ≈ -4.6625319273391804e-5 rtol = 1.0e-6
    # R3: restricted n/2 at and just above n_thr (the exchange and same-spin terms switch on).
    @test xc_derivatives(f, Val(0), 2 * nthr, 0.0, 1.0e-10).e / (2 * nthr) ≈ -4.656697936378285e-5 rtol = 1.0e-6
    @test xc_derivatives(f, Val(0), 2.01 * nthr, 0.0, 1.0e-10).e / (2.01 * nthr) ≈ -5.633523013017324e-5 rtol = 1.0e-6
    # The σ floor σ_thr² (restricted, n = 1e-12, τ = 1e-15): σ ∈ {0, ½, 1}·floor identical, 1.5·floor not.
    fl = t.sigma_floor
    r0 = xc_derivatives(f, Val(2), 1.0e-12, fl, 1.0e-15)
    @test r0.e / 1.0e-12 ≈ -9.515628680141424e-5 rtol = 1.0e-6
    @test r0.vsigma ≈ -8.567344215924935e12 rtol = 1.0e-6
    @test xc_derivatives(f, Val(2), 1.0e-12, 0.0, 1.0e-15) == r0
    @test xc_derivatives(f, Val(2), 1.0e-12, fl / 2, 1.0e-15) == r0
    @test xc_derivatives(f, Val(2), 1.0e-12, 1.5 * fl, 1.0e-15) != r0
    # The τ floor 1e-20 on the restricted total.
    q0 = xc_derivatives(f, Val(2), 1.0e-3, 0.0, 1.0e-20)
    @test xc_derivatives(f, Val(2), 1.0e-3, 0.0, 0.0) == q0
    @test xc_derivatives(f, Val(2), 1.0e-3, 0.0, 0.5e-20) == q0
    @test xc_derivatives(f, Val(2), 1.0e-3, 0.0, 1.5e-20) != q0
    # The bound σ ≤ 8nτ lowers σ and leaves τ: n = 0.1, σ = 0.01 at τ = 0.00625 is the point σ = 8nτ.
    c = xc_derivatives(f, Val(2), 0.1, 0.01, 0.00625)
    @test c == xc_derivatives(f, Val(2), 0.1, (8 * 0.1) * 0.00625, 0.00625)
    @test c.e / 0.1 ≈ -0.17755206747923977 rtol = 1.0e-6
    @test c.vsigma ≈ -0.09546820600188582 rtol = 1.0e-6
    @test c.vtau ≈ -0.2649474978042918 rtol = 1.0e-6
    # P2–P4: a channel at or below n_thr is raised to n_thr and cut, so every channel value up to n_thr
    # gives the same derivatives and the energy takes the caller's n.
    a = xc_derivatives(f, Val(2), (0.01, 0.0), (1.0e-3, 0.0, 0.0), (0.05, 0.0))
    b = xc_derivatives(f, Val(2), (0.01, nthr), (1.0e-3, 0.0, 0.0), (0.05, 0.0))
    @test a.vrho == b.vrho && a.vtau == b.vtau && a.v2rho2 == b.v2rho2
    @test a.vsigma[3] ≈ b.vsigma[3] rtol = 1.0e-14
    @test a.e * (0.01 + nthr) / 0.01 ≈ b.e rtol = 1.0e-13
    @test a.e / 0.01 ≈ -0.1531176927691486 rtol = 1.0e-6
    @test a.vrho[2] ≈ 0.03643716355259796 rtol = 1.0e-4
    @test a.vtau[2] ≈ -550490.15862504 rtol = 1.0e-4
    @test energy_density(f, (0.01, 0.0), (1.0e-3, 0.0, 0.0), (0.05, 0.0)) ≈ a.e rtol = 1.0e-14
    @test xc_derivatives(f, Val(1), 2 * nthr, 4.0e-30, 1.0e-10).e ≈ xc_derivatives(f, Val(1), (nthr, nthr), (1.0e-30, 0.0, 1.0e-30), (5.0e-11, 5.0e-11)).e rtol = 1.0e-13
    @test xc_derivatives(f, Val(2), (0.01, 1.0000001 * nthr), (1.0e-3, 0.0, 0.0), (0.05, 0.0)).vrho[2] != b.vrho[2]
    # σ_αβ is not an input of the functional.
    p = xc_derivatives(f, Val(2), (0.3, 0.1), (0.02, 0.005, 0.01), (0.1, 0.05))
    @test p == xc_derivatives(f, Val(2), (0.3, 0.1), (0.02, -0.004, 0.01), (0.1, 0.05))
    @test iszero(p.vsigma[2]) && all(iszero, (p.v2rhosigma[2], p.v2rhosigma[5], p.v2sigma2[2], p.v2sigma2[4], p.v2sigma2[5]))
    # Symmetry: exchanging the spins exchanges the outputs.
    s = xc_derivatives(f, Val(2), (0.1, 0.3), (0.01, 0.005, 0.02), (0.05, 0.1))
    @test s.e ≈ p.e rtol = 1.0e-13
    @test s.vrho[1] ≈ p.vrho[2] rtol = 1.0e-13
    @test s.vtau[2] ≈ p.vtau[1] rtol = 1.0e-13
    # The restricted point equals the unpolarized polarized point.
    u = xc_derivatives(f, Val(2), 0.4, 0.08, 0.3)
    v = xc_derivatives(f, Val(2), (0.2, 0.2), (0.02, 0.02, 0.02), (0.15, 0.15))
    @test u.e ≈ v.e rtol = 1.0e-13
    @test u.vrho ≈ v.vrho[1] rtol = 1.0e-13
    @test u.vtau ≈ v.vtau[1] rtol = 1.0e-13
end

# The array layer gives the outputs of the point evaluations bit for bit, Float64 and Float32,
# restricted and polarized.
@testitem "wb97m_v array layer agrees with the points" begin
    for T in (Float64, Float32)
        f = wb97m_v(T)
        ρ = T.([1.0e-3, 0.5, 2.0, 1.0e-16, 30.0])
        σ = T.([1.0e-4, 0.3, 1.0, 0.0, 1.0e3])
        τ = T.([1.0e-2, 0.6, 2.0, 1.0e-3, 100.0])
        out = xc_outputs(f, Val(2), ρ, σ, τ)
        xc_evaluate!(out, f, Val(2), ρ, σ, τ)
        for i in eachindex(ρ)
            r = xc_derivatives(f, Val(2), ρ[i], σ[i], τ[i])
            @test out.e[i] == r.e && out.vrho[i] == r.vrho && out.vtau[i] == r.vtau && out.v2tau2[i] == r.v2tau2
        end
        ρp = T[0.3 1.0 1.0e-3; 0.1 1.0e-3 1.0e-3]
        σp = T[0.02 0.5 1.0e-6; 0.005 1.0e-4 0.0; 0.01 1.0e-6 1.0e-6]
        τp = T[0.1 1.0 1.0e-3; 0.05 0.002 1.0e-3]
        o = xc_outputs(f, Val(2), ρp, σp, τp)
        xc_evaluate!(o, f, Val(2), ρp, σp, τp)
        for i in axes(ρp, 2)
            r = xc_derivatives(f, Val(2), (ρp[1, i], ρp[2, i]), (σp[1, i], σp[2, i], σp[3, i]), (τp[1, i], τp[2, i]))
            @test o.e[i] == r.e && o.vrho[:, i] == collect(r.vrho) && o.v2rhotau[:, i] == collect(r.v2rhotau)
        end
    end
end

# Extremes of τ/τ^unif (1e-12 to 1e12, where w → ±1) and of the density (the attenuation at large and
# small a), orders 0 to 4, Float64 against the package's own functional in BigFloat; restricted and
# polarized (both channels at the same τ_σ/τ_σ^unif ratio up to a factor 2).
@testitem "wb97m_v at extreme tau and density" setup = [WB97Reference, WB97MVReference] begin
    using .WB97Reference: worst
    f, fb = wb97m_v(), wb97m_v(BigFloat)
    w = Ref(0.0)
    for K in 0:4
        rs = K <= 2 ? (1.0e-12, 1.0e-10, 1.0e-8, 1.0e-4, 1.0e4, 1.0e8, 1.0e12) : (1.0e-10, 1.0e-6, 1.0e6, 1.0e10)
        for r in rs, n in (1.0e-8, 1.0e-6, 0.1, 10.0, 100.0)
            τ = r * 0.3 * (3 * π^2)^(2 / 3) * n^(5 / 3)
            σ = min(0.3 * n^(8 / 3), 4 * n * τ)
            w[] = max(w[], worst(xc_derivatives(f, Val(K), n, σ, τ), xc_derivatives(fb, Val(K), big(n), big(σ), big(τ))))
        end
        for r in rs
            ρ = (0.05, 0.05)
            τu = 0.3 * (6 * π^2)^(2 / 3) * 0.05^(5 / 3)
            τ = (r * τu, 0.5 * r * τu)
            σ = (min(0.3 * 0.05^(8 / 3), 4 * 0.05 * τ[1]), 0.0, min(0.3 * 0.05^(8 / 3), 4 * 0.05 * τ[2]))
            w[] = max(w[], worst(xc_derivatives(f, Val(K), ρ, σ, τ), xc_derivatives(fb, Val(K), map(big, ρ), map(big, σ), map(big, τ))))
        end
    end
    @test w[] <= 1.0e-6
end
