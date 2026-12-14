# M06-L correlation (`m06l_c`, specs `docs/superpowers/specs/2026-12-05-purexc-m06.md` and
# `mgga/mgga_c_m06_l.md`): the reference rows of section 9, the correlation rule of section 7, the
# forms (A1)–(A3) and every entry against its own exact value.

@testitem "m06l_c reference rows" setup = [M06Reference] begin
    using .M06Reference: RESTRICTED_ROWS, POLARIZED_ROWS, relmax, literal_ok
    f = m06l_c()
    # (a) 1e-6: orders 0 and 1 against Libxc; every entry to order 2 against the literal formula.
    for (x, lx) in RESTRICTED_ROWS
        r = xc_derivatives(f, Val(1), x...)
        @test relmax((r.e / x[1], r.vrho, r.vsigma, r.vtau), lx) <= 1.0e-6
        @test literal_ok(f, x)
    end
    for (x, lx) in POLARIZED_ROWS
        r = xc_derivatives(f, Val(1), x...)
        @test relmax((r.e / sum(x[1]), r.vrho, r.vsigma, r.vtau), lx) <= 1.0e-6
        @test literal_ok(f, x)
    end
end

@testitem "m06l_c per entry at orders 0 to 3" setup = [M06Reference, PerEntry] begin
    @test M06Reference.check_entries(PerEntry, 0:3)
end

@testitem "m06l_c per entry at order 4" tags = [:sweep] setup = [M06Reference, PerEntry] begin
    @test M06Reference.check_entries(PerEntry, 4:4)
end

# The limits of section 5: the uniform gas is PW92 (`lda_c_pw_mod`) within (b) 64 eps, the rounding
# of the M06 terms that sum to c₀ + d₀ = 1; at τ = τ^W both D_σ vanish (`iszero`) and e is the
# opposite-spin term alone, against the literal formula, (a) 1e-6.
@testitem "m06l_c limits" setup = [M06Reference] begin
    using .M06Reference: tauls_total, literal_restricted
    f = m06l_c()
    r = xc_derivatives(f, Val(0), 0.3, 0.0, tauls_total(0.3))
    @test isapprox(r.e / 0.3, -0.06154020972138537; rtol = 1.0e-6)
    @test abs(r.e - xc_derivatives(lda_c_pw_mod(), Val(0), 0.3).e) <= 64 * eps() * abs(r.e)
    r = xc_derivatives(f, Val(0), 1.0, 0.5, 0.0625)
    @test isapprox(r.e, -0.027181637167995036; rtol = 1.0e-6)
    @test isapprox(r.e, Float64(setprecision(() -> literal_restricted(big(1.0), big(0.5), big(0.0625)), BigFloat, 512)); rtol = 1.0e-6)
    @test iszero(PureXC._m06_D(0.5, 0.5 / 4, 0.0625 / 2))
    @test iszero(PureXC._m06_D(1.0e150, (8 * 1.0e150) * 1.0e157, 1.0e157))
end

# The correlation rule of section 7, (a) 1e-6 against the values of `mgga_c_m06_l.md` (Libxc where it
# follows the rule, else the rule in BigFloat); identical outputs `==`.
@testitem "m06l_c rules 1 to 5" setup = [M06Reference] begin
    using .M06Reference: tauls_total, flatvalues, literal_ok
    f = m06l_c()
    zk(x...) = (r = xc_derivatives(f, Val(0), x...); r.e / sum(first(x)))
    # Rules 1 and 5 restricted: zero below n_thr; both channels screened up to n = 2n_thr.
    @test all(iszero, flatvalues(xc_derivatives(f, Val(2), 0.999e-12, 0.0, tauls_total(0.999e-12))))
    for (n, v) in ((1.0e-12, -6.469400669392485e-5), (2.0e-12, -8.353144300499209e-5), (2.001e-12, -8.551230955711292e-5))
        @test isapprox(zk(n, 0.0, tauls_total(n)), v; rtol = 1.0e-6)
        @test literal_ok(f, (n, 0.0, tauls_total(n)))
    end
    # Rules 1, 2 and 5 polarized.
    @test all(iszero, flatvalues(xc_derivatives(f, Val(2), (4.0e-13, 5.0e-13), (0.0, 0.0, 0.0), (0.0, 0.0))))
    @test isapprox(zk((5.0e-13, 5.0e-13), (0.0, 0.0, 0.0), (0.0, 0.0)), -6.654280305579215e-5; rtol = 1.0e-6)
    # A screened β channel: its e_σσ^UEG is absent from its own term and from e_αβ^UEG; against the
    # literal rule (Libxc carries the cancellation of (C8) there); and the step at n_thr.
    x = ((0.01, 1.0e-12), (1.0e-3, 0.0, 0.0), (0.05, 0.0))
    @test isapprox(zk(x...), 0.08505772110876361; rtol = 1.0e-6)
    @test literal_ok(f, x)
    xs = ((0.01, 1.0000001e-12), (1.0e-3, 0.0, 0.0), (0.05, 0.0))
    @test literal_ok(f, xs)
    @test abs(xc_derivatives(f, Val(2), xs...).v2tau2[3] / xc_derivatives(f, Val(2), x...).v2tau2[3] - 1) > 0.01
    # The same point with the α channel screened mirrors it; its e_αα^UEG add-back under (A3) moves
    # v2rho2[1] by about 2%.
    ra = xc_derivatives(f, Val(2), ((1.0e-12, 0.01), (0.0, 0.0, 1.0e-3), (0.0, 0.05))...)
    rb = xc_derivatives(f, Val(2), x...)
    @test isapprox(ra.e, rb.e; rtol = 1.0e-6)
    @test isapprox(ra.vrho[1], rb.vrho[2]; rtol = 1.0e-6)
    @test isapprox(ra.v2rho2[1], rb.v2rho2[3]; rtol = 1.0e-6)
    # Rule 3: σ raised to σ_thr² and τ to τ_thr.
    r3(σ) = xc_derivatives(f, Val(2), 3.0e-12, σ, tauls_total(3.0e-12))
    @test r3(0.0) == r3(1.0000000000000021e-16^2)
    @test r3(1.5 * 1.0000000000000021e-16^2) != r3(0.0)
    @test isapprox(r3(0.0).e / 3.0e-12, -9.653229142264194e-5; rtol = 1.0e-6)
    r4(τ) = xc_derivatives(f, Val(2), 1.0e-11, 0.0, τ)
    @test r4(0.0) == r4(1.0e-20)
    @test r4(1.5e-20) != r4(0.0)
    @test isapprox(r4(0.0).e / 1.0e-11, 2.2455544137823972e-5; rtol = 1.0e-6)
    @test isapprox(r4(0.0).vtau, -525.2355071215898; rtol = 1.0e-6)
    # Rule 4: σ lowered to 8nτ; the outputs are those at the capped σ bit for bit, vsigma the partial
    # there. 8·0.1·0.05 rounds to 0.04000000000000001.
    r = xc_derivatives(f, Val(2), 0.1, 0.1, 0.05)
    @test r == xc_derivatives(f, Val(2), 0.1, (8 * 0.1) * 0.05, 0.05)
    @test isapprox(r.e / 0.1, -0.028044696954813708; rtol = 1.0e-6)
    @test isapprox(r.vsigma, 0.018011269574054724; rtol = 1.0e-6)
    for K in 1:3
        @test xc_derivatives(f, Val(K), (0.3, 0.1), (0.5, 0.0, 0.5), (0.005, 0.02)) ==
            xc_derivatives(f, Val(K), (0.3, 0.1), ((8 * 0.3) * 0.005, 0.0, (8 * 0.1) * 0.02), (0.005, 0.02))
    end
end

# F_σ (C7) on the g_σσ term alone, against the literal formula, (a) 1e-6; with F_σ ≡ 1 the energy
# differs by at least 1e-2 relative. Above the cut the factor is the constant 1 with every derivative
# 0, and the coefficients stay finite on both sides.
@testitem "m06l_c small-τ factor" setup = [M06Reference] begin
    using .M06Reference: literal_ok, literal_energy
    using PureXC.PureTaylor: variable
    f = m06l_c()
    for τb in (1.0e-10, 5.0e-11, 1.0e-12)
        x = ((0.3, 1.0), (0.02, 0.0, 0.0), (0.5, τb))
        @test literal_ok(f, x)
        e1 = setprecision(() -> literal_energy(big(0.3), big(1.0), big(0.02), big(0.0), big(0.5), big(τb); F = false), BigFloat, 512)
        @test abs(xc_derivatives(f, Val(0), x...).e / e1 - 1) >= 1.0e-2
    end
    for (T, X) in ((Float64, 200.0), (Float32, 85.0f0))
        cD = T(1.0e-10)
        tc = sqrt(X) * cD / 2
        for (t, above) in ((nextfloat(tc, 4), true), (prevfloat(tc, 4), false))
            F = PureXC._m06_F(variable(Val(1), Val(4), Val(1), t, one(T)), cD, X)
            @test all(isfinite, F.c)
            @test above ? (isone(F.c[1]) && all(iszero, F.c[2:end])) : !iszero(F.c[2])
        end
    end
end

# (A3): e_αβ^UEG without the cancellation of (C8) near full polarization, every entry at orders 0–2
# within 1e-6 of the literal formula in BigFloat (Libxc's error there is up to 2.3e-3); e_αβ^UEG is
# symmetric in its channels (`==`) and zero with one channel empty; on either side of the share at
# which the array layer switches form, the point and array outputs agree bit for bit.
@testitem "m06l_c uniform gas near full polarization" setup = [M06Reference] begin
    using .M06Reference: literal_ok, tauls
    f = m06l_c()
    for (na, nb) in ((0.01, 1.0e-6), (1.0, 1.0e-8), (100.0, 1.0e-11), (1000.0, 1.0e-12))
        @test literal_ok(f, ((na, nb), (0.3 * na^(8 / 3), 0.0, 0.3 * nb^(8 / 3)), (2 * tauls(na), 2 * tauls(nb))))
    end
    pw = lda_c_pw_mod()
    for (a, b) in ((0.3, 0.1), (1.0, 1.0e-8), (1000.0, 1.0e-12))
        @test PureXC._ueg_opposite(pw, a, b, eps()) == PureXC._ueg_opposite(pw, b, a, eps())
    end
    @test iszero(PureXC._ueg_opposite(pw, 1.0, 0.0, eps()))
    @test PureXC._m06_c_a3(1.0, 0.0078) && !PureXC._m06_c_a3(1.0, 0.0079)
    for nb in (0.0078, 0.0079)
        ρ, σ, τ = hcat([1.0, nb]), hcat([0.3, 0.0, 0.3 * nb^(8 / 3)]), hcat([2 * tauls(1.0), 2 * tauls(nb)])
        out = xc_outputs(f, Val(2), ρ, σ, τ)
        xc_evaluate!(out, f, Val(2), ρ, σ, τ)
        r = xc_derivatives(f, Val(2), Tuple(ρ), Tuple(σ), Tuple(τ))
        @test all(k -> vec(out[k]) == [r[k]...], keys(r))
    end
end

# Rule 6: u_b^(4/3) replaced by ε_ζ^(4/3) where u_b < ε_ζ, nothing else. Float64 at n > 2n_thr/ε_ζ,
# every entry within 1e-6 of the literal rule; Float32 (ε_ζ = eps(Float32), acting for
# n > 1.6777e-5) on both sides, the energy within its Float32 bound of the literal rule under the
# Float32 thresholds and parameters.
@testitem "m06l_c rule 6" setup = [M06Reference, PerEntry] begin
    using .M06Reference: literal_ok, literal_energy, tauls, THR32, f32param, M06L_PARAMS
    f = m06l_c()
    @test literal_ok(f, ((2.0e4, 2.0e-12), (1.0e3, 0.0, 0.0), (3.0e4, tauls(2.0e-12))))
    g = m06l_c(Float32)
    for na in (5.0f-5, 1.0f-5)
        x = ((na, 1.0f-12), (1.0f-6 * na^(8.0f0 / 3), 0.0f0, 0.0f0), (2 * Float32(tauls(na)), 0.0f0))
        @test (2 * 1.0f-12 / (na + 1.0f-12) < eps(Float32)) == (na > 1.6777f-5)
        @test PerEntry.entries_ok(g, Val(2), x...)
        w = setprecision(BigFloat, 512) do
            literal_energy(map(big, (x[1]..., x[2][1], x[2][3], x[3]...))...; thr = THR32, prm = f32param(M06L_PARAMS))
        end
        b = PerEntry.float32_bound(g, Val(0), x...)
        @test abs(big(xc_derivatives(g, Val(0), x...).e) - w) <= b.e * eps(Float32) * abs(w)
    end
end

# Spec section 7, "Float32": the thresholds of a Float32 m06l_c and the cap above the σ floor; at
# the floors every entry within its bound, and an entry non-finite only where its exact value (the
# BigFloat evaluation under the Float32 thresholds and parameters) exceeds floatmax(Float32), with
# its sign. At n = 1e-12 the exact v2sigma2 is about −4.3e45.
@testitem "m06l_c in Float32" setup = [M06Reference, PerEntry] begin
    g = m06l_c(Float32)
    t = g.thresholds
    @test (t.density, t.sigma_floor, t.zeta, g.tau_threshold) == (1.0f-12, 1.0f-16^2, eps(Float32), 1.0f-20)
    @test 8 * t.density * g.tau_threshold > t.sigma_floor
    for x in ((1.0f0, 0.0f0, 0.0f0), (1.0f-12, 0.0f0, 0.0f0), (0.3f0, 0.02f0, 0.5f0))
        got = M06Reference.flatvalues(xc_derivatives(g, Val(2), x...))
        want = setprecision(BigFloat, 512) do
            M06Reference.flatvalues(xc_derivatives(PerEntry.with_thresholds(g, g), Val(2), big.(x)...))
        end
        @test all(((a, w),) -> isfinite(a) || (abs(w) > floatmax(Float32) && sign(a) == sign(w)), zip(got, want))
        @test PerEntry.entries_ok(g, Val(2), x...)
    end
end

@testitem "m06l_c constructor, types and errors" begin
    f = m06l_c()
    @test f isa PureXC.M06Correlation{Float64}
    @test family(f) === :mgga && kind(f) === :correlation
    @test (f.thresholds.density, f.thresholds.sigma_floor, f.thresholds.zeta, f.tau_threshold) == (1.0e-12, 1.0000000000000021e-16^2, 2.220446049250313e-16, 1.0e-20)
    @test typeof(xc_derivatives(m06l_c(Float32), Val(2), 0.3f0, 0.02f0, 0.5f0).v2tau2) === Float32
    @test typeof(xc_derivatives(f, Val(2), (0.3, 0.1), (0.02, 0.005, 0.01), (0.1, 0.05)).v2tau2) === NTuple{3, Float64}
    @test typeof(xc_derivatives(m06l_c(BigFloat), Val(1), big(0.3), big(0.02), big(0.5)).vtau) === BigFloat
    p = PureXC._m06_c_parameters(f)
    M(q...) = PureXC.M06Correlation{Float64}(q..., f.thresholds, f.tau_threshold)
    @test_throws "xc: M06 correlation needs a number type that is not a Taylor" PureXC.M06Correlation{PureXC.Taylor{1, 1, 1, Float64, 2}}(p..., f.thresholds, f.tau_threshold)
    @test_throws "xc: M06 correlation parameters must be finite" M(p[1:4]..., NaN, p[6:end]...)
    @test_throws "xc: M06 correlation needs γss > 0, got γss = 0.0" M(p[1:4]..., 0.0, p[6:end]...)
    @test_throws "xc: M06 correlation needs γab > 0, got γab = -1.0" M(p[1:5]..., -1.0, p[7:end]...)
    @test_throws "xc: M06 correlation needs αss ≥ 0, got αss = -1.0" M(p[1:6]..., -1.0, p[8:end]...)
    @test_throws "xc: M06 correlation needs αab ≥ 0, got αab = -1.0" M(p[1:7]..., -1.0, p[9])
    @test_throws "xc: M06 correlation needs cD > 0, got cD = 0.0" M(p[1:8]..., 0.0)
    @test_throws "xc: a meta-GGA takes (ρ, σ, τ)" xc_derivatives(f, Val(1), 0.3, 0.02)
    n = PureXC._mgga_density_max(f, Float64, Val(2))
    @test_throws "xc: M06 correlation: total density n = " xc_derivatives(f, Val(2), 2 * n, 0.0, 1.0)
end

# A Float32 call above `_float32_max_order` uses the default constants rounded once to Float64.
@testitem "m06l_c widens to its default" begin
    g = PureXC._widened(m06l_c(Float32), Float64)
    @test PureXC._m06_c_parameters(g) === PureXC._m06_c_parameters(m06l_c())
    @test g.thresholds == PureXC._thresholds_in(Float64, m06l_c(Float32).thresholds)
end

# F_σ in the array layer: points whose t̃_σ spans the cut of q = (2t̃/c_D)² (X = 200 in Float64, 85
# in Float32) share the vector lanes of one loop; every output is finite in both number types.
@testitem "m06l_c small-τ factor across lanes" begin
    for T in (Float64, Float32), polarized in (false, true)
        f = m06l_c(T)
        n = T(0.3)
        t = T.(range(0.0, 2.0e-9; length = 64))          # τ_σ / n_σ^(5/3), across the cut near 7e-10
        τσ = t .* (n / 2)^(T(5) / 3)
        ρ = polarized ? repeat([n / 2, n / 2], 1, 64) : fill(n, 64)
        σ = polarized ? repeat(T[0.0, 0.0, 0.0], 1, 64) : zeros(T, 64)
        τ = polarized ? vcat(τσ', τσ') : 2 .* τσ
        out = xc_outputs(f, Val(1), ρ, σ, τ)
        xc_evaluate!(out, f, Val(1), ρ, σ, τ)
        @test all(o -> all(isfinite, o), out)
    end
end

# m06l_c in an XC: the composite's outputs are the weight times the component's.
@testitem "m06l_c in an XC" begin
    f = m06l_c()
    xc = XC(((0.5, f),))
    for x in ((0.3, 0.02, 0.5), ((0.2, 0.1), (0.01, 0.002, 0.005), (0.25, 0.15)))
        a, b = xc_derivatives(xc, Val(2), x...), xc_derivatives(f, Val(2), x...)
        @test all(k -> all(isapprox.(a[k], 0.5 .* b[k]; rtol = 4 * eps())), keys(b))
    end
end

# D_σ where 8nτ overflows (n ≈ 3.4e114, σ ≈ 9.8e306, τ ≈ 6000τ^W; there D_σ formed from 8nτ rounds
# to 1, off by 1.7e-4) and where 8nτ = σ is near floatmax (τ = τ^W, σ = 1.16e308; there the Taylor
# quotient overflows): every entry within 1e-6 of its exact value.
@testitem "m06l_c D where 8nτ overflows" setup = [PerEntry] begin
    f = m06l_c()
    for x in (
            (3.3737967805662775e114, 9.802219949713975e306, 2.179411125807359e195),
            ((2.530347585424708e114, 8.434491951415694e113), (7.22505475613128e306, 0.0, 3.8593822657325315e305), (2.1418773571510348e195, 3.4323574422247196e194)),
            ((2.530347585424708e114, 8.434491951415694e113), (1.1560087609810047e308, 0.0, 6.17501162517205e306), (5.710721165541836e192, 9.151427941275705e191)),
        )
        @test PerEntry.with_exact_cache(() -> PerEntry.entries_ok(f, Val(2), x...))
    end
    @test isinf((8 * (3.3737967805662775e114 / 2)) * (2.179411125807359e195 / 2))
end

# The domain of `m06l_c` and `m062x_c` (the s²_max of both is `_m06_c_s2_max`): n_max of the meta-GGA family and s²_max per channel above n_thr,
# of σ after rules 2–4 (a σ that the cap lowers is accepted); `_inputs_ok` agrees with
# `_check_inputs` at each point.
@testitem "m06l_c domain limits" begin
    sigma_at(n, s2) = setprecision(() -> s2 * 4 * cbrt(3 * big(π)^2)^2 * big(n)^(8 // 3), BigFloat, 256)
    channel_sigma(n, s2) = setprecision(() -> s2 * 4 * cbrt(6 * big(π)^2)^2 * big(n)^(8 // 3), BigFloat, 256)
    for T in (Float32, Float64), build in (m06l_c, m062x_c), K in 0:4
        f = build(T)
        n = PureXC._mgga_density_max(f, T, Val(K))
        @test PureXC._inputs_ok(f, Val(K), n, zero(T), one(T))
        @test !PureXC._inputs_ok(f, Val(K), nextfloat(n), zero(T), one(T))
        @test_throws "xc: M06 correlation: total density" xc_derivatives(f, Val(K), nextfloat(n), zero(T), one(T))
        @test_throws "xc: M06 correlation: total density" xc_derivatives(f, Val(K), (n, n), (zero(T), zero(T), zero(T)), (one(T), one(T)))
        m = big(PureXC._m06_c_s2_max(T, Val(K)))
        x = T(0.01)
        for (s2, inside) in ((m * (1 - big(2.0)^-10), true), (2 * m, false))
            σ = T(sigma_at(x, s2))
            isfinite(σ) || continue
            τ = 2 * σ / (8 * x)
            @test PureXC._inputs_ok(f, Val(K), x, σ, τ) == inside
            inside ? (@test isnothing(PureXC._check_inputs(f, Val(K), x, σ, τ))) :
                (@test_throws "xc: M06 correlation: reduced gradient s²" xc_derivatives(f, Val(K), x, σ, τ))
            # The cap lowers σ to 8nτ: with τ = τ^W/4 the capped s² is a quarter of the input's.
            inside || @test PureXC._inputs_ok(f, Val(K), x, σ, τ / 8)
            ρp, σp = (x / 2, x / 2), (T(channel_sigma(x / 2, s2)), zero(T), zero(T))
            isfinite(σp[1]) || continue
            τp = (2 * σp[1] / (8 * ρp[1]), one(T))
            @test PureXC._inputs_ok(f, Val(K), ρp, σp, τp) == inside
            inside || @test_throws "xc: M06 correlation: reduced gradient s²_α" xc_derivatives(f, Val(K), ρp, σp, τp)
            ρq, σq, τq = reverse(ρp), (zero(T), zero(T), σp[1]), reverse(τp)
            @test PureXC._inputs_ok(f, Val(K), ρq, σq, τq) == inside
            inside || @test_throws "xc: M06 correlation: reduced gradient s²_β" xc_derivatives(f, Val(K), ρq, σq, τq)
        end
        # A channel at or below n_thr is not limited.
        t = f.thresholds.density
        @test PureXC._inputs_ok(f, Val(K), 2t, floatmax(T), floatmax(T))
        @test PureXC._inputs_ok(f, Val(K), (t, one(T)), (floatmax(T), zero(T), one(T)), (floatmax(T), one(T)))
    end
end

# g_σσ at large x² (s² = 2^36, n = 1.28e-9, τ = 4.9e-4): every entry within 1e-6 of its exact value
# at order 2, where u formed as the quotient γy/(1 + γy) gives v2sigma2 off by 5.5e-6.
@testitem "m06l_c g at large x²" setup = [PerEntry] begin
    x = (1.2759119272232057e-9, 5.038203376233838e-12, 0.0004935884747153539)
    @test PerEntry.with_exact_cache(() -> PerEntry.entries_ok(m06l_c(), Val(2), x...))
end

# The σ²τ entries at large x² and τ ≫ τ_unif (s² = 2^32, n = 1.28e-9, τ = 4.3e15, both spins):
# every entry within 1e-6 of its exact value at order 3, where g_σσ·D_σ formed as a product cancels
# (v3sigma2tau off by 2.5e-6).
@testitem "m06l_c σ²τ entries at large x²" setup = [PerEntry] begin
    f = m06l_c()
    for x in (
            (1.2759119272232057e-9, 3.148877110146149e-13, 4.3095945850540355e15),
            ((9.569339454174042e-10, 3.189779818058014e-10), (2.3209854153291277e-13, 0.0, 1.2397926733141469e-14), (4.235374845491109e15, 6.787186167778175e14)),
        )
        @test PerEntry.with_exact_cache(() -> PerEntry.entries_ok(f, Val(3), x...))
    end
end

# The Float32 form of x² and t̃ (σ times n^(−4/3) twice), which an evaluation in pure Float32 takes,
# at a point near n_thr: within 4 eps of the Float64 form.
@testitem "m06l_c x² and t̃ in Float32" begin
    a = PureXC._m06_c_xt(1.0f-10, 3.0f-14, 2.0f-12)
    b = PureXC._m06_c_xt(Float64(1.0f-10), Float64(3.0f-14), Float64(2.0f-12))
    @test a isa NTuple{2, Float32}
    @test all(abs.(a .- b) .<= 4 * eps(Float32) .* abs.(b))
end
