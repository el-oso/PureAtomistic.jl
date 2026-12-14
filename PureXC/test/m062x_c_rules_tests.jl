# M06-2X correlation (`m062x_c`, spec `mgga/mgga_c_m06_2x.md`): the reference rows of section 9 and
# the correlation rule of section 7 with the M06-2X constants, against the literal formula of
# `M06Reference` in BigFloat. The kernels, the forms (A1)–(A3) and the constructor checks are those
# of `m06l_c` (`m06l_c_rules_tests.jl`).

@testmodule M062XReference begin
    using PureXC
    using ..M06Reference: M06Reference, points
    # (c_σσ, c_αβ, d_σσ, d_αβ, γ_σσ, γ_αβ, α_σσ, α_αβ, c_D) of M06-2X, spec section 5.
    const PARAMS = (
        ("0.3097855", "-5.528642", "13.4742", "-32.13623", "28.46742"),
        ("0.8833596", "33.57972", "-70.43548", "49.78271", "-18.52891"),
        ("0.6902145", "0.09847204", "0.2214797", "-0.001968264", "-0.006775479", "0.0"),
        ("0.1166404", "-0.09120847", "-0.06726189", "6.72058e-5", "0.0008448011", "0.0"),
        "0.06", "0.0031", "0.00515088", "0.00304966", "1.0e-10",
    )
    prm() = M06Reference.bigparam(PARAMS)

    # Rows of `mgga_c_m06_2x.md` section 9: input and Libxc 7.0.0 zk, vrho, vsigma, vtau.
    const RESTRICTED_ROWS = (
        ((1.0e-6, 1.0e-14, 1.0e-8), (-0.006479377649087968, -0.020251740774468067, 1.0656048595615071e6, -0.9944079066055689)),
        ((0.01, 0.001, 0.05), (-0.00010009342621504491, -0.10217184490924293, 0.7221363117031271, -0.010866209779675225)),
        ((1.0, 0.5, 3.0), (-0.06696447476592987, -0.047560134808029196, 0.008407422664488056, -0.007675202908505135)),
        ((100.0, 1.0e4, 1.0e4), (-0.13431058810945473, -0.05305406823882543, 1.0150793588688219e-5, -0.0005729817199412103)),
        ((1.0, 0.0, 0.0), (-0.03550132769511688, -0.0393342702071436, -6.472573594635858e17, 647257.1344272355)),
    )
    const POLARIZED_ROWS = (
        (
            ((0.3, 0.1), (0.02, 0.005, 0.01), (0.5, 0.2)),
            (-0.04303254322513689, 0.027457277819254063, -0.17488838686482272, 0.037736829307358194, 0.0, 0.07093275308986527, -0.023061038015309537, 0.015512282167998043),
        ),
        (
            ((1.0, 0.001), (0.5, 1.0e-4, 1.0e-6), (1.5, 0.001)),
            (0.01710433844517475, 0.058191877554057615, 1.1393379536068093, 0.0025726842053111322, 0.0, -538.9324497479151, -0.016830815386409743, -0.124529687133804),
        ),
    )

    # The points of the per-entry items: those of `m06l_c` and the rows above.
    function all_points()
        pts = collect(Any, points())
        append!(pts, [first(r) for r in RESTRICTED_ROWS], [first(r) for r in POLARIZED_ROWS])
        return unique(pts)
    end

    # Every entry within 1e-6 of its exact value in Float64 and within its bound in Float32.
    function check_entries(PE, ks)
        ok = true
        for K in ks, T in (Float64, Float32), x in all_points()
            good = PE.with_exact_cache(() -> PE.entries_ok(m062x_c(T), Val(K), M06Reference.inT(x, T)...))
            good || println("m062x_c{", T, "} K = ", K, " at ", x)
            ok &= good
        end
        return ok
    end
end

# The kernels with the M06-2X constants, (a) 1e-13 against BigFloat of the formulas.
@testitem "m062x_c kernels with the M06-2X constants" begin
    f = m062x_c()
    rel(a, b) = abs(a - b) <= 1.0e-13 * abs(b)
    @test rel(PureXC._b97_g(f.cab, f.γab, 10.0), 1.8306900477626953)
    @test rel(PureXC._b97_g(f.css, f.γss, 10.0), -1.0003755283203124)
    @test rel(PureXC._vs98_h(f.αss, f.dss, 2.0, 3.0), 1.4465943391632525)
    @test rel(PureXC._vs98_h(f.αab, f.dab, 4.0, 6.0), -0.590898653495788)
end

@testitem "m062x_c reference rows" setup = [M06Reference, M062XReference] begin
    using .M06Reference: relmax, literal_ok
    using .M062XReference: RESTRICTED_ROWS, POLARIZED_ROWS, prm
    f = m062x_c()
    # (a) 1e-6: orders 0 and 1 against Libxc; every entry to order 2 against the literal formula.
    for (x, lx) in RESTRICTED_ROWS
        r = xc_derivatives(f, Val(1), x...)
        @test relmax((r.e / x[1], r.vrho, r.vsigma, r.vtau), lx) <= 1.0e-6
        @test literal_ok(f, x; prm = prm())
    end
    for (x, lx) in POLARIZED_ROWS
        r = xc_derivatives(f, Val(1), x...)
        @test relmax((r.e / sum(x[1]), r.vrho, r.vsigma, r.vtau), lx) <= 1.0e-6
        @test literal_ok(f, x; prm = prm())
    end
end

@testitem "m062x_c per entry at orders 0 to 3" setup = [M06Reference, M062XReference, PerEntry] begin
    @test M062XReference.check_entries(PerEntry, 0:3)
end

@testitem "m062x_c per entry at order 4" tags = [:sweep] setup = [M06Reference, M062XReference, PerEntry] begin
    @test M062XReference.check_entries(PerEntry, 4:4)
end

# The limits of section 7: the uniform gas is PW92 (`lda_c_pw_mod`) within (b) 64 eps; at τ = τ^W
# both D_σ vanish and e is the opposite-spin term alone, against the literal formula, (a) 1e-6.
@testitem "m062x_c limits" setup = [M06Reference, M062XReference] begin
    using .M06Reference: tauls_total, literal_restricted
    f = m062x_c()
    r = xc_derivatives(f, Val(0), 0.3, 0.0, tauls_total(0.3))
    @test isapprox(r.e / 0.3, -0.06154020972138537; rtol = 1.0e-6)
    @test abs(r.e - xc_derivatives(lda_c_pw_mod(), Val(0), 0.3).e) <= 64 * eps() * abs(r.e)
    r = xc_derivatives(f, Val(0), 1.0, 0.5, 0.0625)
    @test isapprox(r.e, -0.08460801038025487; rtol = 1.0e-6)
    @test isapprox(r.e, Float64(setprecision(() -> literal_restricted(big(1.0), big(0.5), big(0.0625); prm = M062XReference.prm()), BigFloat, 512)); rtol = 1.0e-6)
end

# The correlation rule of section 7, (a) 1e-6 against the values of `mgga_c_m06_2x.md` (Libxc where it
# follows the rule, else the rule in BigFloat); identical outputs `==`. The floor point of the τ rule
# pins F_σ: without it zk = −0.02490294159831488.
@testitem "m062x_c rules 1 to 5" setup = [M06Reference, M062XReference] begin
    using .M06Reference: tauls, tauls_total, flatvalues, literal_ok
    prm = M062XReference.prm()
    f = m062x_c()
    zk(x...) = (r = xc_derivatives(f, Val(0), x...); r.e / sum(first(x)))
    # Rules 1 and 5 restricted: zero below n_thr; both channels screened up to n = 2n_thr, where the
    # same-spin terms switch on and vsigma changes sign.
    @test all(iszero, flatvalues(xc_derivatives(f, Val(2), 0.999e-12, 0.0, tauls_total(0.999e-12))))
    for (n, v) in ((1.0e-12, -6.944808949311087e-5), (2.0e-12, -8.454230495917336e-5), (2.001e-12, -8.11908333173369e-5))
        @test isapprox(zk(n, 0.0, tauls_total(n)), v; rtol = 1.0e-6)
        @test literal_ok(f, (n, 0.0, tauls_total(n)); prm)
    end
    @test xc_derivatives(f, Val(1), 2.0e-12, 0.0, tauls_total(2.0e-12)).vsigma < 0 < xc_derivatives(f, Val(1), 2.001e-12, 0.0, tauls_total(2.001e-12)).vsigma
    # Rules 1, 2 and 5 polarized.
    z0 = ((0.0, 0.0, 0.0), (0.0, 0.0))
    @test all(iszero, flatvalues(xc_derivatives(f, Val(2), (6.0e-13, 3.0e-13), z0...)))
    # Both channels raised to n_thr: zk is that of (n_thr, n_thr), whatever the caller's densities, to
    # the rounding of e·n/n' (b) 4 eps; the point (n_thr, n_thr) itself against the literal formula.
    zr = (0.0, 0.0, 0.0), (2 * tauls(1.0e-12), 2 * tauls(1.0e-12))
    z = zk((1.0e-12, 1.0e-12), zr...)
    @test z > 0
    @test all(n -> isapprox(zk(n, zr...), z; rtol = 4 * eps()), ((6.0e-13, 4.0e-13), (7.0e-13, 4.0e-13)))
    @test literal_ok(f, ((1.0e-12, 1.0e-12), zr...); prm)
    # A screened β channel against the literal rule (Libxc carries the cancellation of (C8) there),
    # and the step at n_thr.
    x = ((0.01, 1.0e-12), (1.0e-3, 0.0, 0.0), (0.05, 0.0))
    @test literal_ok(f, x; prm)
    xs = ((0.01, 1.0000001e-12), (1.0e-3, 0.0, 0.0), (0.05, 0.0))
    @test literal_ok(f, xs; prm)
    @test abs(xc_derivatives(f, Val(2), xs...).v2tau2[3] / xc_derivatives(f, Val(2), x...).v2tau2[3] - 1) > 0.01
    # Rule 3: σ raised to σ_thr² and τ to τ_thr.
    r3(σ) = xc_derivatives(f, Val(2), 3.0e-12, σ, 1.0e-19)
    @test r3(0.0) == r3(1.0000000000000021e-16^2)
    @test r3(1.5 * 1.0000000000000021e-16^2) != r3(0.0)
    @test isapprox(r3(0.0).e / 3.0e-12, -6.578365163005915e-5; rtol = 1.0e-6)
    @test isapprox(r3(0.0).vsigma, 2.731305627079126e14; rtol = 1.0e-6)
    @test isapprox(r3(1.5 * 1.0000000000000021e-16^2).e / 3.0e-12, -6.533540430450673e-5; rtol = 1.0e-6)
    r4(τ) = xc_derivatives(f, Val(2), 0.01, 0.0, τ)
    @test r4(0.0) == r4(1.0e-20) == r4(5.0e-21)
    @test r4(1.5e-20) != r4(0.0)
    @test isapprox(r4(0.0).e / 0.01, -0.019273458807735937; rtol = 1.0e-6)
    @test isapprox(r4(0.0).vtau, 335127.74053986894; rtol = 1.0e-6)
    # Rule 4: σ lowered to 8nτ; the outputs are those at the capped σ bit for bit, vsigma the partial
    # there.
    τ = (0.02 / (8 * 0.3)) / 2
    r = xc_derivatives(f, Val(2), 0.3, 0.02, τ)
    @test r == xc_derivatives(f, Val(2), 0.3, (8 * 0.3) * τ, τ)
    @test isapprox(r.e / 0.3, -0.07446164765688164; rtol = 1.0e-6)
    @test isapprox(r.vsigma, -1.0589326054012353; rtol = 1.0e-6)
    for K in 1:3
        @test xc_derivatives(f, Val(K), (0.3, 0.1), (0.5, 0.0, 0.5), (0.005, 0.02)) ==
            xc_derivatives(f, Val(K), (0.3, 0.1), ((8 * 0.3) * 0.005, 0.0, (8 * 0.1) * 0.02), (0.005, 0.02))
    end
end

# F_σ (C7) on the g_σσ term alone, against the literal formula, (a) 1e-6; with F_σ ≡ 1 the energy
# differs by at least 1e-2 relative.
@testitem "m062x_c small-τ factor" setup = [M06Reference, M062XReference] begin
    using .M06Reference: literal_ok, literal_energy
    prm = M062XReference.prm()
    f = m062x_c()
    for τb in (1.0e-10, 5.0e-11, 1.0e-12)
        x = ((0.3, 1.0), (0.02, 0.0, 0.0), (0.5, τb))
        @test literal_ok(f, x; prm)
        # F_σ = 0.98 at τ_β = 1e-10, where the energy moves by 7e-3; at the other points (F_σ ≤ 0.63)
        # by at least 1e-2.
        τb == 1.0e-10 && continue
        e1 = setprecision(() -> literal_energy(big(0.3), big(1.0), big(0.02), big(0.0), big(0.5), big(τb); F = false, prm), BigFloat, 512)
        @test abs(xc_derivatives(f, Val(0), x...).e / e1 - 1) >= 1.0e-2
    end
end

# (A3) and rule 6 with the M06-2X constants: every entry at orders 0–2 within 1e-6 of the literal
# formula near full polarization (Libxc: up to 1.7e-5 at (100, 1e-9), 9e-5 at (0.3, 1e-13)); rule 6
# in Float64 at n > 2n_thr/ε_ζ.
@testitem "m062x_c uniform gas near full polarization and rule 6" setup = [M06Reference, M062XReference] begin
    using .M06Reference: literal_ok, tauls
    prm = M062XReference.prm()
    f = m062x_c()
    for (na, nb) in ((100.0, 1.0e-9), (0.3, 1.0e-13), (1.0, 1.0e-8), (1000.0, 1.0e-12))
        @test literal_ok(f, ((na, nb), (0.3 * na^(8 / 3), 0.0, 0.3 * nb^(8 / 3)), (2 * tauls(na), 2 * tauls(nb))); prm)
    end
    @test literal_ok(f, ((2.0e4, 2.0e-12), (1.0e3, 0.0, 0.0), (3.0e4, tauls(2.0e-12))); prm)
end

# Rule 6 in Float32 (ε_ζ = eps(Float32), acting for n > 1.6777e-5) on both sides, and the floors of
# the Float32 thresholds: the energy within its Float32 bound of the literal rule under the Float32
# thresholds and parameters; every entry within its bound.
@testitem "m062x_c in Float32" setup = [M06Reference, M062XReference, PerEntry] begin
    using .M06Reference: literal_energy, tauls, THR32, f32param
    g = m062x_c(Float32)
    t = g.thresholds
    @test (t.density, t.sigma_floor, t.zeta, g.tau_threshold) == (1.0f-12, 1.0f-16^2, eps(Float32), 1.0f-20)
    for na in (5.0f-5, 1.0f-5)
        x = ((na, 1.0f-12), (1.0f-6 * na^(8.0f0 / 3), 0.0f0, 0.0f0), (2 * Float32(tauls(na)), 0.0f0))
        @test PerEntry.entries_ok(g, Val(2), x...)
        w = setprecision(BigFloat, 512) do
            literal_energy(map(big, (x[1]..., x[2][1], x[2][3], x[3]...))...; thr = THR32, prm = f32param(M062XReference.PARAMS))
        end
        b = PerEntry.float32_bound(g, Val(0), x...)
        @test abs(big(xc_derivatives(g, Val(0), x...).e) - w) <= b.e * eps(Float32) * abs(w)
    end
    for x in ((1.0f0, 0.0f0, 0.0f0), (1.0f-12, 0.0f0, 0.0f0), (0.3f0, 0.02f0, 0.5f0))
        got = M06Reference.flatvalues(xc_derivatives(g, Val(2), x...))
        want = setprecision(BigFloat, 512) do
            M06Reference.flatvalues(xc_derivatives(PerEntry.with_thresholds(g, g), Val(2), big.(x)...))
        end
        @test all(((a, w),) -> isfinite(a) || (abs(w) > floatmax(Float32) && sign(a) == sign(w)), zip(got, want))
        @test PerEntry.entries_ok(g, Val(2), x...)
    end
end

@testitem "m062x_c constructor and widening" begin
    f = m062x_c()
    @test f isa PureXC.M06Correlation{Float64}
    @test family(f) === :mgga && kind(f) === :correlation
    @test (f.thresholds.density, f.thresholds.sigma_floor, f.thresholds.zeta, f.tau_threshold) == (1.0e-12, 1.0000000000000021e-16^2, 2.220446049250313e-16, 1.0e-20)
    @test (f.γss, f.γab, f.αss, f.αab, f.cD) == (0.06, 0.0031, 0.00515088, 0.00304966, 1.0e-10)
    @test (f.css, f.cab, f.dss, f.dab) == PureXC._m062x_c_params(Float64)[1:4]
    @test PureXC._m06_c_parameters(f) != PureXC._m06_c_parameters(m06l_c())
    @test typeof(xc_derivatives(m062x_c(Float32), Val(2), 0.3f0, 0.02f0, 0.5f0).v2tau2) === Float32
    @test typeof(xc_derivatives(m062x_c(BigFloat), Val(1), big(0.3), big(0.02), big(0.5)).vtau) === BigFloat
    # A Float32 call above `_float32_max_order` evaluates in Float64 with the Float32 constants widened
    # (the defaults rounded once to Float32): only `m06l_c`'s own constants are replaced by Float64 ones.
    g = PureXC._widened(m062x_c(Float32), Float64)
    @test PureXC._m06_c_parameters(g) == PureXC._m06_c_parameters(PureXC._with_number_type(m062x_c(Float32), Float64))
    @test g.css == Float64.(m062x_c(Float32).css) && g.css != f.css
    @test g.thresholds == PureXC._thresholds_in(Float64, m062x_c(Float32).thresholds)
end
