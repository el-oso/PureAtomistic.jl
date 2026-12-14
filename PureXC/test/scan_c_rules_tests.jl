# SCAN correlation (`scan_c`, spec `mgga/mgga_c_scan.md`): the reference rows of section 9, the
# rules of section 7, the forms of section 4 and every entry against its own exact value.

@testmodule SCANCReference begin
    using PureXC

    tauw(n, σ) = σ / (8 * n)
    # τ_unif of the total density n, and of one channel n_σ (τ_unif,σ = (3/10)(6π²)^(2/3)n_σ^(5/3)).
    tauu(n) = 3 * cbrt(3 * π^2)^2 / 10 * n^(5 / 3)
    tauu_channel(n) = 3 * cbrt(6 * π^2)^2 / 10 * n^(5 / 3)

    # The fields of a result as one flat vector, in field order.
    flatvalues(r) = collect(Float64, Iterators.flatten(map(v -> v isa Tuple ? v : (v,), values(r))))
    relmax(a, b) = maximum((x == y ? 0.0 : abs(x - y) / abs(y)) for (x, y) in zip(Iterators.flatten(a), Iterators.flatten(b)))

    # Restricted rows of section 9: input, Libxc 7.0.0 zk, vrho, vsigma, vtau, and the second-order
    # values of (E1)–(E5) with rules 2–9 in 1024-bit BigFloat.
    const RESTRICTED_ROWS = (
        (
            (1.0e-6, 1.0e-14, 1.0e-8),
            (-0.004337211875709813, -0.00751284980204672, 80974.47485674192, -0.004628267719544241),
            (-3800.2652864912934, 7.920047763631862e10, -14961.141842873105, -7.123781650634131e18, -2.6546397987533485e10, 1.0659493491124255e6),
        ),
        (
            (0.01, 0.001, 0.02),
            (-0.017333717911849695, -0.033286528308290486, 0.06605161533786376, -0.0009286427067117343),
            (-2.912225600533942, 10.696596341411395, -0.07045079586367879, -45.0888638989138, -2.685324005377264, 0.25234345252122314),
        ),
        (
            (0.1, 0.01, 0.0125),
            (-0.02198445722846949, -0.02772098282693884, 0.036787340245377546, -0.025559831294228785),
            (0.06099886632118127, -0.23507869757040756, -0.07090452466510605, -2.13870322741566, 1.1892820875209658, -0.5619464990401274),
        ),
        (
            (1.0, 0.5, 2.0),
            (-0.057494223697683235, 0.011660772574937035, 0.005836678180415828, -0.024823765002395103),
            (-0.019115651233648574, -0.013963089922465756, 0.012809806918065573, -0.0010196196959842566, 0.0020839171751328212, -0.0008506997794702088),
        ),
        (
            (100.0, 1.0e4, 1000.0),
            (-0.036888478974063985, -0.020600431501563998, 2.4318302908188637e-6, -0.0010948659045116557),
            (-0.00014727650994530105, -5.8259535950693535e-8, 1.0097138082098237e-5, -6.43911346547301e-12, 1.4509511199084363e-9, -2.608324903143367e-7),
        ),
    )

    # Polarized rows of section 9: input, Libxc zk, vrho, vsigma, vtau, and the second-order values of
    # (E1)–(E5) in 1024-bit BigFloat (v2rho2, v2rhosigma, v2rhotau, v2sigma2, v2sigmatau, v2tau2
    # flattened).
    const POLARIZED_ROWS = (
        (
            ((0.3, 0.1), (0.02, 0.005, 0.01), (0.15, 0.03)),
            (-0.02725668605666077, -0.00817928158095068, -0.04610011057493976, 0.008310573451915377, 0.016621146903830753, 0.008310573451915377, -0.018320186607980786, -0.018320186607980782),
            (
                -0.02144905637926088, -0.0696265497005533, 0.26514558970286733,
                -0.05506487209169238, -0.11012974418338475, -0.05506487209169238, -0.018875814838960697, -0.037751629677921394, -0.018875814838960697,
                0.06679852951145043, 0.06679852951145043, -0.019801108674348415, -0.019801108674348415,
                -0.01728123324678462, -0.03456246649356924, -0.01728123324678462, -0.06912493298713848, -0.03456246649356924, -0.01728123324678462,
                0.026995254409523852, 0.026995254409523852, 0.053990508819047704, 0.053990508819047704, 0.026995254409523852, 0.026995254409523852,
                -0.03919675485014054, -0.03919675485014054, -0.03919675485014054,
            ),
        ),
        (
            ((1.0, 0.001), (0.5, 1.0e-4, 1.0e-6), (5.0, 0.001)),
            (-0.03617875425415835, -0.04342276832967645, -0.27967735547673184, 0.002800562135542052, 0.005601124271084104, 0.002800562135542052, -1.885912004947709e-8, -1.885912004947427e-8),
            (
                -0.0012153520723293852, -0.05906321113589166, 4.911757689771987,
                -0.0027724662027888173, -0.005544932405577635, -0.0027724662027888173, 0.014465163682065938, 0.028930327364131876, 0.014465163682065938,
                6.466495039846107e-6, 6.466495039846107e-6, -1.0425835859301509e-8, -1.0425835859301509e-8,
                -0.0007746741202013949, -0.0015493482404027898, -0.0007746741202013949, -0.0030986964808055796, -0.0015493482404027898, -0.0007746741202013949,
                1.0019133292423007e-7, 1.0019133292423007e-7, 2.0038266584846015e-7, 2.0038266584846015e-7, 1.0019133292423007e-7, 1.0019133292423007e-7,
                -7.905838583485935e-7, -7.905838583485935e-7, -7.905838583485935e-7,
            ),
        ),
    )

    # A restricted point of density n, reduced gradient s and iso-orbital indicator α.
    rpoint(n, s, α) = (σ = 4 * cbrt(3 * π^2)^2 * n^(8 / 3) * s^2; (n, σ, tauw(n, σ) + α * tauu(n)))

    # A polarized point with each channel at reduced gradient s and indicator α, σαβ = ½√(σαα σββ).
    function ppoint(na, nb, s, α)
        sa, sb = (4 * cbrt(6 * π^2)^2 * x^(8 / 3) * s^2 for x in (na, nb))
        return ((na, nb), (sa, sqrt(sa * sb) / 2, sb), (tauw(na, sa) + α * tauu_channel(na), tauw(nb, sb) + α * tauu_channel(nb)))
    end

    # A fully polarized point (n_β = 0) with s = 0.3 and α_α = 0.5 in the α channel.
    function full_point(na)
        sa = 4 * cbrt(6 * π^2)^2 * na^(8 / 3) * 0.09
        return ((na, 0.0), (sa, 0.0, 0.0), (tauw(na, sa) + 0.5 * tauu_channel(na), 0.0))
    end

    # The band of rule 9: f_c = 0 for X/(X + c₁c) < α < 1 + c₂c/X.
    band(X) = (X / (X + 0.64), 1 + 1.5 / X)

    # The points of the per-entry items: the rows, the rule points, the cap with σαβ ≠ 0 (rule 6), the
    # α < 0 points of Libxc's clamp, near full and full polarization, the switch band ends of rule 9 and
    # of Libxc, and a restricted grid of n, s and α.
    function points()
        pts = Any[first(r) for r in RESTRICTED_ROWS]
        append!(pts, [first(r) for r in POLARIZED_ROWS])
        push!(pts, (1.0e-15, 0.0, tauu(1.0e-15)), (3.0e-15, 0.0, tauu(3.0e-15)), (1.0e-14, 0.0, tauu(1.0e-14)))
        push!(pts, (1.0e-6, 0.0, 0.0), (1.0, 0.5, 0.03), (1.0, 0.5, 0.0625))
        push!(pts, ((0.5005e-15, 0.5005e-15), (0.0, 0.0, 0.0), (0.0, 0.0)), ((0.01, 0.0), (1.0e-3, 0.0, 0.0), (0.01, 0.0)))
        push!(pts, ((0.01, 1.1e-15), (1.0e-3, 0.0, 0.0), (0.01, 0.0)))
        push!(pts, ((0.3, 0.1), (0.02, 0.005, 0.01), (0.005, 0.02)), ((0.3, 0.1), (0.02, 0.014, 0.01), (0.005, 0.02)))
        push!(pts, ((1.0, 1.0e-3), (1.0, 0.999, 1.0), (1.0e-3, 1.0e-4)), ((0.5, 1.0e-2), (0.1, 0.09, 0.1), (2.0e-3, 1.0e-4)))
        for r in (1.0e-12, 1.0e-11, 1.0e-8, 1.0e-4)
            push!(pts, ppoint(1.0, r, 0.3, 0.7))
        end
        push!(pts, ppoint(100.0, 5.0e-15, 0.3, 0.7))
        for na in (1.0e-6, 1.0e-3, 1.0, 10.0, 100.0)
            push!(pts, full_point(na))
        end
        lo, hi = band(200.0)
        αs = (0.0, 0.5, lo * (1 - 1.0e-9), lo * (1 + 1.0e-9), 1 - 1.0e-12, 1.0, 1 + 1.0e-12, hi * (1 - 1.0e-9), hi * (1 + 1.0e-9), 2.0, 10.0)
        lαs = (0.9825535370424728 * (1 - 1.0e-7), 0.9825535370424728 * (1 + 1.0e-7), 0.99, 1.02, 1.0420321379212383 * (1 - 1.0e-7), 1.0420321379212383 * (1 + 1.0e-7))
        for n in (1.0e-6, 1.0e-2, 1.0, 1.0e3), s in (0.0, 0.3, 3.0, 10.0), α in (αs..., lαs...)
            push!(pts, rpoint(n, s, α))
        end
        for α in (lo * (1 - 1.0e-9), 0.99, 1.005, hi * (1 + 1.0e-9))
            push!(pts, ppoint(0.3, 0.1, 0.3, α))
        end
        return pts
    end

    # The skewed τ splits: τ = (τ_thr, 2), (2, τ_thr) and (τ_thr, 1e6·τ_unif,β) with n_α, n_β from
    # n_thr to 1e3 and a nearly empty channel, σ_σσ = 0.1n_σ^(8/3), σαβ = ½√(σαα σββ).
    function skewed_points()
        pts = Any[]
        for (na, nb) in ((0.3, 0.1), (1.0000001e-15, 1.0e3), (1.0e3, 1.0000001e-15), (1.0e-10, 1.0), (1.0, 1.0e-10), (1.0e-15, 1.0e-15))
            sa, sb = 0.1 * na^(8 / 3), 0.1 * nb^(8 / 3)
            σ = (sa, sqrt(sa * sb) / 2, sb)
            push!(pts, ((na, nb), σ, (1.0e-20, 2.0)), ((na, nb), σ, (2.0, 1.0e-20)), ((na, nb), σ, (1.0e-20, 1.0e6 * tauu_channel(nb))))
        end
        return pts
    end

    inT(x, T) = map(a -> a isa Tuple ? T.(a) : T(a), x)

    # n_r·ε_c of (E1)–(E4) at raised channels a, b ≥ n_thr, σ_tot and τ_tot, in BigFloat, written
    # from the equations of section 4 with rule 7 of section 7 (u±^p replaced by ε_ζ^p where
    # u± < ε_ζ in φ, d_x and the factor u₋u₊ of 1 − ζ¹², and nowhere else); ε_c^LSDA1 is
    # `lda_c_pw_mod`, which applies the same rule in f(ζ).
    function literal_energy(a, b, σt, τt)
        εζ = big(eps())
        n = a + b
        rs = cbrt(3 / (4 * big(π) * n))
        up, um = 2a / n, 2b / n
        ζ = (a - b) / n
        rep(u, p) = u < εζ ? εζ^p : u^p
        φ = (rep(up, 2 // 3) + rep(um, 2 // 3)) / 2
        dx = (rep(up, 4 // 3) + rep(um, 4 // 3)) / 2
        εL = PureXC._eps_c(lda_c_pw_mod(BigFloat), rs, ζ, up, um, εζ)
        γ = (1 - log(big(2))) / big(π)^2
        β = big"0.06672455060314922" * (1 + big"0.1" * rs) / (1 + big"0.1778" * rs)
        s2 = σt / (4 * cbrt(3 * big(π)^2)^2 * n^(big(8) / 3))
        t2 = cbrt(3 * big(π)^2 / 16)^2 * s2 / (φ^2 * rs)
        α = (τt - σt / (8n)) / (3 * cbrt(6 * big(π)^2)^2 / 10 * (a^(big(5) / 3) + b^(big(5) / 3)))
        w1 = exp(-εL / (γ * φ^3)) - 1
        ε1 = εL + γ * φ^3 * log(1 + w1 * (1 - (1 + 4 * β / (γ * w1) * t2)^(-big(1) / 4)))
        b1, b2, b3 = big"0.0285764", big"0.0889", big"0.125541"
        εL0 = -b1 / (1 + b2 * sqrt(rs) + b3 * rs)
        w0 = exp(-εL0 / b1) - 1
        omz = rep(up, 1) * rep(um, 1) * (1 + ζ^2) * (1 + ζ^4 + ζ^8)
        ε0 = (εL0 + b1 * log(1 + w0 * (1 - (1 + 4 * big"0.12802585262625815" * s2)^(-big(1) / 4)))) * (1 - big"2.363" * (dx - 1)) * omz
        fc = α < 1 ? exp(-big"0.64" * α / (1 - α)) : -big"0.7" * exp(-big"1.5" / (α - 1))
        return n * (ε1 + fc * (ε0 - ε1))
    end

    # Every entry within 1e-6 of its exact value in Float64 and within the widened bound in Float32
    # (Float32 is evaluated in Float64, `_float32_max_order`), at every point of `points()`.
    function check_entries(PE, ks)
        ok = true
        for K in ks, T in (Float64, Float32), x in points()
            good = PE.entries_ok(scan_c(T), Val(K), inT(x, T)...)
            good || println("scan_c{", T, "} K = ", K, " at ", x)
            ok &= good
        end
        return ok
    end

    # The skewed splits within (b): N·eps(Float64), N = 8(K + 1)·κ, the rounding count times the
    # entry's condition in its inputs (`float32_bound` of PerEntry in its pure form; δ_p is 0, the
    # functional has no parameters). An error of 0 passes, as in `entries_ok`.
    function check_skewed(PE, ks)
        ok = true
        f = scan_c()
        for K in ks, x in skewed_points()
            good = PE.with_exact_cache() do
                err = PE.entry_errors(f, Val(K), x...)
                N = PE.float32_bound(f, Val(K), x...; in_float32 = true)
                all(iszero(e) || e <= b * eps() for (fe, fb) in zip(values(err), values(N)) for (e, b) in zip(PE.flat(fe), PE.flat(fb)))
            end
            good || println("scan_c skewed K = ", K, " at ", x)
            ok &= good
        end
        return ok
    end
end

@testitem "scan_c reference rows" setup = [SCANCReference] begin
    using .SCANCReference: RESTRICTED_ROWS, POLARIZED_ROWS, relmax
    f = scan_c()
    # (a) 1e-6: orders 0 and 1 against Libxc, order 2 against the BigFloat values.
    for (x, lx, o2) in RESTRICTED_ROWS
        r = xc_derivatives(f, Val(2), x...)
        @test relmax((r.e / x[1], r.vrho, r.vsigma, r.vtau), lx) <= 1.0e-6
        @test relmax((r.v2rho2, r.v2rhosigma, r.v2rhotau, r.v2sigma2, r.v2sigmatau, r.v2tau2), o2) <= 1.0e-6
    end
    for (x, lx, o2) in POLARIZED_ROWS
        r = xc_derivatives(f, Val(2), x...)
        @test relmax((r.e / (x[1][1] + x[1][2]), r.vrho, r.vsigma, r.vtau), lx) <= 1.0e-6
        @test relmax((r.v2rho2, r.v2rhosigma, r.v2rhotau, r.v2sigma2, r.v2sigmatau, r.v2tau2), o2) <= 1.0e-6
    end
end

@testitem "scan_c per entry at orders 0 to 3" setup = [SCANCReference, PerEntry] begin
    @test SCANCReference.check_entries(PerEntry, 0:3)
    @test SCANCReference.check_skewed(PerEntry, 0:3)
end

@testitem "scan_c per entry at order 4" tags = [:sweep] setup = [SCANCReference, PerEntry] begin
    @test SCANCReference.check_entries(PerEntry, 4:4)
    @test SCANCReference.check_skewed(PerEntry, 4:4)
end

# Spec section 7, the formula's values under the PureXC rule (not Libxc's at low density), (a) 1e-6
# against the spec's BigFloat values; identical outputs `==`.
@testitem "scan_c rules 1 to 5" setup = [SCANCReference] begin
    using .SCANCReference: tauu, flatvalues
    f = scan_c()
    # Rule 1: cut off below n_thr (strict).
    @test isapprox(xc_derivatives(f, Val(0), 1.0e-15, 0.0, tauu(1.0e-15)).e / 1.0e-15, -9.130583682731937e-6; rtol = 1.0e-6)
    @test all(iszero, flatvalues(xc_derivatives(f, Val(2), 0.999e-15, 0.0, tauu(0.999e-15))))
    # Rule 2: each channel raised to n_thr; e = n·ε_c with the caller's n, every other output that of
    # the raised point.
    r2(n) = xc_derivatives(f, Val(2), (n, n), (0.0, 0.0, 0.0), (0.0, 0.0))
    @test flatvalues(r2(0.5005e-15))[2:end] == flatvalues(r2(0.9995e-15))[2:end]
    @test all(iszero, flatvalues(r2(0.4e-15)))
    ra = [xc_derivatives(f, Val(2), (0.01, nb), (1.0e-3, 0.0, 0.0), (0.01, 0.0)) for nb in (0.0, 5.0e-16, 1.0e-15)]
    @test flatvalues(ra[1])[2:end] == flatvalues(ra[2])[2:end] == flatvalues(ra[3])[2:end]
    @test isapprox(ra[1].e / 0.01, -1.4151393375949401e-14; rtol = 1.0e-6)
    @test isapprox(ra[1].vtau[2], -0.023926460757700514; rtol = 1.0e-6)
    @test ra[1].vtau[1] == ra[1].vtau[2]
    # Rule 3: σ raised to σ_thr².
    r3(σ) = xc_derivatives(f, Val(2), 3.0e-15, σ, tauu(3.0e-15))
    @test r3(0.0) == r3(5.0e-41) == r3(1.0e-40)
    @test r3(1.5e-40) != r3(1.0e-40)
    # Rule 4: τ raised to τ_thr.
    r4(τ) = xc_derivatives(f, Val(2), 1.0e-6, 0.0, τ)
    @test r4(0.0) == r4(5.0e-21) == r4(1.0e-20)
    @test r4(1.5e-20) != r4(1.0e-20)
    @test isapprox(r4(0.0).e / 1.0e-6, -0.0030118023476942194; rtol = 1.0e-6)
    @test isapprox(r4(0.0).vtau, -3.9226522118916347; rtol = 1.0e-6)
    # Rule 5: σ lowered to 8nτ; every output is that at the capped σ, bit for bit, vsigma included.
    for (τ, zk) in ((0.03, -0.024862730359266276), (0.0625, -0.024828472453431692))
        r = xc_derivatives(f, Val(2), 1.0, 0.5, τ)
        @test isapprox(r.e, zk; rtol = 1.0e-6)
        @test r == xc_derivatives(f, Val(2), 1.0, 8 * τ, τ)
        @test !iszero(r.vsigma)
    end
    for K in 1:3
        @test xc_derivatives(f, Val(K), (0.3, 0.1), (0.5, 0.0, 0.5), (0.005, 0.02)) ==
            xc_derivatives(f, Val(K), (0.3, 0.1), (8 * 0.3 * 0.005, 0.0, 8 * 0.1 * 0.02), (0.005, 0.02))
    end
    # The excess 8nτ − σ over the uncapped σ is the exact value rounded once, also where τ is within
    # rounding of σ/(8n) and 8nτ itself is not exact.
    exact(n, τ, σ) = Float64(max(8 * big(n) * big(τ) - big(σ), 0))
    nonzero = Ref(0)
    for (n, τ) in ((0.3, 0.7), (0.37, 0.011), (1.7, 3.3), (2.9e-4, 0.123), (11.0, 0.017))
        σ = 8 * n * τ
        @test PureXC._scan_c_tau_excess(n, τ, σ) == exact(n, τ, σ)
        @test PureXC._scan_c_tau_excess(n, τ, prevfloat(σ)) == exact(n, τ, prevfloat(σ))
        nonzero[] += !iszero(exact(n, τ, σ)) + !iszero(exact(n, τ, prevfloat(σ)))
    end
    @test nonzero[] > 0
end

# Rule 6 (σαβ rescaled after the cap) and Libxc's α < 0 points, against the spec's 512-bit BigFloat
# values, (a) 1e-6.
@testitem "scan_c rule 6" setup = [SCANCReference] begin
    using .SCANCReference: relmax
    f = scan_c()
    r = xc_derivatives(f, Val(1), (0.3, 0.1), (0.02, 0.005, 0.01), (0.005, 0.02))
    @test relmax(
        (r.e / 0.4, r.vrho, r.vsigma, r.vtau),
        (-0.02131100860136557, -0.014909161548195663, -0.04252801890925955, 0.004905035754758587, 0.009810071509517173, 0.004905035754758587, -0.013550944719294038, -0.013550944719294038),
    ) <= 1.0e-6
    r = xc_derivatives(f, Val(1), (0.3, 0.1), (0.02, 0.014, 0.01), (0.005, 0.02))
    @test relmax(
        (r.e / 0.4, r.vrho, r.vsigma, r.vtau),
        (-0.021142412181497823, -0.015221669771009876, -0.04258373929106623, 0.004769562546038376, 0.009539125092076751, 0.004769562546038376, -0.013286800876034803, -0.013286800876034803),
    ) <= 1.0e-6
    @test isapprox(xc_derivatives(f, Val(0), (1.0, 1.0e-3), (1.0, 0.999, 1.0), (1.0e-3, 1.0e-4)).e / 1.001, -0.0002303513987584479; rtol = 1.0e-6)
    @test isapprox(xc_derivatives(f, Val(0), (0.5, 1.0e-2), (0.1, 0.09, 0.1), (2.0e-3, 1.0e-4)).e / 0.51, -0.004147097684989331; rtol = 1.0e-6)
end

# Rule 7 at a fully polarized point (s = 0.3, α_α = 0.5) with n_α = 10 and 100, where u₋ < ε_ζ:
# vrho_β and v2rho2_ββ against `literal_energy` by central differences in n_β in 512-bit BigFloat, and
# vtau_β against the spec's 512-bit value, (a) 1e-6; vtau_α == vtau_β.
@testitem "scan_c rule 7 near full polarization" setup = [SCANCReference] begin
    using .SCANCReference: full_point, literal_energy
    f = scan_c()
    for na in (10.0, 100.0)
        x = full_point(na)
        r = xc_derivatives(f, Val(2), x...)
        d1, d2 = setprecision(BigFloat, 512) do
            e(b) = literal_energy(big(na), b, big(x[2][1]), big(x[3][1]) + big"1e-20")
            b, h = big"1e-15", big"1e-50"
            ((e(b + h) - e(b - h)) / (2h), (e(b + h) - 2 * e(b) + e(b - h)) / h^2)
        end
        @test isapprox(r.vrho[2], d1; rtol = 1.0e-6)
        @test isapprox(r.v2rho2[3], d2; rtol = 1.0e-6)
        # The mirrored point, with the α channel empty, takes the other branch of rule 7; the energy is
        # symmetric in the channels, so the entries are those of the original with the channels swapped.
        xm = (reverse(x[1]), reverse(x[2]), reverse(x[3]))
        rm = xc_derivatives(f, Val(2), xm...)
        @test isapprox(rm.vrho[1], r.vrho[2]; rtol = 1.0e-6)
        @test isapprox(rm.v2rho2[1], r.v2rho2[3]; rtol = 1.0e-6)
        @test isapprox(rm.vtau[1], r.vtau[2]; rtol = 1.0e-6)
        @test isapprox(rm.vrho[1], d1; rtol = 1.0e-6)
        @test r.vtau[1] == r.vtau[2]
    end
    @test isapprox(xc_derivatives(f, Val(1), full_point(100.0)...).vtau[2], -0.00045205901686415795; rtol = 1.0e-6)
end

# The energy depends on σ only through σ_tot and on τ only through τ_tot, and the polarized
# derivatives over the seven inputs are replicated from those over σ_tot and τ_tot, so the
# symmetric entries are equal exactly (`==`).
@testitem "scan_c σ_tot and τ_tot symmetry" setup = [SCANCReference] begin
    f = scan_c()
    for x in (SCANCReference.points()..., SCANCReference.skewed_points()...)
        x isa Tuple{Tuple, Tuple, Tuple} || continue
        r = xc_derivatives(f, Val(3), x...)
        @test r.vsigma[2] == 2 * r.vsigma[1] == 2 * r.vsigma[3]
        @test r.vtau[1] == r.vtau[2]
        @test r.v2tau2[1] == r.v2tau2[2] == r.v2tau2[3]
        @test r.v2sigma2[1] == r.v2sigma2[3] == r.v2sigma2[6]
        @test r.v2sigma2[2] == 2 * r.v2sigma2[1] && r.v2sigma2[4] == 4 * r.v2sigma2[1]
        @test r.v3tau3[1] == r.v3tau3[4]
    end
end

# Rule 9 at helper level: `_scan_switch_pair` with c₁c, c₂c, d_c gives f_c with every derivative 0
# inside the band X/(X + c₁c) < α < 1 + c₂c/X and at α = 1, and 1 − f_c the constant 1 there (`==`),
# and both differ from that just outside. Against 256-bit BigFloat at α = t/1, (b): 1 − f_c within
# 4 eps of its exact value relative to it, also at α near 0 where f_c is near 1, and f_c within
# (4 + 2q)·eps relative, q carrying two roundings (of c₁c or c₂c and of the quotient), each moving
# exp(−q) by q·eps/2 relative.
@testitem "scan_c switch band and complement" begin
    using PureXC.PureTaylor: variable, derivatives
    c = (0.64, 1.5, 0.7)
    for (T, X, lo, hi) in ((Float64, 200.0, 0.9968102073365231, 1.0075), (Float32, 85.0f0, 0.9925269f0, 1.0176471f0))
        S(a) = variable(Val(1), Val(4), Val(1), T(a), one(T))
        for a in (nextfloat(lo, 2), 1 - eps(T), one(T), 1 + eps(T), prevfloat(hi, 2))
            f, g = PureXC._scan_switch_pair(S(a), zero(S(a)) + 1, T(a), T.(c)..., T(X))
            @test all(iszero, f.c) && isone(g.c[1]) && all(iszero, g.c[2:end])
        end
        for a in (prevfloat(lo, 4), nextfloat(hi, 4))
            f, g = PureXC._scan_switch_pair(S(a), zero(S(a)) + 1, T(a), T.(c)..., T(X))
            @test !iszero(f.c[1]) && !iszero(g.c[2])
        end
    end
    setprecision(BigFloat, 256) do
        for α in (1.0e-15, 1.0e-8, 1.0e-3, 0.3, 0.99, 1.02, 3.0)
            f, g = PureXC._scan_switch_pair(α, 1.0, α, c..., 200.0)
            a = big(α)
            q = α < 1 ? big"0.64" * a / (1 - a) : big"1.5" / (a - 1)
            fb = α < 1 ? exp(-q) : -big"0.7" * exp(-q)
            @test abs(g - (1 - fb)) <= 4 * eps() * abs(1 - fb)
            @test abs(f - fb) <= (4 + 2q) * eps() * abs(fb)
        end
    end
end

# Spec section 7, "Float32": the thresholds of a Float32 scan_c, and every order evaluated in Float64
# and rounded once (`_float32_max_order`), within the widened bound of PerEntry.
@testitem "scan_c in Float32" setup = [PerEntry] begin
    f = scan_c(Float32)
    t = f.thresholds
    @test (t.density, t.sigma_floor, t.zeta, f.tau_threshold) == (1.0f-15, floatmin(Float32), eps(Float32), 1.0f-20)
    @test PureXC._float32_max_order(typeof(f)) == -1
    # In pure Float32 the energy at this grid point exceeds its bound of the inputs' condition, by
    # 1.35 times (`test/scans/point_float32_order.jl`, `scan_c`).
    x = ((12.619147f0, 50.47659f0), (2.0882091f6, 1.3259301f7, 8.419131f7), (23802.418f0, 239913.34f0))
    @test !PerEntry.entries_ok(f, Val(0), x...; got = PureXC._derivatives_at(f, Val(0), x...), in_float32 = true)
    for K in 0:2
        @test PerEntry.entries_ok(f, Val(K), x...)
    end
    # Rule 7 with ε_ζ = eps(Float32): a raised empty channel's factor is replaced for
    # n_r > 2n_thr/eps(Float32) = 1.6777e-8; every entry is within its bound on both sides.
    for na in (1.0f-8, 2.0f-8)
        @test PerEntry.entries_ok(f, Val(2), (na, 0.0f0), (1.0f-20, 0.0f0, 0.0f0), (1.0f-12, 0.0f0))
    end
end

@testitem "scan_c constructor, types and errors" begin
    f = scan_c()
    @test f isa PureXC.SCANCorrelation{Float64}
    @test family(f) === :mgga && kind(f) === :correlation
    @test (f.thresholds.density, f.thresholds.zeta, f.tau_threshold) == (1.0e-15, 2.220446049250313e-16, 1.0e-20)
    @test typeof(xc_derivatives(scan_c(Float32), Val(2), 0.3f0, 0.02f0, 0.5f0).v2tau2) === Float32
    @test typeof(xc_derivatives(f, Val(2), (0.3, 0.1), (0.02, 0.005, 0.01), (0.1, 0.05)).v2tau2) === NTuple{3, Float64}
    @test typeof(xc_derivatives(scan_c(BigFloat), Val(1), big(0.3), big(0.02), big(0.5)).vtau) === BigFloat
    @test_throws "xc: SCAN correlation needs a number type that is not a Taylor" PureXC.SCANCorrelation{PureXC.Taylor{1, 1, 1, Float64, 2}}(f.thresholds, f.tau_threshold)
    @test_throws "xc: a meta-GGA takes (ρ, σ, τ)" xc_derivatives(f, Val(1), 0.3, 0.02)
    n = PureXC._mgga_density_max(f, Float64, Val(2))
    @test_throws "xc: total density n = " xc_derivatives(f, Val(2), 2 * n, 0.0, 1.0)
end

@testitem "scan_c allocates nothing and is type stable" tags = [:checks] begin
    using StrictModeTest
    using PureXC.PureTaylor: variable
    f = scan_c()
    xc_derivatives(f, Val(2), (0.2, 0.1), (0.01, 0.002, 0.005), (0.25, 0.15))
    @test (@test_noalloc xc_derivatives(f, Val(2), (0.2, 0.1), (0.01, 0.002, 0.005), (0.25, 0.15))) isa NamedTuple
    xc_derivatives(f, Val(2), 0.3, 0.02, 0.5)
    @test (@test_noalloc xc_derivatives(f, Val(2), 0.3, 0.02, 0.5)) isa NamedTuple
    # Every Float64 and Float32 specialization of the functions of scan_c.jl and scan_switch.jl that
    # the evaluations at orders 0 to 4 compile, both spin cases and number types.
    for T in (Float64, Float32), K in 0:4
        g = scan_c(T)
        xc_derivatives(g, Val(K), (T(0.2), T(0.1)), (T(0.01), T(0.002), T(0.005)), (T(0.25), T(0.15)))
        xc_derivatives(g, Val(K), T(0.3), T(0.02), T(0.5))
        PureXC._with_number_type(g, Float64)
        kind(g)
    end
    dir = pkgdir(PureXC, "src", "mgga")
    files = (joinpath(dir, "scan_c.jl"), joinpath(dir, "scan_switch.jl"))
    functions = (
        scan_c, PureXC.kind, PureXC._with_number_type, PureXC._scan_c_constants, PureXC._scan_c_pw,
        PureXC._scan_c_om14, PureXC._scan_c_h14, PureXC._scan_c_mix, PureXC._scan_c_restricted,
        PureXC._scan_c_piece, PureXC._energy_density, PureXC._scan_c_tau_excess, PureXC._cutoff,
        PureXC._seed_scales, PureXC._scan_c_piece_values, PureXC._derivatives_at, PureXC._scan_c_merge,
        PureXC._float32_max_order, PureXC._scan_switch_pair,
    )
    sigs = Any[]
    for g in functions, m in methods(g)
        string(m.file) in files || continue
        for mi in Base.specializations(m)
            Base.isdispatchtuple(mi.specTypes) || continue
            ps = Tuple(mi.specTypes.parameters[2:end])
            occursin("BigFloat", string(ps)) && continue
            push!(sigs, (g, ps))
        end
    end
    @test all(g -> any(s -> s[1] === g, sigs), functions)
    @test count(s -> s[1] === PureXC._derivatives_at, sigs) >= 10
    fs = test_signatures(sigs; guarantees = (:typestable, :noboxing, :noalloc))
    @test length(fs) == 3 * length(sigs) && iszero(StrictModeTest.StrictMode.nfailures(fs))
    # The value-free scan that `@strict_policy` applies, on the same signatures: it also rejects a
    # non-concrete value that the optimizer leaves in the code, where the proofs above see no call.
    scan = reduce(vcat, [StrictModeTest.StrictMode.findings(g, s; guarantees = (:typestable, :noboxing)) for (g, s) in sigs])
    @test iszero(StrictModeTest.StrictMode.nfailures(scan))
    iszero(StrictModeTest.StrictMode.nfailures(scan)) ||
        println(StrictModeTest.StrictMode.format_findings(filter(f -> f.status === :fail, scan); format = :text))
end

# `xc_evaluate!` of the SCAN functionals, on dense arrays of both number types and spin cases.
@testitem "scan_x and scan_c xc_evaluate! allocates nothing" tags = [:checks] begin
    using StrictModeTest
    for T in (Float64, Float32), f in (scan_x(T), scan_c(T)), polarized in (false, true)
        ρ = polarized ? repeat(T[0.2, 0.1], 1, 8) : fill(T(0.3), 8)
        σ = polarized ? repeat(T[0.01, 0.002, 0.005], 1, 8) : fill(T(0.02), 8)
        τ = polarized ? repeat(T[0.25, 0.15], 1, 8) : fill(T(0.5), 8)
        out = xc_outputs(f, Val(1), ρ, σ, τ)
        xc_evaluate!(out, f, Val(1), ρ, σ, τ)
        # @test_noalloc throws a StrictViolation unless AllocCheck proves the call allocation-free.
        @test (@test_noalloc xc_evaluate!(out, f, Val(1), ρ, σ, τ)) === out
    end
end
