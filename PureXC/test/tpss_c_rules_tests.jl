# TPSS correlation (`tpss_c`, spec `mgga/mgga_c_tpss.md`): the reference rows of section 9, the
# rules of section 7, the forms of section 4 and every entry against its own exact value.

@testmodule TPSSCReference begin
    using PureXC

    # τ^W = σ/(8n).
    tauw(n, σ) = σ / (8 * n)

    # The fields of a result as one flat vector, in field order.
    flatvalues(r) = collect(Float64, Iterators.flatten(map(v -> v isa Tuple ? v : (v,), values(r))))

    # The largest relative difference of the flat vectors `a` and `b` (exact zeros of both pass).
    relmax(a, b) = maximum((x == y ? 0.0 : abs(x - y) / abs(y)) for (x, y) in zip(a, b))

    # Restricted rows of section 9: input, Libxc 7.0.0 zk, vrho, vsigma, vtau, and the second-order
    # values of (E1)–(E7) with rule 8 in 1024-bit BigFloat.
    const RESTRICTED_ROWS = (
        (
            (1.0e-6, 1.0e-14, 2.0e-9),
            (-0.001915021036430697, -0.006451177874901656, 142010.8563407615, 0.08835015116425256),
            (-7722.431307755075, 2.4726519633112805e11, -155275.66131371184, -1.9385368355368387e19, 2.113099099992064e13, -1.2990199274833621e8),
        ),
        (
            (0.01, 0.001, 0.05),
            (-0.0021252687747170614, -0.011232022262641127, 0.03357865388226969, 1.6921457303227603e-5),
            (-4.315988530922708, 15.970036839912346, 0.005065419647003711, -80.8945852395145, 0.00853016951750598, -0.0010125327923868597),
        ),
        (
            (1.0, 0.5, 0.3),
            (-0.06846055013089888, -0.08253267577117558, 0.006789714509409219, -0.0049914775045819424),
            (-0.002707324320738779, -0.006528014713591661, 0.003918950142750573, 0.005463564841918489, -0.021020190850640028, 0.05361982436973477),
        ),
        (
            (100.0, 1.0e4, 200.0),
            (-0.11151017355427764, -0.12331052357385391, 1.0937597673688268e-5, -0.00010542193006081582),
            (-6.945533225200358e-5, -1.309949015260927e-7, 9.90827003470049e-7, 1.9707664556731684e-10, -2.1999445042144508e-8, 1.644666047657577e-6),
        ),
    )

    # Polarized rows of section 9: input, Libxc zk, vrho, vsigma, vtau, and the second-order values
    # with rule 8 (v2rho2, v2rhosigma, v2rhotau, v2sigma2, v2sigmatau, v2tau2 flattened).
    const POLARIZED_ROWS = (
        (
            ((0.3, 0.1), (0.02, 0.005, 0.01), (0.1, 0.05)),
            (-0.056831992003615266, -0.05578728734386982, -0.10182145890185124, 0.01437402985083721, 0.028911482030504514, 0.014190564648392873, -0.0003156650876537573, -0.00031566508765375775),
            (
                0.034894620801452815, -0.12670755866097802, 0.29088224382012196,
                -0.047354961561762776, -0.09605097645825673, -0.04709218178465097, -0.023441538774162538, -0.04720583548506905, -0.023314182937473234,
                0.001374217649449816, 0.001374217649449816, -0.002548971919827465, -0.002548971919827465,
                0.008735157635050445, 0.02433630461086042, -0.0010884353692012033, 0.0652425589343996, 0.005738186533558398, 0.011211056723024188,
                -0.015532290897529995, -0.015532290897529995, -0.03324294440047018, -0.03324294440047018, -0.01308676378228772, -0.01308676378228772,
                0.0065904612200749545, 0.0065904612200749545, 0.0065904612200749545,
            ),
        ),
        (
            ((1.0, 0.001), (0.5, 1.0e-4, 1.0e-6), (0.3, 0.001)),
            (-0.03455186580753686, -0.044819740549268496, -0.328060974610098, 0.009075909909680994, 0.01940608285899806, -0.5530056523189611, -0.010209534483282162, -0.010209534483280639),
            (
                0.001275557067257561, 0.022902995060480453, 11.94581050562297,
                -0.00771484587625809, -0.019226797842172856, 1.0645044481152566, -0.175162978178902, -0.4120805255862854, -2208.7829280573496,
                0.007818782305070554, 0.007818782305070554, 0.32710254469626554, 0.32710254469626554,
                0.010898134025903582, 0.026544640026561424, -2.2351245615628077, 0.0664984793463231, -6.071766987507807, 1.1859757190271092e6,
                -0.040335896794307435, -0.040335896794307435, -0.08898471919653457, -0.08898471919653457, 3.6849928939421566, 3.6849928939421566,
                0.10241042258494695, 0.10241042258494695, 0.10241042258494695,
            ),
        ),
    )

    # The points of the per-entry items: the rows, the cap, the τ floor, the σαβ rescale, skewed τ
    # splits (each channel at τ_thr with the other at 2, both orders), a low density, near full
    # polarization (form 3) and a raised empty channel on either side of the rule-7 switch.
    function points()
        pts = Any[first(r) for r in RESTRICTED_ROWS]
        append!(pts, [first(r) for r in POLARIZED_ROWS])
        push!(pts, (0.1, 1.0e-3, tauw(0.1, 1.0e-3) / 2), (1.0e-3, 1.0e-30, 0.0), (1.0e-12, 1.0e-30, 1.0e-20))
        push!(pts, ((0.1, 0.05), (1.0e-3, -0.99e-3, 1.0e-3), (tauw(0.1, 1.0e-3) / 4, 2 * tauw(0.05, 1.0e-3))))
        push!(pts, ((0.3, 0.1), (0.02, 0.005, 0.01), (1.0e-20, 2.0)), ((0.3, 0.1), (0.02, 0.005, 0.01), (2.0, 1.0e-20)))
        push!(pts, (0.3, 0.02, 1.0e-20), (0.3, 0.02, 2.0))
        for nb in (1.0e-13, 1.0e-11, 1.0e-7)
            push!(pts, form3_point(nb))
        end
        for na in (9.0, 20.0)
            σ = 0.1 * na^(8 / 3)
            push!(pts, ((na, 0.0), (σ, 0.0, 0.0), (2 * tauw(na, σ), 0.0)))
        end
        # Every σ at its floor near full polarization (form 7 with σ_tot − σ_m at the floor).
        push!(pts, ((3.9810697e-5, 1.9905359e-11), (0.0, 0.0, 0.0), (1.05777076e-7, 3.3317718e-18)))
        # Shares u = 2n_o/n of the smaller channel on both sides of form 7's switch at 1/64 and up
        # to the oracle grid's ζ = 0.95 (u = 0.05), in either channel.
        for (n, u) in ((0.1, 0.012), (0.1, 0.0175), (0.1, 0.03), (0.1, 0.05), (10.0, 0.0175), (10.0, 0.05))
            x = share_point(n, u)
            push!(pts, x, map(reverse, x))
        end
        # A skewed τ split at a form-7 share: the larger channel at its τ^W and the smaller at 100τ^W.
        x = share_point(0.1, 0.012)
        push!(pts, (x[1], x[2], (tauw(x[1][1], x[2][1]), 100 * tauw(x[1][2], x[2][3]))))
        return pts
    end

    # A point of total density n with the smaller channel's share u: n_β = nu/2, σ_αα at reduced
    # gradient about 1, σ_ββ = σ_αα(n_β/n_α)^(8/3), σ_αβ = ½√(σ_αα σ_ββ), τ_σ = 2τ^W_σ.
    function share_point(n, u)
        nb = n * u / 2
        na = n - nb
        saa = 4 * na^(8 / 3)
        sbb = saa * (nb / na)^(8 / 3)
        return ((na, nb), (saa, sqrt(saa * sbb) / 2, sbb), (2 * tauw(na, saa), 2 * tauw(nb, sbb)))
    end

    # The point of form 3 of section 4: n_α = 0.1, σ_αα = 1e-3, σ_ββ = σ_αα(n_β/n_α)^(8/3),
    # σ_αβ = ½√(σ_αα σ_ββ), τ_σ = 2τ^W_σ.
    function form3_point(nb)
        sbb = 1.0e-3 * (nb / 0.1)^(8 / 3)
        return ((0.1, nb), (1.0e-3, sqrt(1.0e-3 * sbb) / 2, sbb), (2 * tauw(0.1, 1.0e-3), 2 * tauw(nb, sbb)))
    end

    # Every entry within its bound at orders `ks`, Float64 (1e-6) and Float32 (`float32_bound`),
    # at every point of `points()`; prints the failures.
    function check_entries(PE, ks)
        ok = true
        for K in ks, T in (Float64, Float32), x in points()
            xt = map(a -> a isa Tuple ? T.(a) : T(a), x)
            good = PE.entries_ok(tpss_c(T), Val(K), xt...)
            good || println("tpss_c{", T, "} K = ", K, " at ", xt)
            ok &= good
        end
        return ok
    end
end

@testitem "tpss_c reference rows" setup = [TPSSCReference] begin
    using .TPSSCReference: RESTRICTED_ROWS, POLARIZED_ROWS, relmax
    f = tpss_c()
    for (x, lx, o2) in RESTRICTED_ROWS
        r = xc_derivatives(f, Val(2), x...)
        # Orders 0 and 1 against Libxc (rule 8 moves them by at most 1.1e-10 here).
        @test relmax((r.e / x[1], r.vrho, r.vsigma, r.vtau), lx) <= 1.0e-6
        @test relmax((r.v2rho2, r.v2rhosigma, r.v2rhotau, r.v2sigma2, r.v2sigmatau, r.v2tau2), o2) <= 1.0e-6
    end
    for (x, lx, o2) in POLARIZED_ROWS
        r = xc_derivatives(f, Val(2), x...)
        n = x[1][1] + x[1][2]
        @test relmax((r.e / n, r.vrho..., r.vsigma..., r.vtau...), lx) <= 1.0e-6
        @test relmax((r.v2rho2..., r.v2rhosigma..., r.v2rhotau..., r.v2sigma2..., r.v2sigmatau..., r.v2tau2...), o2) <= 1.0e-6
    end
end

# Rule 8 (ε_σ at ζ = 1 exactly) moves the second-order rows of spec section 9 by up to 1.5e-9 from
# the same equations with Libxc's ε_ζ in ε_σ, below the 1e-6 of the items above; against the rows
# evaluated with rule 8 in 1024-bit BigFloat, 1e-11 tells the two apart.
@testitem "tpss_c rule 8 at the second-order rows" setup = [TPSSCReference] begin
    using .TPSSCReference: RESTRICTED_ROWS, POLARIZED_ROWS, relmax
    f = tpss_c()
    for (x, _, o2) in RESTRICTED_ROWS
        r = xc_derivatives(f, Val(2), x...)
        @test relmax((r.v2rho2, r.v2rhosigma, r.v2rhotau, r.v2sigma2, r.v2sigmatau, r.v2tau2), o2) <= 1.0e-11
    end
    for (x, _, o2) in POLARIZED_ROWS
        r = xc_derivatives(f, Val(2), x...)
        @test relmax((r.v2rho2..., r.v2rhosigma..., r.v2rhotau..., r.v2sigma2..., r.v2sigmatau..., r.v2tau2...), o2) <= 1.0e-11
    end
end

@testitem "tpss_c per entry at orders 0 to 3" setup = [TPSSCReference, PerEntry] begin
    @test TPSSCReference.check_entries(PerEntry, 0:3)
end

# Order 4. Runs only with PUREXC_SWEEP=1.
@testitem "tpss_c per entry at order 4" tags = [:sweep] setup = [TPSSCReference, PerEntry] begin
    @test TPSSCReference.check_entries(PerEntry, 4:4)
end

@testitem "tpss_c rules 1 to 4" setup = [TPSSCReference] begin
    using .TPSSCReference: tauw
    f = tpss_c()
    # Rule 1: cut off below n_thr (strict), restricted at n, not 2n_thr.
    @test xc_derivatives(f, Val(1), 0.999e-15, 0.0, 0.0) == xc_derivatives(f, Val(1), 0.0, 0.0, 0.0)
    @test all(iszero, TPSSCReference.flatvalues(xc_derivatives(f, Val(1), 0.999e-15, 0.0, 0.0)))
    for n in (1.0e-15, 1.5e-15, 2.0e-15)
        @test xc_derivatives(f, Val(0), n, 0.0, 0.0).e < 0
    end
    @test isapprox(xc_derivatives(f, Val(0), 1.0e-15, 0.0, 0.0).e / 1.0e-15, -6.853678951103382e-6; rtol = 1.0e-6)
    # Rule 2: an empty, sub-threshold or threshold β channel gives one zk; (0.1, 0) and (0.1, 1e-15)
    # also give identical first derivatives.
    σ, τα = (1.0e-3, 0.0, 1.0e-40), 2 * tauw(0.1, 1.0e-3)
    rs = [xc_derivatives(f, Val(1), (0.1, nb), σ, (τα, 0.0)) for nb in (0.0, 1.0e-16, 1.0e-15)]
    for (r, nb) in zip(rs, (0.0, 1.0e-16, 1.0e-15))
        @test isapprox(r.e / (0.1 + nb), -0.020511532613817503; rtol = 1.0e-6)
    end
    @test Base.tail(values(rs[1])) == Base.tail(values(rs[3]))
    # Rules 3 and 4: the cap gives the outputs at (8nτ, τ) bit for bit, vsigma the partial there
    # and vtau no contribution through the cap. Form 6 forms 8nτ − σ from the caller's σ with one
    # rounding, so the equality is exact where 8nτ is (n = 1/8, τ = 2^−12).
    @test xc_derivatives(f, Val(2), 0.125, 1.0e-3, 2.0^-12) == xc_derivatives(f, Val(2), 0.125, 2.0^-12, 2.0^-12)
    n, g = 0.1, 1.0e-3
    τ = tauw(n, g) / 2
    r = xc_derivatives(f, Val(2), n, g, τ)
    @test isapprox(r.e / n, -0.037149056575851075; rtol = 1.0e-6)
    @test isapprox(r.vsigma, 6.2465995178445555; rtol = 1.0e-6)
    @test isapprox(r.vtau, -4.996071629583457; rtol = 1.0e-6)
    # The τ floor is τ_thr itself (not squared).
    rt = [xc_derivatives(f, Val(1), 1.0e-3, 1.0e-30, t) for t in (0.0, 0.5e-20, 1.0e-20)]
    @test rt[1] == rt[2] == rt[3]
    @test isapprox(rt[1].e / 1.0e-3, -0.02493608153608927; rtol = 1.0e-6)
    @test xc_derivatives(f, Val(1), 1.0e-3, 1.0e-30, 1.5e-20) != rt[1]
    # Polarized cap per channel: (σ_αα, τ_α) at the cap as (8n_ατ_α, τ_α).
    p = xc_derivatives(f, Val(2), (0.1, 0.05), (1.0e-3, 0.0, 1.0e-4), (tauw(0.1, 1.0e-3) / 2, 2 * tauw(0.05, 1.0e-4)))
    q = xc_derivatives(f, Val(2), (0.1, 0.05), (8 * 0.1 * (tauw(0.1, 1.0e-3) / 2), 0.0, 1.0e-4), (tauw(0.1, 1.0e-3) / 2, 2 * tauw(0.05, 1.0e-4)))
    @test p == q
end

@testitem "tpss_c rules 5 to 10" setup = [TPSSCReference, PerEntry] begin
    using .TPSSCReference: tauw
    f = tpss_c()
    # Rule 5: σαβ rescaled by √(σ'αα/σαα)·√(σ'ββ/σββ) after the cap (zk of the BigFloat formula).
    x5 = ((0.1, 0.05), (1.0e-3, -0.99e-3, 1.0e-3), (tauw(0.1, 1.0e-3) / 4, 2 * tauw(0.05, 1.0e-3)))
    @test isapprox(xc_derivatives(f, Val(0), x5...).e / 0.15, -0.05399245825416624; rtol = 1.0e-6)
    @test PerEntry.entries_ok(f, Val(2), x5...)
    # Rule 9: a screened channel's term is zero.
    r = xc_derivatives(f, Val(1), (0.1, 0.0), (1.0e-3, 0.0, 0.0), (0.0025, 0.0))
    @test isapprox(r.vsigma[3], 1.453428459419851; rtol = 1.0e-6)
    @test isapprox(xc_derivatives(f, Val(1), 1.5e-15, 0.0, 0.0).vtau, -1.6396312613117218e-12; rtol = 1.0e-6)
    # Rule 10: z is not capped at 1.
    n10, σ10 = 0.1, 8.247848177605938e-6
    @test PerEntry.entries_ok(f, Val(2), n10, σ10, σ10 / (8 * n10))
    # Rule 7 at the switch n_r ≈ 9.0072 of a raised empty channel: vrho_β by 256-bit BigFloat.
    for (na, want) in (
            (9.0, 72.07836507815433), (9.007, 72.1160867023012), (9.008, -0.3205221244415634),
            (9.1, -0.32087540666437786), (20.0, -0.34864441279806657), (100.0, -0.40754203864300215),
            (1000.0, -0.49576815580435124),
        )
        σ = 0.1 * na^(8 / 3)
        local r = xc_derivatives(f, Val(1), (na, 0.0), (σ, 0.0, 0.0), (2 * tauw(na, σ), 0.0))
        @test isapprox(r.vrho[2], want; rtol = 1.0e-6)
        @test r.vtau[1] == r.vtau[2]
    end
    # Rule 7 does not act in C: at u₋ = 2e-16 < ε_ζ (n_β = 2e-15 above n_thr, so its bracket is kept),
    # X = (1 + C)·Σ_σ n_σ·bracket_σ with C of (E4)–(E5) at the unreplaced u±, in 512-bit BigFloat
    # (measured: 1.1e-79 relative; with 2v replaced by ε_ζ in C the difference is 1.8e-2).
    setprecision(BigFloat, 512) do
        fb = tpss_c(BigFloat)
        sa = big"0.1" * big"20.0"^(big(8) / 3)
        x = (big"20.0", big"2e-15", sa, big(0.0), big"3e-18", sa / 80, big"3e-18" / big"0.8e-14")
        v = PureXC._seed(Val(0), x, ntuple(_ -> big(1.0), 7))
        EP, X, n = map(PureXC.value, PureXC._tpss_c_pieces(fb, (v[1], v[2]), (v[3], v[4], v[5]), (v[6], v[7]), Val(false), Val(false))[1:3])
        a, b = x[1], x[2]
        ga, gb = first(PureXC._mgga_floors(fb, a, x[3], x[6])), first(PureXC._mgga_floors(fb, b, x[5], x[7]))
        da, db = PureXC._tpss_c_differences(fb, Val(false), EP / n, a, b, n, ga, x[4], gb)
        s = a * PureXC._tpss_c_bracket(da, false) + b * PureXC._tpss_c_bracket(db, false)
        u, w = a / n, b / n
        @test 2w < fb.thresholds.zeta && s < 0
        ζ2 = (u - w)^2
        c0, c1, c2, c3 = fb.C0
        ξ2 = ((w * w) * ga + (u * u) * gb) / (n^(big(8) / 3) * cbrt(3 * big(π)^2)^2)
        C = (c0 + ζ2 * (c1 + ζ2 * (c2 + ζ2 * c3))) / (1 + ξ2 * ((2u)^(-big(4) / 3) + (2w)^(-big(4) / 3)) / 2)^4
        @test abs(X - (1 + C) * s) <= 1.0e-60 * abs(X)
    end
end

@testitem "tpss_c one-electron point and form 6" setup = [TPSSCReference, PerEntry] begin
    f = tpss_c()
    x = ((0.1, 0.0), (1.0e-2, 0.0, 0.0), (0.012499999999999999, 0.0))
    r = xc_derivatives(f, Val(1), x...)
    @test isapprox(r.e / 0.1, -4.4698517416910077e-16; rtol = 1.0e-6)
    @test PerEntry.entries_ok(f, Val(2), x...)
end

@testitem "tpss_c form 3 near full polarization" setup = [TPSSCReference, PerEntry] begin
    f = tpss_c()
    for nb in (1.0e-13, 1.0e-11, 1.0e-7), K in 1:2
        @test PerEntry.entries_ok(f, Val(K), TPSSCReference.form3_point(nb)...)
    end
    # The bracket of two series of equal value is the constant 0 (the strict tie convention), its
    # derivatives included.
    using PureTaylor: variable, derivatives
    a = variable(Val(2), Val(3), Val(1), 0.5, 1.0)
    b = PureXC._tpss_c_bracket(a - PureXC._with_value(2 * a, 0.5), false)
    @test all(iszero, derivatives(b, (1.0, 1.0)))
    c = PureXC._tpss_c_bracket(a - 1, false)
    @test derivatives(c, (1.0, 1.0)) == derivatives(a - 1, (1.0, 1.0))
end

# Form 7: the larger channel's ε_c^PBE − ε_m as a sum of differences equals the plain difference in
# 512-bit BigFloat (the two are one function), across the switch at u = 1/64 and below ε_ζ (rule 7),
# and in Float64 it is within a few eps of the exact value where the plain difference is not.
@testitem "tpss_c form 7, the larger channel's bracket" begin
    function forms(f, na, nb, saa, sab, sbb)
        P = (na isa PureXC.Taylor ? PureXC._energy_density : energy_density)(f.pbe, (na, nb), (saa, sab, sbb)) / (na + nb)
        plain = P - PureXC._tpss_c_channel(f.pbe, na, saa)
        no = PureXC._raise(nb, f.thresholds.density)
        diff = PureXC._tpss_c_major_difference(f.pbe, na, no, na + no, saa, 2 * sab + PureXC._raise(sbb, f.thresholds.sigma_floor), f.thresholds.zeta)
        return plain, diff
    end
    points = [(0.1, nb, 1.0e-3, sqrt(1.0e-3 * 1.0e-3 * (nb / 0.1)^(8 / 3)) / 2, 1.0e-3 * (nb / 0.1)^(8 / 3)) for nb in (1.0e-13, 1.0e-7, 1.0e-4, 3.0e-3, 0.01, 0.1)]
    push!(points, (20.0, 1.0e-15, 0.1 * 20.0^(8 / 3), 0.0, 1.0e-40))
    setprecision(BigFloat, 512) do
        fb = tpss_c(BigFloat)
        f = tpss_c()
        for p in points
            plain, diff = forms(fb, map(big, p)...)
            @test abs(plain - diff) <= 1.0e-60 * abs(plain)
            _, diff64 = forms(f, p...)
            @test abs(diff64 - plain) <= 8 * eps() * abs(plain)
        end
        # The same with every Taylor coefficient to orders 1 and 2 in the five inputs, relative to the
        # largest coefficient (measured: at most 2.1e-70).
        for p in points, K in 1:2
            v = PureXC._seed(Val(K), map(big, p), map(t -> abs(big(t)) + big"1e-30", p))
            plain, diff = forms(fb, v...)
            @test maximum(abs.(plain.c .- diff.c)) <= 1.0e-60 * maximum(abs, plain.c)
        end
        # The plain difference loses about u^(−2/3) of its digits near full polarization.
        plain, _ = forms(fb, map(big, points[1])...)
        plain64, _ = forms(f, points[1]...)
        @test abs(plain64 - plain) > 1.0e-9 * abs(plain)
        # The evaluation takes form 7 for the larger channel: at (0.1, 1e-7), where the bracket of
        # α is kept (negative), X = (1 + C)·Σ n_σ·bracket_σ is within 64 eps of its exact value.
        x = ((0.1, 1.0e-7), (1.0e-3, 5.0e-12, 1.0e-19), (2.5e-3, 2.5e-13))
        function pieces(g, x)
            v = PureXC._seed(Val(0), (x[1]..., x[2]..., x[3]...), ntuple(_ -> one(x[1][1]), 7))
            return PureXC.value(PureXC._tpss_c_pieces(g, (v[1], v[2]), (v[3], v[4], v[5]), (v[6], v[7]), Val(false))[2])
        end
        X64, Xb = pieces(f, x), pieces(fb, map(t -> big.(t), x))
        @test Xb < 0
        # Measured: 4.2 eps.
        @test abs(X64 - Xb) <= 8 * eps() * abs(Xb)
    end
end

# Form 7 at the σ floor: t² − t_m² is linear in the σ components, so the σ derivatives at the floor
# are not differences of terms that grow as 1/σ_m (order 4 at this point: v4sigma4 of the σ_αα
# within 1e-6 of BigFloat). And where form 7 is not selected and σ_tot rounds to 0 after rules 4 and
# 5, its discarded intermediates stay finite in BigFloat as in Float64.
@testitem "tpss_c form 7 at the σ floor and where it is discarded" setup = [PerEntry] begin
    f = tpss_c()
    x = ((3.9810697e-5, 1.9905359e-11), (0.0, 0.0, 0.0), (1.05777076e-7, 3.3317718e-18))
    @test PerEntry.entries_ok(f, Val(4), x...)
    @test PerEntry.entries_ok(tpss_c(Float32), Val(4), map(t -> Float32.(t), x)...)
    xb = ((big"0.1", big"0.1"), (big"1e-3", -big"1e-3", big"1e-3"), (big"1e-4", big"1e-4"))
    eb = setprecision(() -> energy_density(tpss_c(BigFloat), xb...), BigFloat, 256)
    # Measured: 9.5e-17 relative.
    @test isapprox(Float64(eb), energy_density(f, map(t -> Float64.(t), xb)...); rtol = 4 * eps())
    # Near n_thr with antiparallel gradients σ_tot = 0 is raised to the floor (rule 6): form 7 forms
    # the larger channel's bracket from the raised σ_tot as the plain form does, so the pieces of the
    # two (X with every coefficient to order 2) agree in 512-bit BigFloat (measured: 4.6e-80 relative
    # to the largest coefficient), and the call is within its per-entry bounds.
    xa = ((1.0e-12, 1.2e-15), (1.0e-30, -1.0e-30, 1.0e-30), (1.0e-10, 1.0e-10))
    @test PureXC._tpss_c_form7(xa[1]...)
    setprecision(BigFloat, 512) do
        fb = tpss_c(BigFloat)
        xs = map(big, (xa[1]..., xa[2]..., xa[3]...))
        v = PureXC._seed(Val(2), xs, ntuple(_ -> big(1.0e-12), 7))
        X(form7) = PureXC._tpss_c_pieces(fb, (v[1], v[2]), (v[3], v[4], v[5]), (v[6], v[7]), Val(false), form7)[2]
        X7, Xp = X(Val(true)), X(Val(false))
        @test all(abs(a - b) <= 1.0e-60 * maximum(abs, Xp.c) for (a, b) in zip(X7.c, Xp.c))
    end
    for K in 0:2
        @test PerEntry.entries_ok(f, Val(K), xa...)
    end
end

# The point loop evaluates without form 7 and the raised pass evaluates again the points where it
# applies: the array layer equals the point calls there, in either channel and on both sides of the
# switch, dense and through views.
@testitem "tpss_c form 7 in the array layer" begin
    f = tpss_c()
    ρ = [0.1 0.3 1.0e-7 0.1 0.1; 1.0e-7 0.1 0.1 7.0e-4 9.0e-4]
    σ = [1.0e-3 0.02 1.0e-19 1.0e-3 1.0e-3; 5.0e-12 0.005 5.0e-12 1.0e-6 1.0e-6; 1.0e-19 0.01 1.0e-3 1.0e-8 1.0e-8]
    τ = [2.5e-3 0.1 2.5e-13 2.5e-3 2.5e-3; 2.5e-13 0.05 2.5e-3 1.0e-6 1.0e-6]
    @test PureXC._tpss_c_form7(0.1, 7.0e-4) && !PureXC._tpss_c_form7(0.1, 9.0e-4)
    # Float32 at order 0 is evaluated in Float32 and from order 1 in Float64; entries are compared
    # with isequal, so that a zero of the other sign is a difference.
    for T in (Float64, Float32), K in 0:3, wrap in (identity, a -> view(a, axes(a)...))
        g = tpss_c(T)
        x = map(a -> wrap(T.(a)), (ρ, σ, τ))
        out = xc_evaluate!(xc_outputs(g, Val(K), x...), g, Val(K), x...)
        for j in axes(ρ, 2)
            r = xc_derivatives(g, Val(K), Tuple(x[1][:, j]), Tuple(x[2][:, j]), Tuple(x[3][:, j]))
            @test all(name -> isequal(Tuple(out[name][:, j]), r[name] isa Tuple ? r[name] : (r[name],)), keys(r))
        end
    end
end

@testitem "tpss_c τ symmetry and the combination at the output" setup = [TPSSCReference] begin
    f = tpss_c()
    x = ((0.3, 0.1), (0.02, 0.005, 0.01), (0.1, 0.05))
    for K in 1:3
        r = xc_derivatives(f, Val(K), x...)
        @test r.vtau[1] == r.vtau[2]
        if K >= 2
            v = r.v2rhotau
            @test v[1] == v[2] && v[3] == v[4]
            @test r.v2tau2[1] == r.v2tau2[2] == r.v2tau2[3]
            w = r.v2sigmatau
            @test w[1] == w[2] && w[3] == w[4] && w[5] == w[6]
        end
        if K >= 3
            t = r.v3tau3
            @test all(==(t[1]), t)
        end
    end
    # The pieces combined at the output equal the seven-variable series of the same function within
    # 16 eps relative to the largest entry of each field, at orders 0 to 4 (measured: 10.7 eps).
    for xp in (x, ((1.0, 0.001), (0.5, 1.0e-4, 1.0e-6), (0.3, 0.001)), TPSSCReference.form3_point(1.0e-7)), K in 0:4
        xf = (xp[1]..., xp[2]..., xp[3]...)
        s = PureXC._seed_scales(f, Val(K), xp...)
        a = PureXC._tpss_c_polarized(f, Val(K), xf, s, Val(true))
        b = PureXC._derive(f, Val(K), Val(2), Val(3), Val(2), xf, s)
        for name in keys(b)
            p, q = collect(a[name]), collect(b[name])
            @test maximum(abs.(p .- q)) <= 16 * eps() * max(maximum(abs, q), floatmin())
        end
    end
end

# Points within rounding of a switch (spec section 7, Limits): the (E3) switch of the larger
# channel's bracket (ε_c^PBE − ε_α through 0 near n_β = 5.2977535365844895e-9 on the form-3 family
# at n_α = 0.1) and rule 7's replacement at u₋ = ε_ζ (a raised empty channel at n_α ≈ 9.0072).
# Each switch is decided in Float64 by the evaluation; every entry at orders 0 to 2 is within 1e-6
# of the 256-bit BigFloat evaluation on the branch the evaluation took: at the same inputs where
# BigFloat decides alike, and else at inputs moved by the least of 1e-30, 1e-24, …, 1e-15, 1e-14
# relative that reaches that side.
@testitem "tpss_c within rounding of a switch" setup = [TPSSCReference] begin
    f, fb = tpss_c(), tpss_c(BigFloat)
    bx(x) = map(t -> big.(t), x)
    # The bracket of the larger channel (form 7) and u₋ − ε_ζ, each in the type of the point.
    function bracket(g, x)
        a, b = x[1]
        return PureXC._tpss_c_major_difference(g.pbe, a, b, a + b, x[2][1], 2 * x[2][2] + x[2][3], convert(typeof(a), g.thresholds.zeta))
    end
    function share(g, x)
        T = typeof(x[1][1])
        t = convert(T, g.thresholds.density)
        a, b = max(x[1][1], t), max(x[1][2], t)
        return PureXC._zeta_parts(a, b)[3] - convert(T, g.thresholds.zeta)
    end
    # Every entry of the Float64 call at x within 1e-6 of BigFloat on the same side of `q`, the
    # BigFloat inputs from `move(x, δ)`.
    function same_side_ok(q, x, move)
        side = q(f, x) < 0
        xb = bx(x)
        if (q(fb, xb) < 0) != side
            xb = first(m for δ in (big"1e-30", big"1e-24", big"1e-20", big"1e-17", big"1e-16", big"1e-15", big"1e-14") for m in (move(xb, δ), move(xb, -δ)) if (q(fb, m) < 0) == side)
        end
        ok = true
        for K in 0:2
            r = xc_derivatives(f, Val(K), x...)
            rb = setprecision(() -> xc_derivatives(fb, Val(K), xb...), BigFloat, 256)
            for name in keys(r), (a, b) in zip(r[name] isa Tuple ? r[name] : (r[name],), rb[name] isa Tuple ? rb[name] : (rb[name],))
                ok &= iszero(b) ? iszero(a) : abs(a - b) <= 1.0e-6 * abs(b)
            end
        end
        return ok
    end
    nβ = 5.2977535365844895e-9
    for x in (TPSSCReference.form3_point(nβ * (1 + d)) for d in (-1.0e-12, -1.0e-15, 0.0, 1.0e-15, 1.0e-12))
        move = (xb, δ) -> ((xb[1][1], xb[1][2] * (1 + δ)), xb[2], xb[3])
        # The band of section 7: 64 eps of |ε_c^PW(r_s, ζ)| = 0.0283 at this point (the measured |d_σ| is
        # at most 3.5e-21, at the points 1e-12 relative from the switch).
        @test abs(Float64(setprecision(() -> bracket(fb, bx(x)), BigFloat, 256))) <= 64 * eps() * abs(energy_density(lda_c_pw(), x[1]) / sum(x[1]))
        @test same_side_ok(bracket, x, move)
    end
    nα = 2 * 1.0e-15 / 2.220446049250313e-16 - 1.0e-15
    for d in (-100, -2, -1, 0, 1, 2, 100)
        na = nα + d * eps(nα)
        σ = 0.1 * na^(8 / 3)
        x = ((na, 0.0), (σ, 0.0, 0.0), (2 * TPSSCReference.tauw(na, σ), 0.0))
        move = (xb, δ) -> ((xb[1][1] * (1 + δ), xb[1][2]), xb[2], xb[3])
        @test same_side_ok(share, x, move)
    end
end

# The PBE correlation that tpss_c holds, at its thresholds (n_thr = 1e-15, below pbe_c's own 1e-12),
# and the single channel ε_σ at ζ = 1 (φ = 2^(−1/3)), each at the seeds tpss_c gives them, at
# orders 0 to 4 against 512-bit BigFloat. `held_pbe_points` are densities from n_thr to 1e3 with
# t² from the σ floor to about 1e4; polarized, the channels at ζ = 0.5 and at a raised empty one.
@testmodule TPSSCHeld begin
    using PureXC
    using PureTaylor: derivatives
    densities() = (1.0e-15, 3.0e-15, 1.0e-12, 1.0e-6, 1.0, 1.0e3)
    tscale(n) = PureXC._pbe_t_scale(n, 1.0)
    restricted_points() = [(n, σ) for n in densities() for σ in (1.0e-40, tscale(n), 1.0e4 * tscale(n))]
    polarized_points() = [
        [((0.75n, 0.25n), (σ, σ / 3, σ / 9), ()) for n in densities() for σ in (1.0e-40, tscale(n))];
        [((n, 0.0), (σ, 0.0, 0.0), ()) for n in densities() for σ in (1.0e-40, tscale(n))]
    ]

    # Every derivative of ε_σ = `_tpss_c_channel` at (n, σ) in Float64 against BigFloat, at the
    # seeds of the restricted tpss_c (n, and σ at min(t-scale, 8nτ) with τ = τ_unif(n)).
    function channel_ok(K, n, σ)
        f, fb = tpss_c(), tpss_c(BigFloat)
        s = PureXC._seed_scales(f, Val(K), n, σ, PureXC._tau_size(n))[1:2]
        d = derivatives(PureXC._tpss_c_channel(f.pbe, PureXC._seed(Val(K), (n, σ), s)...), map(inv, s))
        db = setprecision(BigFloat, 512) do
            sb = map(big, s)
            derivatives(PureXC._tpss_c_channel(fb.pbe, PureXC._seed(Val(K), (big(n), big(σ)), sb)...), map(inv, sb))
        end
        # An exact value beyond floatmax(Float64) rounds to the infinity of its sign.
        entry_ok(a, b) = iszero(b) ? iszero(a) :
            abs(b) > floatmax(Float64) ? isinf(a) && sign(a) == sign(b) : abs(a - b) <= 1.0e-6 * abs(b)
        ok = all(((a, b),) -> entry_ok(a, b), zip(d, db))
        ok || println("tpss_c channel K = ", K, " at ", (n, σ))
        return ok
    end
end

@testitem "tpss_c held PBE and single channel at orders 0 to 3" setup = [TPSSCHeld, PerEntry] begin
    pbe = tpss_c().pbe
    for K in 0:3
        for (n, σ) in TPSSCHeld.restricted_points()
            @test PerEntry.entries_ok(pbe, Val(K), n, σ)
            @test TPSSCHeld.channel_ok(K, n, σ)
        end
        for (ρ, σ, _) in TPSSCHeld.polarized_points()
            @test PerEntry.entries_ok(pbe, Val(K), ρ, σ)
        end
    end
end

@testitem "tpss_c held PBE and single channel at order 4" tags = [:sweep] setup = [TPSSCHeld, PerEntry] begin
    pbe = tpss_c().pbe
    for K in 4:4
        for (n, σ) in TPSSCHeld.restricted_points()
            @test PerEntry.entries_ok(pbe, Val(K), n, σ)
            @test TPSSCHeld.channel_ok(K, n, σ)
        end
        for (ρ, σ, _) in TPSSCHeld.polarized_points()
            @test PerEntry.entries_ok(pbe, Val(K), ρ, σ)
        end
    end
end

@testitem "tpss_c in Float32" setup = [TPSSCReference, PerEntry] begin
    f = tpss_c(Float32)
    t = f.thresholds
    @test (t.density, t.sigma_floor, t.zeta, f.tau_threshold) == (1.0f-15, floatmin(Float32), eps(Float32), 1.0f-20)
    @test iszero(PureXC._float32_max_order(typeof(f)))
    # In pure Float32 the order-1 vsigma_αβ entry at this grid point (large gradient, ζ = 0.95)
    # exceeds its bound, so orders from 1 are evaluated in Float64.
    x = ((9.75f0, 0.25f0), (66227.695f0, 500.74908f0, 3.786175f0), (1051.8862f0, 2.3452785f0))
    @test !PerEntry.entries_ok(f, Val(1), x...; got = PureXC._derivatives_at(f, Val(1), x...), in_float32 = true)
    @test PerEntry.entries_ok(f, Val(1), x...)
end

@testitem "tpss_c constructor, types and errors" begin
    f = tpss_c()
    @test f isa PureXC.TPSSCorrelation{Float64}
    @test (f.β, f.d, f.C0) == (0.06672455060314922, 2.8, (0.53, 0.87, 0.5, 2.26))
    @test f.pbe.thresholds === f.thresholds
    @test family(f) === :mgga && kind(f) === :correlation
    @test typeof(xc_derivatives(tpss_c(Float32), Val(2), 0.3f0, 0.02f0, 0.5f0).v2tau2) === Float32
    @test typeof(xc_derivatives(f, Val(2), (0.3, 0.1), (0.02, 0.005, 0.01), (0.1, 0.05)).v2tau2) === NTuple{3, Float64}
    @test_throws "xc: TPSS correlation needs a number type that is not a Taylor" PureXC.TPSSCorrelation{PureXC.Taylor{1, 1, 1, Float64, 2}}(f.β, f.d, f.C0, f.pbe, f.thresholds, f.tau_threshold)
    @test_throws "xc: TPSS correlation needs pbe.β == β" PureXC.TPSSCorrelation{Float64}(0.07, f.d, f.C0, f.pbe, f.thresholds, f.tau_threshold)
    @test_throws "xc: TPSS correlation parameters must be finite" PureXC.TPSSCorrelation{Float64}(f.β, Inf, f.C0, f.pbe, f.thresholds, f.tau_threshold)
    @test_throws "xc: a meta-GGA takes (ρ, σ, τ)" xc_derivatives(f, Val(1), 0.3, 0.02)
end

@testitem "tpss_c xc_derivatives allocates nothing" tags = [:checks] begin
    using StrictModeTest
    f = tpss_c()
    xc_derivatives(f, Val(2), (0.2, 0.1), (0.01, 0.002, 0.005), (0.25, 0.15))
    @test (@test_noalloc xc_derivatives(f, Val(2), (0.2, 0.1), (0.01, 0.002, 0.005), (0.25, 0.15))) isa NamedTuple
    xc_derivatives(f, Val(2), 0.3, 0.02, 0.5)
    @test (@test_noalloc xc_derivatives(f, Val(2), 0.3, 0.02, 0.5)) isa NamedTuple
end

# σ_αβ above √(σ_αα·σ_ββ) by the rounding that the input check accepts: the outputs are those of the
# formula (in BigFloat) with σ_αβ at that bound, and the numerator of ξ² is never below its smallest value
# for real gradients. At the point x the polynomial v²σ_αα − 2uvσ_αβ + u²σ_ββ is negative, which would give
# h = −0.73 evaluated in Float64 (order 2) and −23 in Float32 (order 0), where h is 5.62. The reference
# values are those of the formula in 300-bit BigFloat.
@testitem "tpss_c σ_αβ above its bound" tags = [:exhaustive] begin
    f = tpss_c(Float32)
    x = ((1.5985694f-14, 1.8971581f-15), (9.1645816f-27, 1.0878016f-27, 1.2911799f-28), (7.166237f-14, 8.5073296f-15))
    @test big(x[2][2])^2 > big(x[2][1]) * big(x[2][3])
    # One rounding of σ_αβ or of the square roots moves 1/h⁴ by about 1e-4 here.
    @test isapprox(xc_derivatives(f, Val(0), x...).e, -6.299239217651947e-37; rtol = 1.0e-3)
    r = xc_derivatives(f, Val(2), x...)
    want = (-3.642162418162286e29, 6.137863969477114e30, -2.585920792543606e31, -1.034368317018269e32, 4.3578589415262085e32, -1.8359934504746205e33)
    @test all(isapprox.(r.v2sigma2, want; rtol = 1.0e-3))
end

# The same against BigFloat at every entry of orders 0 to 2, and parallel gradients at ordinary and very
# low densities.
@testitem "tpss_c parallel spin gradients" setup = [TPSSCReference] begin
    using .TPSSCReference: flatvalues, relmax
    held(x) = (r = sqrt(big(x[2][1]) * big(x[2][3])); (big.(x[1]), (big(x[2][1]), min(big(x[2][2]), r), big(x[2][3])), big.(x[3])))
    exact(k, x) = flatvalues(setprecision(() -> xc_derivatives(tpss_c(BigFloat), k, held(x)...), BigFloat, 512))
    x = ((1.5985694f-14, 1.8971581f-15), (9.1645816f-27, 1.0878016f-27, 1.2911799f-28), (7.166237f-14, 8.5073296f-15))
    for k in (Val(0), Val(1), Val(2))
        @test relmax(flatvalues(xc_derivatives(tpss_c(Float32), k, x...)), exact(k, x)) <= 1.0e-3
    end
    # Parallel gradients with (∇n/n)_α = (∇n/n)_β, so that h = 1, at a reduced gradient where one rounding of
    # the polynomial moves h by about 100.
    for T in (Float64, Float32), n in T.((0.3, 1.0e-6, 2.0e-14)), c in T.((1, 0.7, 0.119)), j in 1:4
        g = 10 / sqrt(eps(T)) * n^(T(4) / 3)
        σa, σb = g^2, (c * g)^2
        s = T(sqrt(big(σa) * big(σb)))
        y = ((n, c * n), (σa, s * (1 + j * eps(T)), σb), (σa / (4 * n), σb / (4 * c * n)))
        @test isapprox(xc_derivatives(tpss_c(T), Val(0), y...).e, exact(Val(0), y)[1]; rtol = 1.0e-3)
    end
end
