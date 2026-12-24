# Reference rows of the specs `lda/lda_c_vwn.md` and `lda/lda_c_vwn_rpa.md`, section 9 (Libxc 7.0.0,
# Float64), and the values of their section 7 "Libxc behavior". Restricted rows give n; polarized
# rows give (n_α, n_β) and vrho = (vrho_α, vrho_β).
@testmodule VWNReference begin
    using PureXC

    const LDA_C_VWN = (
        (1.0e-6, -0.004776617504447305, -0.006099907725695198),
        (0.01, -0.03764519026217142, -0.043872656447393646),
        (1.0, -0.07159261230679065, -0.07993838317598562),
        (100.0, -0.11301442446340147, -0.12252175682861077),
        ((0.3, 0.1), -0.05860760392319547, (-0.05437210195976216, -0.10075852665532384)),
        ((1.0, 0.001), -0.03762232362129812, (-0.04161137140727368, -0.2947279587896851)),
        ((0.02, 0.02), -0.04680330250167332, (-0.05377456255525131, -0.05377456255525131)),
    )
    const LDA_C_VWN_RPA = (
        (1.0e-6, -0.010510874800029109, -0.012896077586517136),
        (0.01, -0.05432784470416504, -0.061518688829304884),
        (1.0, -0.09180042256628694, -0.10073503003852727),
        (100.0, -0.13531633761173414, -0.14516026568379956),
        ((0.3, 0.1), -0.07728746718255505, (-0.07183228315208591, -0.12482662894704173)),
        ((1.0, 0.001), -0.05886451739800653, (-0.06349340892271982, -0.25621347215312806)),
        ((0.02, 0.02), -0.06473377930801925, (-0.07254290660067866, -0.07254290660067866)),
    )

    # Section 7, per functional: zk and vrho at restricted n = 1e-15 (rule 1); zk and the vrho of
    # each channel at n_α = n_β raised to n_thr, and the restricted zk and vrho at n = 2e-15
    # (rule 2); zk, vrho and v2rho2_ββ at (0.01, 0) (rule 2); v2rho2_ββ at (1000, 1e-14), where the
    # factor of rule 3 is replaced. `nothing` where the spec gives no separate value.
    const RULES = (
        (
            lda_c_vwn,
            (-6.612341540047719e-6, -8.805361364698803e-6),
            (-8.320759377966028e-6, -1.1078660914903146e-5),
            (-8.320759377966028e-6, -1.1078660914903153e-5),
            (-0.020257212941601675, (-0.023402935927117185, -0.1561121068833735), 1.7396689385198042e9),
            2.607058904398076e-3,
        ),
        (
            lda_c_vwn_rpa,
            (-2.3270135514450338e-5, -3.089386385883721e-5),
            (-2.9195856813075863e-5, -3.8741063933347305e-5),
            nothing,
            (-0.037812512273832484, (-0.04199891709799348, -0.14873414519029726), 1.6523606907975738e9),
            7.104124177958655e-5,
        ),
    )

    const BUILDS = (lda_c_vwn, lda_c_vwn_rpa)

    reldiff(got::Real, want::Real) = abs(got - want) / abs(want)
    reldiff(got::Tuple, want::Tuple) = maximum(map(reldiff, got, want))
end

# Oracle: the specs' Libxc 7.0.0 reference rows, orders 0 and 1. Tolerance (a): 1e-6 relative, the
# user's floor; each spec measured the difference of its equations in BigFloat from these rows at
# ≤ 2.1e-15, and these outputs differ from them by at most 2.4e-15 (lda_c_vwn) and 2.2e-15
# (lda_c_vwn_rpa). The polarized rows discriminate the ζ form: with and without the spin stiffness the
# forms differ there by 8.6e-4 to 3.4e-2 (spec lda_c_vwn_rpa, (E4)).
@testitem "reference values of the VWN functionals" setup = [VWNReference] begin
    using .VWNReference: LDA_C_VWN, LDA_C_VWN_RPA, reldiff
    for (build, rows) in ((lda_c_vwn, LDA_C_VWN), (lda_c_vwn_rpa, LDA_C_VWN_RPA))
        f = build()
        for (ρ, zk, vrho) in rows
            r = xc_derivatives(f, Val(1), ρ)
            n = ρ isa Tuple ? ρ[1] + ρ[2] : ρ
            @test reldiff(r.e / n, zk) <= 1.0e-6
            @test reldiff(r.vrho, vrho) <= 1.0e-6
            # Exact: the value is formed by the same operations at every order.
            @test energy_density(f, ρ) == r.e
        end
    end
end

# Spec lda_c_vwn and lda_c_vwn_rpa, section 5.
@testitem "VWN constants" begin
    P, F, α = lda_c_vwn().sets
    PR, FR = lda_c_vwn_rpa().sets
    # Exact: each printed decimal rounded once to Float64.
    printed = (
        (P, ("0.0310907", "-0.10498", "3.72744", "12.9352")),
        (F, ("0.01554535", "-0.32500", "7.06042", "18.0578")),
        (α, (nothing, "-0.00475840", "1.13107", "13.0045")),
        (PR, ("0.0310907", "-0.409286", "13.0720", "42.7198")),
        (FR, ("0.01554535", "-0.743294", "20.1231", "101.578")),
    )
    sets32 = (lda_c_vwn(Float32).sets..., lda_c_vwn_rpa(Float32).sets...)
    for (k, (set, decimals)) in enumerate(printed), i in 1:4
        isnothing(decimals[i]) && continue
        @test set[i] == parse(Float64, decimals[i])
        @test sets32[k][i] == parse(Float32, decimals[i])
    end
    # Exact: A of set α is −1/(6π²) rounded once from BigFloat.
    @test α[1] == Float64(-1 / (6 * big(π)^2))
    @test lda_c_vwn(Float32).sets[3][1] == Float32(-1 / (6 * big(π)^2))
    # Exact: f''(0) is the exact value rounded once.
    @test lda_c_vwn().fz20 == PureXC._fz20_exact(Float64)
    @test lda_c_vwn(Float32).fz20 == PureXC._fz20_exact(Float32)
    @test lda_c_vwn(BigFloat).fz20 == 4 / (9 * (cbrt(big(2)) - 1))
    # Q and X(x₀) against the spec's derived values. Tolerance (a): half a unit in the last printed
    # digit.
    Qs = (6.15199081975908, 4.730926909560113, 7.123108917818118, 0.0448998886412873, 1.171685277708993)
    Qdigits = (14, 15, 15, 16, 15)
    Xs = (12.5549141492, 15.8687885, 12.99914055888256, 37.537128437796, 87.173106479036)
    Xdigits = (10, 7, 14, 12, 12)
    for (k, set) in enumerate((P, F, α, PR, FR))
        @test abs(set[5] - Qs[k]) <= 0.5 * exp10(-Qdigits[k])
        X = set[3] * set[2] / set[6]
        @test abs(X - Xs[k]) <= 0.5 * exp10(-Xdigits[k])
        # Exact: Q and b·x₀/X(x₀) are formed in 256-bit BigFloat from the decimals and rounded
        # once.
        A, x₀, b, c = k == 3 ? (-1 / (6 * big(π)^2), map(s -> parse(BigFloat, s), printed[k][2][2:4])...) :
            map(s -> parse(BigFloat, s), printed[k][2])
        @test set[5] == Float64(sqrt(4c - b^2))
        @test set[6] == Float64(b * x₀ / (x₀^2 + b * x₀ + c))
        @test PureXC._vwn_sets(Float32)[k] == map(Float32, PureXC._VWN_BIG[k])
        @test PureXC._vwn_sets(BigFloat)[k] == PureXC._VWN_BIG[k]
    end
    for build in (lda_c_vwn, lda_c_vwn_rpa)
        t = build().thresholds
        @test t.density == 1.0e-15
        @test t.zeta == 2.220446049250313e-16
        @test build(Float32).thresholds.zeta == eps(Float32)
        @test kind(build()) == :correlation
        @test family(build()) == :lda
    end
end

# Oracle: the "Fit" row of [VWN] Table 6, α_c at r_s = 1, 2, 5: 79.4, 60.1, 38.0 mRy, half that in
# millihartree. Tolerance (a): 0.05 mRy, half the table's last printed digit.
@testitem "VWN spin-stiffness fit against [VWN] Table 6" begin
    α = lda_c_vwn().sets[3]
    for (rs, mRy) in ((1.0, 79.4), (2.0, 60.1), (5.0, 38.0))
        @test abs(PureXC._vwn_G(sqrt(rs), α) - mRy * 1.0e-3 / 2) <= 0.05e-3 / 2
    end
end

# Spec section 7, "Libxc behavior", of each functional. Oracle: the spec's values. Tolerance (a):
# 1e-6 relative, the user's floor.
@testitem "VWN thresholds rule" setup = [VWNReference, PerEntry] begin
    using .VWNReference: RULES, reldiff
    for (build, at_thr, raised, restricted2, (zk, vrho, v2ββ), replaced) in RULES
        f = build()
        # Rule 1: n < n_thr (strict) is cut off.
        for ρ in (0.999e-15, (0.4995e-15, 0.4995e-15), (0.999e-15, 0.0))
            @test all(x -> all(iszero, x), values(xc_derivatives(f, Val(3), ρ)))
        end
        r = xc_derivatives(f, Val(1), 1.0e-15)
        @test reldiff(r.e / 1.0e-15, at_thr[1]) <= 1.0e-6
        @test reldiff(r.vrho, at_thr[2]) <= 1.0e-6
        # Restricted input is not raised: n from 1.001e-15 to 2.001e-15 gives distinct values.
        zks = [xc_derivatives(f, Val(0), n).e / n for n in (1.0e-15, 1.001e-15, 1.999e-15, 2.0e-15, 2.001e-15)]
        @test allunique(zks)
        @test allunique([xc_derivatives(f, Val(1), n).vrho for n in (1.0e-15, 1.001e-15, 1.999e-15, 2.0e-15, 2.001e-15)])
        # Rule 2: both channels raised to n_thr give the restricted values at n = 2e-15.
        ref = xc_derivatives(f, Val(2), (1.0e-15, 1.0e-15))
        res = xc_derivatives(f, Val(1), 2.0e-15)
        isnothing(restricted2) || @test reldiff(res.e / 2.0e-15, restricted2[1]) <= 1.0e-6
        isnothing(restricted2) || @test reldiff(res.vrho, restricted2[2]) <= 1.0e-6
        for x in (0.5e-15, 0.5005e-15, 0.9995e-15, 1.0e-15)
            r = xc_derivatives(f, Val(2), (x, x))
            @test reldiff(r.e / 2x, raised[1]) <= 1.0e-6
            @test reldiff(r.vrho, (raised[2], raised[2])) <= 1.0e-6
            @test reldiff(r.e / 2x, res.e / 2.0e-15) <= 1.0e-6
            @test reldiff(r.vrho, (res.vrho, res.vrho)) <= 1.0e-6
            # e = n·ε_c with the caller's n and the same ε_c. Bound (b): e/n carries one rounding of
            # the product and one of the quotient on each side, 4 roundings of eps/2.
            @test abs(r.e / 2x - ref.e / 2.0e-15) <= 2 * eps() * abs(ref.e / 2.0e-15)
            # Exact: the same raised densities, seeded at the same scale.
            for name in keys(ref)[2:end]
                @test getfield(r, name) == getfield(ref, name)
            end
        end
        # Rule 2 with one channel at or below n_thr: bit-identical derivatives through order 2.
        ref = xc_derivatives(f, Val(2), (0.01, 0.0))
        # v2rho2_ββ: oracle `exact_spec`, tolerance (a) 1e-6, not Libxc. Libxc forms 1 − ζ from
        # the rounded ζ, and its value is 5.33e-4 relative from the exact one (measured) for
        # lda_c_vwn (1.7396689385198042e9) and for lda_c_vwn_rpa (1.6523606907975738e9).
        exact_ββ = PerEntry.exact_entry(f, Val(2), ((0.01, 0.0),), :v2rho2, 3)
        @test isapprox(reldiff(v2ββ, exact_ββ), 5.33e-4; rtol = 0.01)
        for ρβ in (0.0, 0.5e-15, 1.0e-15)
            n = 0.01 + ρβ
            r = xc_derivatives(f, Val(2), (0.01, ρβ))
            @test reldiff(r.e / n, zk) <= 1.0e-6
            @test reldiff(r.vrho, vrho) <= 1.0e-6
            @test reldiff(r.v2rho2[3], exact_ββ) <= 1.0e-6
            # Bound (b) as above.
            @test abs(r.e / n - ref.e / 0.01) <= 2 * eps() * abs(zk)
            for name in keys(ref)[2:end]
                @test getfield(r, name) == getfield(ref, name)
            end
        end
        r = xc_derivatives(f, Val(2), (0.01, 1.5e-15))
        @test r.vrho != ref.vrho && r.v2rho2 != ref.v2rho2
        # Rule 3, decided on u₋ = 2n_β/n_r of the raised channels: at n_α = 1000, u₋ is below ε_ζ
        # for n_β = 1e-14, 1e-13 and 1.1e-13 (factor replaced) and above it for 1.2e-13 (kept);
        # exact: the u₋ values of the spec, formed by the same two roundings. The rounded 1 − ζ is
        # ε_ζ at 1e-13, where Libxc keeps the factor (v2rho2_ββ 4.680e6 for lda_c_vwn and 4.633e6
        # for lda_c_vwn_rpa, spec section 7).
        @test 1 - (1000 - 1.0e-13) / (1000 + 1.0e-13) == f.thresholds.zeta
        @test 2 * 1.1e-13 / (1000 + 1.1e-13) == 2.1999999999999998e-16 < f.thresholds.zeta
        @test 2 * 1.2e-13 / (1000 + 1.2e-13) == 2.3999999999999996e-16 > f.thresholds.zeta
        # Factor kept: only the qualitative effect is checked, as the specs state.
        large = xc_derivatives(f, Val(2), (1000.0, 1.2e-13)).v2rho2[3]
        small = xc_derivatives(f, Val(2), (1000.0, 1.0e-14)).v2rho2[3]
        @test isfinite(large) && large > 1.0e6 && large > 1.0e8 * abs(small)
        for b in (1.0e-13, 1.1e-13)
            r = xc_derivatives(f, Val(2), (1000.0, b)).v2rho2[3]
            @test isfinite(r) && abs(r) < 1
        end
        # Factor replaced: oracle the spec's value, tolerance (a) 1e-6.
        @test reldiff(small, replaced) <= 1.0e-6
    end
end

# Rule 3 decided on u₋ = 2n_β/n_r at the switch: at n_α = 1000, u₋ is about 1%
# below ε_ζ at n_β = 1.1e-13 (factor replaced) and 8% above it at 1.2e-13 (kept), far from the
# few ulps within which the rounded u₋ and the exact one can fall on different sides. Every entry
# at orders 0 to 3 is finite and within the per-entry bound (`entries_ok`, 1e-6 relative, the
# user's floor) of `exact_spec`, which applies the same rule in BigFloat.
@testitem "VWN ζ-factor decided on the channels" setup = [PerEntry] begin
    using .PerEntry: entries_ok
    for f in (lda_c_vwn(), lda_c_vwn_rpa()), b in (1.1e-13, 1.2e-13), K in 0:3
        r = xc_derivatives(f, Val(K), (1000.0, b))
        @test all(x -> all(isfinite, x), values(r))
        @test entries_ok(f, Val(K), (1000.0, b); got = r)
    end
end

# Spec lda_c_vwn_rpa, (E4): ε_c = ε_RPA^P + (ε_RPA^F − ε_RPA^P) f(ζ), with no spin stiffness, at the
# five probe points of the spec. Oracle: (E1)–(E5) written here from the spec in 256-bit BigFloat,
# with the printed decimals parsed as BigFloat, Base's log and atan, and vrho by ForwardDiff;
# independent of the package's code. Bound (b): `point_bound` of LDAReference at order 1, 3400 eps
# (1 ± ζ is formed from the channels). Largest measured: 2.7 eps (e) and 5.6 eps (vrho),
# at (1, 0.001).
@testitem "VWN-RPA spin interpolation without spin stiffness" setup = [LDAReference] begin
    using ForwardDiff
    using .LDAReference: point_bound
    p(s) = parse(BigFloat, s)
    setP = (p("0.0310907"), p("-0.409286"), p("13.0720"), p("42.7198"))
    setF = (p("0.01554535"), p("-0.743294"), p("20.1231"), p("101.578"))
    function G(x, (A, x₀, b, c))
        X(t) = t^2 + b * t + c
        Q = sqrt(4c - b^2)
        at = atan(Q / (2x + b))
        return A * (log(x^2 / X(x)) + 2b / Q * at - b * x₀ / X(x₀) * (log((x - x₀)^2 / X(x)) + 2(b + 2x₀) / Q * at))
    end
    function e(ρ)
        n = ρ[1] + ρ[2]
        ζ = (ρ[1] - ρ[2]) / n
        x = sqrt(cbrt(3 / (4 * big(π) * n)))
        f = (cbrt(1 + ζ)^4 + cbrt(1 - ζ)^4 - 2) / (cbrt(big(16)) - 2)
        return n * (G(x, setP) + (G(x, setF) - G(x, setP)) * f)
    end
    g = lda_c_vwn_rpa()
    for ρ in ((0.3, 0.1), (1.0, 0.001), (0.02, 0.01), (1.0e-4, 3.0e-5), (50.0, 10.0))
        r = xc_derivatives(g, Val(1), ρ)
        wb = [big(ρ[1]), big(ρ[2])]
        w0 = e(wb)
        w1 = ForwardDiff.gradient(e, wb)
        tol = point_bound(g, ρ, Float64, 1) * eps()
        @test abs(r.e - w0) <= tol * abs(w0)
        @test maximum(abs.([r.vrho...] .- w1)) <= tol * maximum(abs, w1)
    end
end

# Restricted and polarized at the density threshold and just above it, orders 0
# to 3. Oracle: `oracle`, the same functional converted exactly to 256-bit BigFloat (`exact_big`),
# or above `_float32_max_order` in Float32 the default functional. Bound (b): `point_bound`.
@testitem "VWN near the density threshold agrees with BigFloat" setup = [LDAReference] begin
    using .LDAReference: exact_big, error_eps, oracle, point_bound, zeta_tie
    for build in (lda_c_vwn, lda_c_vwn_rpa), T in (Float64, Float32), K in 0:3
        g = build(T)
        gb = oracle(g, T, K)
        for n in T.((1.0e-15, 1.0e-13, 1.0e-10)), x in (n, (n / 2, n / 2), (n, zero(T)), (zero(T), n))
            zeta_tie(g, x) && continue
            err = error_eps(xc_derivatives(g, Val(K), x), xc_derivatives(gb, Val(K), map(big, x)), T)
            @test err <= point_bound(g, x, T, K)
        end
    end
end

# The specs' grid at order 3. Oracle: the functional built for BigFloat (256 bits), on the same
# Float64 inputs converted exactly. Bound (b) c·eps·N, relative to the largest BigFloat entry of the
# same output, with N counted as in "LDA functionals agree with BigFloat", on the longest path,
# polarized lda_c_vwn:
# - 97 series operations, each at most 20 roundings: ζ and n_r (5), r_s (2), √r_s (1), the three
#   fits (E1) (22 each: X (3), 2x + b (2), b x + c (2), x² (1), (−2x₀ − b) x + x₀² − c (2), the
#   three quotients (3), the negation (1), the two arctangent terms (2), the two sums (2), the
#   factor b·x₀/X(x₀) and the difference (2), A (1)), f(ζ) (E3) (9), ζ⁴ and 1 − ζ⁴ (3), (E4) (8),
#   the change of variables, the product with n_r and the scaling of `derivatives` (3),
#   5 + 2 + 1 + 66 + 9 + 3 + 8 + 3 = 97: 97·20 = 1940;
# - 22 univariate functions (fast_invcbrt, fast_sqrt, per fit three inverses, a fast_atan and two
#   fast_log1p, two fast_cbrt in (E3)), each K = 3 Horner steps of a series product: 22·3·20 = 1320;
# - the scalar kernels of those 22 functions, within 2 ulps = 4 roundings each: 88.
# N = 1940 + 1320 + 88 = 3348, rounded up to 3400; c = 1. lda_c_vwn_rpa has two fits and no spin
# stiffness, fewer operations. The parameters of `build(BigFloat)` are the 256-bit values, those of
# `build()` their Float64 roundings, which moves each fit by at most a few eps relative. Largest
# measured: 48 eps (lda_c_vwn_rpa, v3rho3, polarized).
#
# The count assumes no cancellation. G of (E1) is formed without the cancellation of its terms of
# order 1/x at large x = r_s^(1/2) (`_vwn_G`), so its error does not grow with x. The grid here has
# n ≥ 1e-6, so x ≤ 7.9. Every point at which the tests apply this bound has n ≥ n_thr = 1e-15, so
# x ≤ 249. The largest x is in "VWN near the density threshold agrees with BigFloat", where the
# largest error measured under this bound is 41 eps (Float64: lda_c_vwn, order 2, at
# (1e-13, 0)) and 23 eps(Float32) (lda_c_vwn, order 2, at (0, 1e-13)).
@testitem "VWN functionals agree with BigFloat" setup = [LDAReference] begin
    using .LDAReference: GRID_N, GRID_POLARIZED, scaled_error
    tol = 3400 * eps(Float64)
    worst = Ref(0.0)
    for build in (lda_c_vwn, lda_c_vwn_rpa)
        f, fbig = build(), build(BigFloat)
        for ρ in Iterators.flatten((GRID_N, GRID_POLARIZED))
            got = xc_derivatives(f, Val(3), ρ)
            want = xc_derivatives(fbig, Val(3), map(big, ρ))
            @test keys(got) == keys(want)
            for name in keys(want)
                err = scaled_error(getfield(got, name), getfield(want, name))
                worst[] = max(worst[], err)
                @test err <= tol
            end
        end
    end
    @test 0 < worst[] <= tol
end

# A nearly empty channel next to a large one, as in "LDA functionals at uneven splits", orders 1
# to 3. Oracle: `oracle`. Bounds: `point_bound`, with an infinity required exactly where the
# BigFloat entry exceeds floatmax(T).
@testitem "VWN functionals at uneven splits" setup = [LDAReference] begin
    using .LDAReference: exact_big, error_eps, oracle, point_bound, zeta_tie
    for T in (Float32, Float64), K in 1:3, build in (lda_c_vwn, lda_c_vwn_rpa)
        g = build(T)
        gb = oracle(g, T, K)
        P = exponent(PureXC._lda_density_max(T, Val(K)))
        for p in unique([0:8:P; 5; P]), ρβ in (2.0e-15, 1.0e-6, 1.0), flip in (false, true)
            x = (ldexp(one(T), p), T(ρβ))
            x = flip ? reverse(x) : x
            zeta_tie(g, x) && continue
            err = error_eps(xc_derivatives(g, Val(K), x), xc_derivatives(gb, Val(K), big.(x)), T)
            @test err <= point_bound(g, x, T, K)
        end
    end
end

# Orders 0 to 4 at the splits of `order_sweep` of LDAReference, for 2^p ≤ n_max with
# p ∈ 0:16:P, p = 5 and p = P. Oracle: `oracle`. Bounds: `point_bound`, with an infinity of the
# right sign required exactly where the BigFloat entry exceeds floatmax(T).
@testitem "VWN functionals at orders 0 to 3" setup = [LDAReference] begin
    using .LDAReference: order_sweep
    order_sweep(0:3, (e, b) -> (@test e <= b); builds = (lda_c_vwn, lda_c_vwn_rpa))
end

# Order 4 of the sweep above. Runs only with PUREXC_SWEEP=1.
@testitem "VWN functionals at order 4" tags = [:sweep] setup = [LDAReference] begin
    using .LDAReference: order_sweep
    order_sweep(4:4, (e, b) -> (@test e <= b); builds = (lda_c_vwn, lda_c_vwn_rpa))
end

# The domain limit n_max of an LDA applies to VWN.
@testitem "VWN at the domain limit" begin
    for T in (Float32, Float64), K in 0:4, build in (lda_c_vwn, lda_c_vwn_rpa)
        f = build(T)
        n = PureXC._lda_density_max(T, Val(K))
        @test all(x -> all(isfinite, x), values(xc_derivatives(f, Val(K), (n / 2, n / 2))))
        for ρ in (nextfloat(n), (nextfloat(n), zero(T)), (n / 2, n))
            @test_throws "xc: total density" xc_derivatives(f, Val(K), ρ)
        end
    end
end

# A fully polarized point gives finite values at every order, equal to those with the empty channel
# at n_thr.
@testitem "fully polarized VWN points" begin
    for f in (lda_c_vwn(), lda_c_vwn_rpa()), K in 0:4, ρ in ((0.3, 0.0), (0.0, 0.3), (1.0e-6, 0.0))
        r = xc_derivatives(f, Val(K), ρ)
        @test all(x -> all(isfinite, x), values(r))
        # Oracle: the channel at n_thr. The derivatives are exact: the same raised densities with the
        # same seed scales. Bound (b) for e = n·ε_c, which uses the caller's n: it changes by
        # n_thr/n ≤ 1e-9, plus two roundings.
        floor = map(x -> iszero(x) ? 1.0e-15 : x, ρ)
        w = xc_derivatives(f, Val(K), floor)
        @test abs(r.e - w.e) <= (1.0e-9 + 2 * eps()) * abs(w.e)
        for name in keys(r)[2:end]
            @test getfield(r, name) == getfield(w, name)
        end
    end
end

@testitem "zero densities give exact VWN zeros" begin
    for build in (lda_c_vwn, lda_c_vwn_rpa), T in (Float32, Float64), K in 0:4
        f = build(T)
        for ρ in (zero(T), -zero(T), (zero(T), zero(T)), (-zero(T), zero(T)), (-zero(T), -zero(T)))
            @test all(x -> all(iszero, x), values(xc_derivatives(f, Val(K), ρ)))
        end
    end
end

@testitem "VWN result types" begin
    for build in (lda_c_vwn, lda_c_vwn_rpa)
        r = @inferred xc_derivatives(build(Float32), Val(3), (0.3f0, 0.1f0))
        @test all(x -> x isa Tuple{Vararg{Float32}}, values(r)[2:end]) && r.e isa Float32
        @test (@inferred xc_derivatives(build(Float32), Val(2), 0.3f0)).v2rho2 isa Float32
        @test (@inferred xc_derivatives(build(), Val(2), 0.3f0)).v2rho2 isa Float64
        @test (@inferred xc_derivatives(build(Float32), Val(1), (0.3, 0.1))).vrho isa NTuple{2, Float64}
        @test (@inferred energy_density(build(BigFloat), (big(0.3), big(0.1)))) isa BigFloat
    end
end

@testitem "VWN functionals allocate nothing" tags = [:checks] begin
    using StrictModeTest
    for T in (Float32, Float64), build in (lda_c_vwn, lda_c_vwn_rpa)
        f = build(T)
        ρ, ρp = T(0.3), (T(0.3), T(0.1))
        xc_derivatives(f, Val(2), ρ)
        xc_derivatives(f, Val(2), ρp)
        # @test_noalloc throws a StrictViolation unless AllocCheck proves the call allocation-free.
        @test (@test_noalloc xc_derivatives(f, Val(2), ρ)) isa NamedTuple
        @test (@test_noalloc xc_derivatives(f, Val(2), ρp)) isa NamedTuple
    end
    # Float32 at the last order evaluated in Float32 and the first evaluated in Float64. Exact: the
    # measured orders of `_float32_max_order`.
    for build in (lda_c_vwn, lda_c_vwn_rpa), ρ in (0.3f0, (0.3f0, 0.1f0))
        f = build(Float32)
        k32 = PureXC._float32_max_order(typeof(f))
        @test k32 == 2
        for K in (k32, k32 + 1)
            xc_derivatives(f, Val(K), ρ)
            @test (@test_noalloc xc_derivatives(f, Val(K), ρ)) isa NamedTuple
        end
        E = PureXC._evaluation_type
        @test (E(f, Float32, Val(k32)), E(f, Float32, Val(k32 + 1))) === (Float32, Float64)
    end
end

# The VWN types, like `PW92Correlation`, have one number type for their parameters and thresholds,
# so a Taylor parameter makes the thresholds Taylor numbers (see #8). Restricted, the plain density
# promotes to the Taylor type, and the series cut of G (`_vwn_series_cut`, eps(T)^(1/(2M))) has no
# method for a Taylor T; polarized, raising a plain density pair to such a threshold has no method.
# The item pins both refusals and their messages.
@testitem "VWN with a Taylor parameter is refused" begin
    using PureTaylor
    for f0 in (lda_c_vwn(), lda_c_vwn_rpa())
        A = variable(Val(1), Val(1), Val(1), f0.sets[1][1])
        S = typeof(A)
        series(x) = S((x, zero(x)))
        sets = map(p -> map(series, p), f0.sets)
        sets = Base.setindex(sets, Base.setindex(sets[1], A, 1), 1)
        t = f0.thresholds
        thr = PureXC.Thresholds{S}(map(series, (t.density, t.sigma, t.zeta, t.sigma_floor))...)
        f = f0 isa PureXC.VWNCorrelation ? PureXC.VWNCorrelation{S}(sets, series(f0.fz20), thr) : PureXC.VWNRPACorrelation{S}(sets, thr)
        @test_throws MethodError energy_density(f, 0.3)
        @test_throws r"no method matching eps\(::Type\{(PureTaylor\.)?Taylor\{" energy_density(f, 0.3)
        @test_throws r"no method matching _raise\(::Tuple\{Float64, Float64\}, ::(PureTaylor\.)?Taylor\{" energy_density(f, (0.2, 0.1))
        @test_throws "xc: xc_derivatives needs a functional whose number type is not a Taylor" xc_derivatives(f, Val(1), 0.3)
    end
end

# The seed scales, as for PW92 ("seed scales of the LDA functionals"). Exact: each scale is a
# maximum, a minimum or a sum of the given numbers.
@testitem "seed scales of the VWN functionals" begin
    for f in (lda_c_vwn(), lda_c_vwn_rpa())
        @test PureXC._seed_scales(f, Val(2), (0.25, 0.0)) == (0.25 + 1.0e-15, 2.0e-15)
        @test PureXC._seed_scales(f, Val(1), 0.5) == (0.5,)
    end
end

# Per-entry accuracy at the reproducer points; oracle and bounds as in "lda_x: per-entry accuracy
# at the reproducer points" (`lda_tests.jl`). A `@test_broken` names the cause of its failure.
@testitem "lda_c_vwn: per-entry accuracy at the reproducer points" setup = [PerEntry] begin
    using .PerEntry: entries_ok, exact_entry, agrees, control_inputs, widened_ok
    f = lda_c_vwn()
    # Full polarization with the empty channel raised: 1 − ζ is u₋ = 2n_thr/n_r.
    @test entries_ok(f, Val(2), (1.0, 0.0))
    @test agrees(7.3751253989052022e8, exact_entry(f, Val(2), ((1.0, 0.0),), :v2rho2, 3), 17)
    @test entries_ok(f, Val(2), (0.01, 0.0))
    @test agrees(1.7387418291245089e9, exact_entry(f, Val(2), ((0.01, 0.0),), :v2rho2, 3), 17)
    g = lda_c_vwn(Float32)
    # Near full polarization in Float32.
    @test entries_ok(g, Val(1), (1.0f0, 1.0f-6))
    @test agrees(-0.3156021, exact_entry(g, Val(1), ((1.0f0, 1.0f-6),), :vrho, 2), 8)
    # Above `_float32_max_order` the default constants in Float64: within `float32_bound`, and every
    # entry within `WIDENED_BOUND`.
    @test entries_ok(g, Val(3), (1.1345487f-10, 3.781829f-11))
    @test widened_ok(g, Val(3), (1.1345487f-10, 3.781829f-11))
    @test agrees(5.5497935350235078e13, exact_entry(g, Val(3), ((1.1345487f-10, 3.781829f-11),), :v3rho3, 3), 17)
    # Low density in Float32, x = r_s^(1/2) = 170, r_s = (3/(4πn))^(1/3), within `float32_bound`.
    # Bound (c): the largest entry error measured is 1.22 eps(Float32) (vrho), the bound 12
    # eps(Float32). G of (E1) evaluated as printed, whose terms of order 1/x cancel at large x, has
    # errors far above it here: 145 to 702 eps(Float32) in G alone for the three sets.
    @test entries_ok(g, Val(1), 1.0f-14)
    @test agrees(-1.4178808327534204e-19, exact_entry(g, Val(1), (1.0f-14,), :e), 17)
    @test all(<=(12 * eps(Float32)), values(PerEntry.entry_errors(g, Val(1), 1.0f-14)))
    # Near full polarization at large n, at `_float32_max_order` in pure Float32: within
    # `float32_bound`.
    @test entries_ok(g, Val(2), (1.0f10, 1.0f4))
    for T in (Float64, Float32), x in control_inputs(lda_c_vwn(T), T)
        @test entries_ok(lda_c_vwn(T), Val(3), x...)
    end
end

@testitem "lda_c_vwn_rpa: per-entry accuracy at the reproducer points" setup = [PerEntry] begin
    using .PerEntry: entries_ok, exact_entry, agrees, control_inputs
    f = lda_c_vwn_rpa()
    # Full polarization with the empty channel raised: 1 − ζ is u₋ = 2n_thr/n_r.
    @test entries_ok(f, Val(3), (1.0, 0.0))
    @test agrees(7.1392675380589795e8, exact_entry(f, Val(3), ((1.0, 0.0),), :v2rho2, 3), 17)
    @test agrees(-4.7595116919525347e23, exact_entry(f, Val(3), ((1.0, 0.0),), :v3rho3, 4), 17)
    g = lda_c_vwn_rpa(Float32)
    # Near full polarization in Float32.
    @test entries_ok(g, Val(2), (1.0f0, 1.0f-6))
    @test agrees(713.93873236675313, exact_entry(g, Val(2), ((1.0f0, 1.0f-6),), :v2rho2, 3), 17)
    # Float32 with the empty channel raised to n_thr: 1 − ζ formed from the rounded ζ would be
    # 3·2^−24, against the exact 2n_β/n, which is more than 20% larger; u₋ is formed from the
    # channels.
    @test entries_ok(g, Val(2), (8.92f-9, 0.0f0))
    nβ = g.thresholds.density
    @test 1 - (8.92f-9 - nβ) / (8.92f-9 + nβ) == 3 * 2.0f0^-24
    @test 2 * big(nβ) / (big(8.92f-9) + big(nβ)) > 1.2 * 3 * big(2.0)^-24
    # At low density ε_F − ε_P of (E4) is a difference of nearly equal terms (`eps_difference`):
    # within `float32_bound`, with κ = (|ε_P| + |ε_F|)/|ε_F − ε_P|.
    @test entries_ok(g, Val(1), (1.0f-8, 1.0f-13))
    @test entries_ok(g, Val(1), (1.0f-8, 1.0f-11))
    @test PerEntry.eps_difference(g, (1.0f-8, 1.0f-13)) > 100
    # Low density in Float32, x = r_s^(1/2) = 249, r_s = (3/(4πn))^(1/3), within `float32_bound`.
    # Bound (c): the largest entry error measured is 1.34 eps(Float32) (vrho), the bound 14
    # eps(Float32). G of (E1) evaluated as printed, whose terms of order 1/x cancel at large x, has
    # errors far above it here: 480 and 99 eps(Float32) in G alone for the two sets. Order 2 is
    # `_float32_max_order`, so the pure Float32 evaluation `_derivatives_at` is the default call.
    g2 = PureXC._derivatives_at(g, Val(2), 1.0f-15)
    @test entries_ok(g, Val(2), 1.0f-15; got = g2, in_float32 = true)
    @test all(<=(14 * eps(Float32)), values(PerEntry.entry_errors(g, Val(2), 1.0f-15; got = g2)))
    @test entries_ok(g, Val(2), 1.0f-15)
    @test agrees(-1.0099757879382807e10, exact_entry(g, Val(2), (1.0f-15,), :v2rho2), 17)
    for T in (Float64, Float32), x in control_inputs(lda_c_vwn_rpa(T), T)
        @test entries_ok(lda_c_vwn_rpa(T), Val(3), x...)
    end
end

# In Float32 and Float64 the RPA sets take g(y) = y − atan(y) of `_vwn_G_value` from its series
# alone, which holds for Q/b at most the Float64 series cut; other sets are refused there, and in
# other types every set is accepted. Exact: Q/b of the printed sets, 0.0034 and 0.058.
@testitem "VWN-RPA sets with a large Q/b are refused in Float32 and Float64" begin
    for T in (Float32, Float64)
        f = lda_c_vwn_rpa(T)
        @test all(s -> s[5] / s[3] < T(0.06), f.sets)
        bad = Base.setindex(f.sets, Base.setindex(f.sets[1], f.sets[1][3] / 2, 5), 1)
        @test_throws "xc: VWNRPACorrelation{$T} needs Q ≤ 0.10511205190671431·b in each parameter set" PureXC.VWNRPACorrelation{T}(bad, f.thresholds)
    end
    g = lda_c_vwn_rpa(BigFloat)
    bad = Base.setindex(g.sets, Base.setindex(g.sets[1], g.sets[1][3] / 2, 5), 1)
    @test PureXC.VWNRPACorrelation{BigFloat}(bad, g.thresholds).sets === bad
end

# h(p) = atanh(p) − p and g(y) = y − atan(y) of `_vwn_G_value` by their series, on 2001 points from
# 1e-3 to the series cut, where the truncation is largest. Oracle: atanh and atan in 256-bit
# BigFloat. Bound (b) c·eps(T)·N, relative, c = 1: z² and z³ (3 roundings), 8 Horner steps of a
# product, a sum and a rounded coefficient (24), the last product (1): N = 28. Largest measured:
# 1.59 eps(T) (Float32, g) and 1.57 eps(T) (Float64, h).
@testitem "VWN series kernels agree with BigFloat up to the series cut" begin
    for T in (Float32, Float64)
        cut = PureXC._vwn_series_cut(T)
        # Exact: the stored cut is eps(T)^(1/(2M)) as Julia rounds it.
        @test cut == eps(T)^inv(T(2 * PureXC._VWN_SERIES_TERMS))
        for z in range(T(1.0e-3), cut; length = 2001)
            hb, gb = atanh(big(z)) - big(z), big(z) - atan(big(z))
            @test abs(PureXC._atanh_excess(z) - hb) <= 28 * eps(T) * hb
            @test abs(PureXC._atan_deficit(z) - gb) <= 28 * eps(T) * gb
        end
    end
end

# h(p) = atanh(p) − p of `_vwn_G_value` above the series cut (`_vwn_hp`), at the p = (b x + c)/(x² +
# X) of the five parameter sets for 4001 values of x = r_s^(1/2) log-spaced over [0.01, 250] and
# rounded to Float32. Identity: the halvings of `_vwn_halvings`, the form of `_vwn_hp` in number
# types other than Float32 and Float64, with h(t₃) taken exactly equal atanh(p) − p, in 512-bit
# BigFloat on the scalar x and on the series of x at order 3; bound (c), largest measured 1.1e-148
# relative, bound 1e-147. Rounding: `_vwn_hp` in Float64 and Float32, which is `_vwn_h`, against
# atanh(p) − p in 512 bits at the same rounded constants; bound (c), largest measured 4.2
# eps(Float64) and 5.15 eps(Float32) relative, bound 73 (the direct difference reaches 414 and 25).
@testitem "VWN h(p) above the series cut agrees with BigFloat" begin
    using PureTaylor: PureTaylor, fast_log1p
    parts(x, s) = (X = x * (x + s[3]) + s[4]; n = s[3] * x + s[4]; (X, n, n * inv(x * x + X)))
    xs = unique(Float32.(exp.(range(log(0.01), log(250.0); length = 4001))))
    setprecision(BigFloat, 512) do
        for s in PureXC._VWN_BIG, x in xs
            sb = map(BigFloat, s)
            X, n, p = parts(big(x), sb)
            m, t3 = PureXC._vwn_halvings(big(x), X, n, p)
            @test abs(m + 8 * (atanh(t3) - t3) - (atanh(p) - p)) <= 1.0e-147 * (atanh(p) - p)
            xt = PureTaylor.variable(Val(1), Val(3), Val(1), big(x), one(BigFloat))
            Xt, nt, pt = parts(xt, sb)
            mt, t3t = PureXC._vwn_halvings(xt, Xt, nt, pt)
            lhs = mt + 8 * (fast_log1p(2t3t / (1 - t3t)) / 2 - t3t)
            rhs = fast_log1p(nt / (xt * xt)) / 2 - pt
            for j in 0:3
                c = PureTaylor.coefficient(rhs, (j,))
                @test abs(PureTaylor.coefficient(lhs, (j,)) - c) <= 1.0e-147 * abs(c)
            end
        end
        for T in (Float64, Float32), s in PureXC._VWN_BIG
            sT = map(T, s)
            sb = map(BigFloat, sT)
            for x in xs
                X, n, p = parts(T(x), sT)
                p <= PureXC._vwn_series_cut(T) && continue
                _, _, pb = parts(big(T(x)), sb)
                hb = atanh(pb) - pb
                @test abs(PureXC._vwn_hp(T(x), X, n, p) - hb) <= 73 * eps(T) * hb
            end
        end
    end
end

# h(q) = atanh(q) − q of `_vwn_G_value` (`_vwn_hq`, in Float64 and Float32 the kernel `_vwn_h`), at
# the q = (β x + c − x₀²)/(X + D) of the five parameter sets for 4001 values of x = r_s^(1/2)
# log-spaced over [0.01, 250] and rounded to Float32 (q from 0.0023 to 0.99997). Oracle: atanh(q) − q
# in 512-bit BigFloat at the same rounded constants. Bound (c): largest measured 7.66 eps(Float64)
# and 6.01 eps(Float32) relative; tolerance 77 and 61.
@testitem "VWN h(q) agrees with BigFloat" begin
    function parts(x, s)
        A, x₀, b, c = s
        X = x * (x + b) + c
        d = x - x₀
        nq = (b + 2x₀) * x + (c - x₀ * x₀)
        return X, d, nq, nq * inv(X + d * d)
    end
    xs = unique(Float32.(exp.(range(log(0.01), log(250.0); length = 4001))))
    setprecision(BigFloat, 512) do
        for (T, tol) in ((Float64, 77), (Float32, 61)), s in PureXC._VWN_BIG
            sT = map(T, s)
            sb = map(BigFloat, sT)
            for x in xs
                X, d, nq, q = parts(T(x), sT)
                qb = parts(big(T(x)), sb)[4]
                hb = atanh(qb) - qb
                @test abs(PureXC._vwn_hq(X, d, nq, q) - hb) <= tol * eps(T) * hb
            end
        end
    end
end

# h(z) = atanh(z) − z by `_vwn_h` at z = n/(n + 2m), X = n + m, across the switches of its integer
# e = log₂(X/m) rounded: X/m from 2^(j + 0.35) to 2^(j + 0.65), j = 0 to 6, 3001 points each, for
# m = 1 and 0.37 (and 1234.5 and 3e-5 at even j): both sides of the switch from K = 1 (e ≤ 1,
# z ≤ 1/2) to K = 4 (e = 2), of the switches of h(a) from its rounded values at e = 2, 3, 4 to its
# form in ln2 from e = 5, and of every other change of K up to e = 7. Oracle: atanh(z) − z at
# z = n/(n + 2m) from the rounded n and m, in 512-bit BigFloat. Bound (c): largest measured 3.50
# eps(Float64) and 3.45 eps(Float32) relative, both at e = 0; tolerance 35.
@testitem "VWN h(z) agrees with BigFloat across the switches of e" begin
    setprecision(BigFloat, 512) do
        for T in (Float64, Float32)
            I = PureXC._vwn_int(T)
            p = Base.significand_bits(T)
            es = Set{Int}()
            for m in T.((1.0, 0.37, 1234.5, 3.0e-5)), j in 0:6, f in range(-0.15, 0.15; length = 3001)
                (m == 1 || m == T(0.37) || iseven(j)) || continue
                n = T(m * (2.0^(j + 0.5 + f) - 1))
                X = n + m
                z = n / (n + 2m)
                zb = big(n) / (big(n) + 2 * big(m))
                hb = atanh(zb) - zb
                push!(es, (reinterpret(I, X) - reinterpret(I, m) + (one(I) << (p - 1))) >> p)
                @test abs(PureXC._vwn_h(z, n, m, X) - hb) <= 35 * eps(T) * hb
            end
            # Every e from 0 to 7 is reached.
            @test es == Set(0:7)
        end
    end
end

# g(y) = y − atan(y) by `_vwn_gy` in Float64 and Float32: on 20001 values of y log-spaced over
# [1e-3, 1e4], and at the 200 floats below and above each center boundary b[i] = tan(c − 0.15) and
# 2001 points over b[i]·[0.98, 1.02], so on both sides of each change of center. Oracle: y − atan(y)
# in 512-bit BigFloat. Bound (c): largest measured 3.73 eps(Float64) and 3.56 eps(Float32) relative,
# both next to the last boundary; tolerance 38 and 36.
@testitem "VWN g(y) agrees with BigFloat across the center boundaries" begin
    setprecision(BigFloat, 512) do
        for (T, tol) in ((Float64, 38), (Float32, 36))
            b = PureXC._VWN_ATAN_CENTERS[T === Float64 ? 1 : 2][1]
            ys = T.(exp.(range(log(1.0e-3), log(1.0e4); length = 20001)))
            for bi in b
                y = bi
                for _ in 1:200
                    push!(ys, y)
                    y = prevfloat(y)
                end
                y = nextfloat(bi)
                for _ in 1:200
                    push!(ys, y)
                    y = nextfloat(y)
                end
                append!(ys, T.(range(Float64(bi) * 0.98, Float64(bi) * 1.02; length = 2001)))
            end
            for y in ys
                gb = big(y) - atan(big(y))
                @test abs(PureXC._vwn_gy(y) - gb) <= tol * eps(T) * gb
            end
        end
    end
end

# n·ε_c − n_α·ε_c^F(n_α) − n_β·ε_c^F(n_β) of VWN, formed without that difference: at order 2 each entry within 1e-10 of itself
# against the plain difference in 512 bits, to channels of 1e-15 of the density.
@testitem "opposite-spin part of VWN without cancellation" tags = [:generated] begin
    using StrictModeTest
    using PureTaylor: variable
    P = PureXC
    function plain(g, a, b)
        n = a + b
        ε = P._eps_c(g, P._seitz_radius(n), (a - b) / n, P.value(2a / n), P.value(2b / n), big(0))
        return n * ε - a * P._ueg_g1(g, a) - b * P._ueg_g1(g, b)
    end
    series(::Type{T}, a, b) where {T} = (variable(Val(2), Val(2), Val(1), T(a)), variable(Val(2), Val(2), Val(2), T(b)))
    εζ = eps()
    f = lda_c_vwn()
    for n in (1.0e-6, 0.1, 1.0e3), u in (1.0e-15, 1.0e-9, 1.0e-3, 0.4, 1.0)
        for (na, nb) in ((n, u * n), (u * n, n))
            a, b = series(Float64, na, nb)
            x = P._ueg_opposite(f, a, b, εζ, P._ueg_g1(f, a), P._ueg_g1(f, b))
            y = setprecision(BigFloat, 512) do
                g, (c, d) = lda_c_vwn(BigFloat), series(BigFloat, na, nb)
                plain(g, c, d)
            end
            @test all(i -> isapprox(x.c[i], y.c[i]; rtol = 1.0e-10), eachindex(x.c))
        end
    end
    V = typeof(series(Float64, 0.1, 0.1)[1])
    fs = test_signatures(Any[(P._ueg_opposite, (typeof(f), V, V, Float64, V, V)), (P._ueg_g1, (typeof(f), V))]; guarantees = (:typestable, :noboxing))
    @test iszero(StrictModeTest.StrictMode.nfailures(fs))
end

# ε_c of PW92 less the energy per particle of the larger channel alone, formed without that difference: at order 2 each entry
# within 1e-10 of itself against the plain difference in 512 bits, to channels of 1e-15 of the density.
@testitem "PW92 less its larger channel without cancellation" tags = [:generated] begin
    using StrictModeTest
    using PureTaylor: variable
    P = PureXC
    series(::Type{T}, a, b) where {T} = (variable(Val(2), Val(2), Val(1), T(a)), variable(Val(2), Val(2), Val(2), T(b)))
    f = lda_c_pw_mod()
    for n in (1.0e-6, 0.1, 1.0e3), u in (1.0e-15, 1.0e-9, 1.0e-3, 0.4, 1.0)
        for (na, nb) in ((n, u * n), (u * n, n))
            a, b = series(Float64, na, nb)
            x = P._component_major_difference(f, P._math_reduced(f.thresholds, a, b, nothing, nothing), P._ueg_g1(f, a), P._ueg_g1(f, b))
            y = setprecision(BigFloat, 512) do
                g, (c, d) = lda_c_pw_mod(BigFloat), series(BigFloat, na, nb)
                m = c + d
                P._eps_c(g, P._seitz_radius(m), (c - d) / m, P.value(2c / m), P.value(2d / m), big(0)) - P._ueg_g1(g, na >= nb ? c : d)
            end
            @test all(i -> isapprox(x.c[i], y.c[i]; rtol = 1.0e-10), eachindex(x.c))
        end
    end
    a, b = series(Float64, 0.1, 0.1)
    V, p = typeof(a), P._math_reduced(f.thresholds, a, b, nothing, nothing)
    fs = test_signatures(Any[(P._component_major_difference, (typeof(f), typeof(p), V, V))]; guarantees = (:typestable, :noboxing))
    @test iszero(StrictModeTest.StrictMode.nfailures(fs))
end
