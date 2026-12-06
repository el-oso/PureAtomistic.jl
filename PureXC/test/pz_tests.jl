# Tests of `lda_c_pz` from the spec `lda/lda_c_pz.md`. Restricted rows give n; polarized rows give
# (n_α, n_β) and vrho = (vrho_α, vrho_β).
@testmodule PZReference begin
    using PureXC
    using ForwardDiff

    # Spec section 9, Libxc 7.0.0, Float64: restricted (n, zk, vrho, v2rho2) and polarized
    # ((n_α, n_β), zk, (vrho_α, vrho_β)).
    const RESTRICTED = (
        (1.0e-6, -0.004747230606994109, -0.006057958308223846, -1634.093900166996),
        (0.01, -0.03798065641004775, -0.044243177290180805, -0.6743334520563179),
        (0.5, -0.06511538878117476, -0.07285255812506462, -0.016879962395499028),
        (1.0, -0.07063780130315682, -0.07882188029638934, -0.008773752553066257),
        (100.0, -0.11267789734650313, -0.1224375657263287, -9.932301039493228e-5),
    )
    const POLARIZED = (
        ((0.3, 0.1), -0.05690052724963389, (-0.05032799481736402, -0.10378608132091072)),
        ((1.0, 0.001), -0.0377118019739312, (-0.04180939806735744, -0.23446712697848815)),
        ((0.02, 0.02), -0.04707519957294791, (-0.05389520265322419, -0.05389520265322419)),
    )

    # The decimals of spec section 5, (γ, β₁, β₂, A, B, C, D), columns U and P.
    const DECIMALS = (
        ("-0.1423", "1.0529", "0.3334", "0.0311", "-0.048", "0.0020", "-0.0116"),
        ("-0.0843", "1.3981", "0.2611", "0.01555", "-0.0269", "0.0007", "-0.0048"),
    )

    reldiff(got::Real, want::Real) = abs(got - want) / abs(want)
    reldiff(got::Tuple, want::Tuple) = maximum(map(reldiff, got, want))

    # ε_c^U of (E1) and (E2), written here from the spec in BigFloat with the decimals parsed, and the
    # restricted e = n ε_c(r_s) with r_s = (3/(4πn))^(1/3); `low` picks (E1). Independent of the
    # package's code.
    function spec_e(n, low)
        γ, β₁, β₂, A, B, C, D = map(s -> parse(BigFloat, s), DECIMALS[1])
        rs = cbrt(3 / (4 * big(π) * n))
        ε = low ? γ / (1 + β₁ * sqrt(rs) + β₂ * rs) : A * log(rs) + B + C * rs * log(rs) + D * rs
        return n * ε
    end
    # (e, vrho, v2rho2) of `spec_e` at the exact n, by nested ForwardDiff on BigFloat.
    function spec_outputs(n, low)
        x = big(n)
        d1(y) = ForwardDiff.derivative(z -> spec_e(z, low), y)
        return (spec_e(x, low), d1(x), ForwardDiff.derivative(d1, x))
    end
end

# Oracle: the spec's Libxc 7.0.0 reference rows, restricted orders 0 to 2 and polarized orders 0 and
# 1. Tolerance (a): 1e-6 relative, the user's floor; the spec measured the difference of (E1)–(E4)
# in BigFloat from these rows at ≤ 2.7e-15.
@testitem "reference values of lda_c_pz" setup = [PZReference] begin
    using .PZReference: RESTRICTED, POLARIZED, reldiff
    f = lda_c_pz()
    for (n, zk, vrho, v2rho2) in RESTRICTED
        r = xc_derivatives(f, Val(2), n)
        @test reldiff(r.e / n, zk) <= 1.0e-6
        @test reldiff(r.vrho, vrho) <= 1.0e-6
        @test reldiff(r.v2rho2, v2rho2) <= 1.0e-6
        # Exact: the value is formed by the same operations at every order.
        @test energy_density(f, n) == r.e
    end
    for (ρ, zk, vrho) in POLARIZED
        r = xc_derivatives(f, Val(1), ρ)
        @test reldiff(r.e / (ρ[1] + ρ[2]), zk) <= 1.0e-6
        @test reldiff(r.vrho, vrho) <= 1.0e-6
        @test energy_density(f, ρ) == r.e
    end
end

# Spec section 5. Exact: each decimal rounded once to the type; 2^(4/3) − 2 rounded once from
# 256-bit BigFloat.
@testitem "PZ81 constants" setup = [PZReference] begin
    using .PZReference: DECIMALS
    for (k, name) in ((1, :U), (2, :P)), i in 1:7
        @test getfield(lda_c_pz(), name)[i] == parse(Float64, DECIMALS[k][i])
        @test getfield(lda_c_pz(Float32), name)[i] == parse(Float32, DECIMALS[k][i])
        @test getfield(lda_c_pz(BigFloat), name)[i] == parse(BigFloat, DECIMALS[k][i])
    end
    d = cbrt(big(16)) - 2
    @test PureXC._pz81_fz_denominator(Float64) == Float64(d)
    @test PureXC._pz81_fz_denominator(Float32) == Float32(d)
    # The Float32 cube root of 16 is one ulp off the rounded exact value.
    @test PureXC._pz81_fz_denominator(Float32) != cbrt(16.0f0) - 2
    @test PureXC._pz81_fz_denominator(BigFloat) == d
    t = lda_c_pz().thresholds
    @test (t.density, t.zeta) == (1.0e-15, 2.220446049250313e-16)
    @test lda_c_pz(Float32).thresholds.zeta == eps(Float32)
    @test lda_c_pz(Float32).thresholds.density == 1.0f-15
    @test kind(lda_c_pz()) == :correlation
    @test family(lda_c_pz()) == :lda
end

# Spec section 7, "Libxc behavior", rules 1 and 2. Oracle: the spec's values, tolerance (a) 1e-6
# relative, the user's floor, except where a line names another.
@testitem "PZ81 thresholds rules 1 and 2" setup = [PZReference, PerEntry] begin
    using .PZReference: reldiff
    f = lda_c_pz()
    zeros_at(K, ρ) = all(x -> all(iszero, x), values(xc_derivatives(f, Val(K), ρ)))
    # Rule 1: the total below n_thr (strict) is cut off; the test is on the total.
    for K in 0:3
        @test zeros_at(K, 0.999e-15)
        @test zeros_at(K, (0.5e-15, 0.4999e-15))
        @test !zeros_at(K, (0.5e-15, 0.5e-15))
    end
    @test reldiff(xc_derivatives(f, Val(0), 1.0e-15).e / 1.0e-15, -6.79374764063833e-6) <= 1.0e-6
    # Rule 2: both channels raised to n_thr. Exact: the derivatives are those at the same raised
    # densities with the same seed scales, through order 2.
    a = xc_derivatives(f, Val(2), (0.5e-15, 0.5e-15))
    b = xc_derivatives(f, Val(2), (1.0e-15, 1.0e-15))
    for name in keys(a)[2:end]
        @test getfield(a, name) == getfield(b, name)
    end
    for (r, n) in ((a, 1.0e-15), (b, 2.0e-15))
        @test reldiff(r.e / n, -8.546375912826414e-6) <= 1.0e-6
        @test reldiff(r.vrho, (-1.1375010053436794e-5, -1.1375010053436794e-5)) <= 1.0e-6
    end
    # One channel at or below n_thr: (0.01, 0) and (0.01, 1e-15) bit-identical through order 2.
    ref = xc_derivatives(f, Val(2), (0.01, 0.0))
    # v2rho2_ββ: oracle `exact_spec` in BigFloat, not Libxc, whose value 1.7549248365245545e9 forms
    # 1 − ζ from the rounded ζ (5.3e-4 relative from the exact value, spec section 7). The exact
    # value agrees with the spec's BigFloat value to its 16 printed digits; bound (b) c·eps·N with
    # c = 1 and N = 1200 of "lda_c_pz agrees with BigFloat".
    exact_ββ = PerEntry.exact_entry(f, Val(2), ((0.01, 0.0),), :v2rho2, 3)
    @test PerEntry.agrees(1.753989596891958e9, exact_ββ, 16)
    @test isapprox(reldiff(1.7549248365245545e9, exact_ββ), 5.3e-4; rtol = 0.02)
    for ρβ in (0.0, 1.0e-15)
        n = 0.01 + ρβ
        r = xc_derivatives(f, Val(2), (0.01, ρβ))
        @test reldiff(r.e / n, -0.020440196132731826) <= 1.0e-6
        @test reldiff(r.vrho[2], -0.13700230938816838) <= 1.0e-6
        @test abs(r.v2rho2[3] - exact_ββ) <= 1200 * eps() * abs(exact_ββ)
        for name in keys(ref)[2:end]
            @test getfield(r, name) == getfield(ref, name)
        end
    end
    r = xc_derivatives(f, Val(2), (0.01, 1.5e-15))
    @test r.vrho != ref.vrho && r.v2rho2 != ref.v2rho2
end

# Spec section 7, rule 3: a factor (1 ± ζ)^(4/3) with u± < ε_ζ, u₋ = 2n_β/n_r of the raised channels,
# is the constant ε_ζ^(4/3). Oracles as each line states.
@testitem "PZ81 thresholds rule 3" setup = [PZReference, PerEntry, LDAReference] begin
    using .PZReference: reldiff
    using .LDAReference: error_eps, exact_big, point_bound
    f = lda_c_pz()
    ε = f.thresholds.zeta
    # n_α = 20 and 100 with n_β = 0 raised: u₋ = 2e-15/n_r is below ε_ζ, the factor is replaced.
    # Oracle: the spec's values at n_α = 100 and `exact_spec` at both, tolerance (a) 1e-6 per entry.
    for nα in (20.0, 100.0)
        @test 2 * 1.0e-15 / (nα + 1.0e-15) < ε
        @test PerEntry.entries_ok(f, Val(2), (nα, 0.0))
    end
    r = xc_derivatives(f, Val(2), (100.0, 0.0))
    @test reldiff(r.vrho[2], -0.41072890472109136) <= 1.0e-6
    @test reldiff(r.v2rho2[3], 4.8252579036227967e-4) <= 1.0e-6
    # (1000, 1e-14), u₋ = 0.09 ε_ζ: Libxc and PureXC replace the factor.
    @test reldiff(xc_derivatives(f, Val(2), (1000.0, 1.0e-14)).v2rho2[3], 7.032203678604744e-5) <= 1.0e-6
    # (1000, 1e-13), u₋ = 0.90 ε_ζ: PureXC replaces the factor where Libxc keeps it
    # (v2rho2_ββ 4.624563013158548e6). Exact: u₋ formed as `_zeta_parts` forms it, and exactly, are
    # both below ε_ζ.
    x = (1000.0, 1.0e-13)
    @test 2 * x[2] / (x[1] + x[2]) < ε && 2 * big(x[2]) / (big(x[1]) + big(x[2])) < ε
    r = xc_derivatives(f, Val(2), x)
    @test abs(r.v2rho2[3]) < 1
    # Oracle: `exact_big`, the same rule in BigFloat; bound (b) `point_bound`.
    for K in 0:3
        @test error_eps(xc_derivatives(f, Val(K), x), xc_derivatives(exact_big(f), Val(K), big.(x)), Float64) <= point_bound(f, x, Float64, K)
    end
end

# Review focus 6 and spec section 7, rule 4: the branch is chosen by r_s ≥ 1 on PureXC's own r_s
# (`_seitz_radius`). From the Float64 value of 3/(4π), stepped one double at a time up (six doubles)
# and down until (E1) is selected, each output of orders 0 to 2 equals (E1) or (E2), whichever that
# r_s selects, written from the spec in BigFloat at the exact n (`spec_outputs`). Bound (b) c·eps·N,
# c = 1, N = 1200 of "lda_c_pz agrees with BigFloat", relative to each output. The two branches
# differ by 5.4e-4 relative there, so the bound tells them apart.
@testitem "PZ81 branch at r_s = 1" setup = [PZReference] begin
    using .PZReference: spec_outputs, reldiff
    f = lda_c_pz()
    n0 = 3 / (4π)
    ns = [nextfloat(n0, i) for i in 0:5]
    while PureXC._seitz_radius(ns[1]) < 1
        pushfirst!(ns, prevfloat(ns[1]))
    end
    branches = Bool[]
    for n in ns
        low = PureXC._seitz_radius(n) >= 1
        push!(branches, low)
        r = xc_derivatives(f, Val(2), n)
        w = spec_outputs(n, low)
        for (g, v) in zip((r.e, r.vrho, r.v2rho2), w)
            @test abs(g - v) <= 1200 * eps() * abs(v)
        end
        # The branch values of spec section 7: (E1) −0.05963206637891296, (E2)
        # −0.05960000000000001. Tolerance (a) 1e-6.
        @test reldiff(r.e / n, low ? -0.05963206637891296 : -0.05960000000000001) <= 1.0e-6
    end
    # Both branches are reached.
    @test any(branches) && !all(branches)
    # `_pz_eps` at r_s = 1 exactly is (E1) and one double below is (E2). Oracle: (E1) and (E2) in
    # BigFloat from the decimals of the set; bound (b) c·eps·N, c = 1, N = 8 (the operations of either
    # form).
    for T in (Float64, Float32)
        g = lda_c_pz(T)
        for set in (g.U, g.P)
            γ, β₁, β₂, A, B, C, D = big.(set)
            @test abs(PureXC._pz_eps(set, one(T)) - γ / (1 + β₁ + β₂)) <= 8 * eps(T) * abs(γ / (1 + β₁ + β₂))
            rs = big(prevfloat(one(T)))
            high = A * log(rs) + B + C * rs * log(rs) + D * rs
            @test abs(PureXC._pz_eps(set, prevfloat(one(T))) - high) <= 8 * eps(T) * abs(high)
        end
    end
end

# The Float32 section of spec section 7. In Float32 n_thr = 1f-15 and ε_ζ = eps(Float32), so rule 3
# replaces the factor of a raised empty channel, u = 2n_thr/n_r, for n_r > 2n_thr/eps(Float32) =
# 1.6777e-8. Oracle: `exact_spec` with the Float32 thresholds; bound (b) `float32_bound`
# (`entries_ok`).
@testitem "PZ81 Float32 rule 3 at its own ε_ζ" setup = [PerEntry] begin
    g = lda_c_pz(Float32)
    for (x, replaced) in (((2.0f-8, 0.0f0), true), ((1.5f-8, 0.0f0), false), ((0.0f0, 2.0f-8), true))
        a, b = max.(x, g.thresholds.density)
        @test (2 * min(a, b) / (a + b) < g.thresholds.zeta) == replaced
        r = xc_derivatives(g, Val(2), x)
        # A kept factor gives v2rho2 of the empty channel near 4e9, a replaced one below 1e5.
        @test (abs(r.v2rho2[x[1] > x[2] ? 3 : 1]) < 1.0e6) == replaced
        for K in 0:2
            @test PerEntry.entries_ok(g, Val(K), x)
        end
    end
end

# In Float32 the branch test r_s ≥ 1 is made on r_s formed in Float32 (`_seitz_radius`): stepping n
# through the Float32 values next to 3/(4π), each zk is that of the branch its own r_s selects.
# Oracle: (E1) and (E2) of `spec_outputs` at the exact Float32 n; bound (b) c·eps(Float32)·N,
# c = 1, N = 8·3·κ of `float32_bound` at order 2 with κ = 1 (no cancellation in ε_c^U).
@testitem "PZ81 Float32 branch on its own r_s" setup = [PZReference] begin
    using .PZReference: spec_outputs
    g = lda_c_pz(Float32)
    branches = Bool[]
    for n in nextfloat.(Float32(3 / (4π)), -3:3)
        low = PureXC._seitz_radius(n) >= 1
        push!(branches, low)
        r = xc_derivatives(g, Val(2), n)
        for (v, w) in zip((r.e, r.vrho, r.v2rho2), spec_outputs(n, low))
            @test abs(v - w) <= 24 * eps(Float32) * abs(w)
        end
    end
    @test any(branches) && !all(branches)
end

# Float32 output range, spec section 7: the largest |v2rho2| over the spec's scan with the Float32
# thresholds is 3.95e9 at (1e-15, 1e-8), and every order-0–2 output is inside Float32's range there.
# Tolerance (a): the spec's three printed digits; per entry `entries_ok`.
@testitem "PZ81 Float32 output range" setup = [PerEntry] begin
    g = lda_c_pz(Float32)
    x = (1.0f-15, 1.0f-8)
    r = xc_derivatives(g, Val(2), x)
    @test all(v -> all(isfinite, v), values(r))
    @test isapprox(maximum(abs, r.v2rho2), 3.95e9; rtol = 5.0e-3)
    for K in 0:2
        @test PerEntry.entries_ok(g, Val(K), x)
    end
end

# Oracle: the same functional built for BigFloat (256 bits), on the same Float64 inputs converted
# exactly, on the specs' LDA grid at order 3. Bound (b) c·eps·N, relative to the largest BigFloat
# entry of the same output, with N counted as in "LDA functionals agree with BigFloat", on the longest
# path, polarized:
# - 43 series operations, each at most 20 roundings: ζ and n_r (5), r_s (2), the two denominators
#   1 + β₁ r_s^(1/2) + β₂ r_s of (E1) (4 each), their product (1), the two numerators (2 each), the
#   two (E2) forms (6 each), f(ζ) (E3) (5: the two factors 1 ± ζ, two sums, the quotient), the
#   difference, product and sum of (E3) (3), the change of variables, the product with n_r and the
#   scaling of `derivatives` (3): 5 + 2 + 8 + 1 + 4 + 12 + 5 + 3 + 3 = 43, 43·20 = 860;
# - 5 univariate functions (fast_invcbrt, fast_sqrt, fast_log, the inverse of the product, the two
#   (1 ± ζ)^(4/3) power series counted as one each, the inverse for ζ being in the 43: 6), each K = 3
#   Horner steps of a series product: 6·3·20 = 360;
# - the scalar kernels of those 6 functions, within 2 ulps = 4 roundings each: 24.
# N = 860 + 360 + 24 = 1244, rounded down to 1200 as no path takes every rounding at its largest
# (largest measured below); c = 1. The grid stays away from r_s = 1 (n = 3/(4π) ≈ 0.239; the nearest
# grid density is 10^(−0.5) ≈ 0.316).
@testitem "lda_c_pz agrees with BigFloat" setup = [LDAReference] begin
    using .LDAReference: GRID_N, GRID_POLARIZED, scaled_error
    tol = 1200 * eps(Float64)
    worst = Ref(0.0)
    f, fbig = lda_c_pz(), lda_c_pz(BigFloat)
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
    @test 0 < worst[] <= tol
end

# Restricted and polarized at the density threshold and just above it, orders 0 to 3. Oracle:
# `oracle` of LDAReference. Bound (b): `point_bound`.
@testitem "lda_c_pz near the density threshold agrees with BigFloat" setup = [LDAReference] begin
    using .LDAReference: error_eps, oracle, point_bound, zeta_tie
    for T in (Float64, Float32), K in 0:3
        g = lda_c_pz(T)
        gb = oracle(g, T, K)
        for n in T.((1.0e-15, 1.0e-13, 1.0e-10)), x in (n, (n / 2, n / 2), (n, zero(T)), (zero(T), n))
            zeta_tie(g, x) && continue
            err = error_eps(xc_derivatives(g, Val(K), x), xc_derivatives(gb, Val(K), map(big, x)), T)
            @test err <= point_bound(g, x, T, K)
        end
    end
end

# A nearly empty channel next to a large one, as in "VWN functionals at uneven splits", orders 1 to 3.
# Oracle: `oracle`. Bounds: `point_bound`, with an infinity required exactly where the BigFloat
# entry exceeds floatmax(T).
@testitem "lda_c_pz at uneven splits" setup = [LDAReference] begin
    using .LDAReference: error_eps, oracle, point_bound, zeta_tie
    for T in (Float32, Float64), K in 1:3
        g = lda_c_pz(T)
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

# Orders 0 to 3 at the splits of `order_sweep` of LDAReference. Oracle: `oracle`. Bounds:
# `point_bound`.
@testitem "lda_c_pz at orders 0 to 3" setup = [LDAReference] begin
    using .LDAReference: order_sweep
    order_sweep(0:3, (e, b) -> (@test e <= b); builds = (lda_c_pz,))
end

# Orders 4 to 10 of the sweep above. Runs only with PUREXC_SWEEP=1.
@testitem "lda_c_pz at orders 4 to 10" tags = [:sweep] setup = [LDAReference] begin
    using .LDAReference: order_sweep
    order_sweep(4:10, (e, b) -> (@test e <= b); builds = (lda_c_pz,))
end

# The domain limit n_max of an LDA applies to lda_c_pz.
@testitem "lda_c_pz at the domain limit" begin
    for T in (Float32, Float64), K in 0:10
        f = lda_c_pz(T)
        n = PureXC._lda_density_max(T, Val(K))
        @test all(x -> all(isfinite, x), values(xc_derivatives(f, Val(K), (n / 2, n / 2))))
        @test all(x -> all(isfinite, x), values(xc_derivatives(f, Val(K), n)))
        for ρ in (nextfloat(n), (nextfloat(n), zero(T)), (n / 2, n))
            @test_throws "xc: total density" xc_derivatives(f, Val(K), ρ)
        end
    end
end

# A fully polarized point gives finite values at every order, equal to those with the empty channel
# at n_thr. The derivatives are exact: the same raised densities with the same seed scales. Bound
# (b) for e = n·ε_c, which uses the caller's n: it changes by n_thr/n ≤ 1e-9, plus two roundings.
@testitem "fully polarized lda_c_pz points" begin
    f = lda_c_pz()
    for K in 0:4, ρ in ((0.3, 0.0), (0.0, 0.3), (1.0e-6, 0.0))
        r = xc_derivatives(f, Val(K), ρ)
        @test all(x -> all(isfinite, x), values(r))
        w = xc_derivatives(f, Val(K), map(x -> iszero(x) ? 1.0e-15 : x, ρ))
        @test abs(r.e - w.e) <= (1.0e-9 + 2 * eps()) * abs(w.e)
        for name in keys(r)[2:end]
            @test getfield(r, name) == getfield(w, name)
        end
    end
end

@testitem "zero densities give exact lda_c_pz zeros" begin
    for T in (Float32, Float64), K in 0:4
        f = lda_c_pz(T)
        for ρ in (zero(T), -zero(T), (zero(T), zero(T)), (-zero(T), zero(T)), (-zero(T), -zero(T)))
            @test all(x -> all(iszero, x), values(xc_derivatives(f, Val(K), ρ)))
        end
    end
end

@testitem "lda_c_pz result types" begin
    r = @inferred xc_derivatives(lda_c_pz(Float32), Val(3), (0.3f0, 0.1f0))
    @test all(x -> x isa Tuple{Vararg{Float32}}, values(r)[2:end]) && r.e isa Float32
    @test (@inferred xc_derivatives(lda_c_pz(Float32), Val(2), 0.3f0)).v2rho2 isa Float32
    @test (@inferred xc_derivatives(lda_c_pz(), Val(2), 0.3f0)).v2rho2 isa Float64
    @test (@inferred xc_derivatives(lda_c_pz(Float32), Val(1), (0.3, 0.1))).vrho isa NTuple{2, Float64}
    @test (@inferred energy_density(lda_c_pz(BigFloat), (big(0.3), big(0.1)))) isa BigFloat
end

@testitem "lda_c_pz allocates nothing" tags = [:checks] begin
    using StrictModeTest
    for T in (Float32, Float64)
        f = lda_c_pz(T)
        ρ, ρp = T(0.3), (T(0.3), T(0.1))
        xc_derivatives(f, Val(2), ρ)
        xc_derivatives(f, Val(2), ρp)
        # @test_noalloc throws a StrictViolation unless AllocCheck proves the call allocation-free.
        @test (@test_noalloc xc_derivatives(f, Val(2), ρ)) isa NamedTuple
        @test (@test_noalloc xc_derivatives(f, Val(2), ρp)) isa NamedTuple
        for x in (fill(T(0.3), 4), repeat([T(0.3), T(0.1)], 1, 4))
            out = xc_outputs(f, Val(2), x)
            xc_evaluate!(out, f, Val(2), x)
            @test (@test_noalloc xc_evaluate!(out, f, Val(2), x)) isa NamedTuple
        end
    end
    # Float32 at the last order evaluated in Float32 and the first evaluated in Float64. Exact: the
    # measured order of `_float32_max_order`.
    f = lda_c_pz(Float32)
    k32 = PureXC._float32_max_order(typeof(f))
    @test k32 == 2
    for ρ in (0.3f0, (0.3f0, 0.1f0)), K in (k32, k32 + 1)
        xc_derivatives(f, Val(K), ρ)
        @test (@test_noalloc xc_derivatives(f, Val(K), ρ)) isa NamedTuple
    end
    E = PureXC._evaluation_type
    @test (E(f, Float32, Val(k32)), E(f, Float32, Val(k32 + 1))) === (Float32, Float64)
end

# `PZ81Correlation`, like `PW92Correlation`, has one number type for its parameters and thresholds,
# so a Taylor parameter makes the thresholds Taylor numbers; `xc_derivatives` refuses such a
# functional, and polarized, raising a plain density pair to a Taylor threshold has no method.
@testitem "lda_c_pz with a Taylor parameter is refused" begin
    using PureTaylor
    f0 = lda_c_pz()
    γ = variable(Val(1), Val(1), Val(1), f0.U[1])
    S = typeof(γ)
    series(x) = S((x, zero(x)))
    U = Base.setindex(map(series, f0.U), γ, 1)
    t = f0.thresholds
    thr = PureXC.Thresholds{S}(map(series, (t.density, t.sigma, t.zeta, t.sigma_floor))...)
    f = PureXC.PZ81Correlation{S}(U, map(series, f0.P), thr)
    @test_throws "xc: xc_derivatives needs a functional whose number type is not a Taylor" xc_derivatives(f, Val(1), 0.3)
    @test_throws r"no method matching _raise\(::Tuple\{Float64, Float64\}, ::(PureTaylor\.)?Taylor\{" energy_density(f, (0.2, 0.1))
end

# The seed scales, as for PW92. Exact: each scale is a maximum, a minimum or a sum of the given
# numbers.
@testitem "seed scales of lda_c_pz" begin
    f = lda_c_pz()
    @test PureXC._seed_scales(f, Val(2), (0.25, 0.0)) == (0.25 + 1.0e-15, 2.0e-15)
    @test PureXC._seed_scales(f, Val(2), (1.0e5, 0.0)) == (1.0e5 + 1.0e-15, (1.0e5 + 1.0e-15) * f.thresholds.zeta)
    @test PureXC._seed_scales(f, Val(1), 0.5) == (0.5,)
end

# A Float32 functional above `_float32_max_order` evaluates `lda_c_pz(Float64)` with its own
# thresholds; other parameters are converted. Exact: copies of the Float64 constants.
@testitem "lda_c_pz widens to its default" begin
    f = lda_c_pz(Float32)
    w = PureXC._widened(f, Float64)
    @test (w.U, w.P) === (lda_c_pz().U, lda_c_pz().P)
    @test w.thresholds == PureXC._thresholds_in(Float64, f.thresholds)
    g = PureXC.PZ81Correlation{Float32}(Base.setindex(f.U, -0.15f0, 1), f.P, f.thresholds)
    @test PureXC._widened(g, Float64).U[1] == Float64(-0.15f0)
    @test PureXC._with_number_type(f, BigFloat).U == big.(f.U)
end

# Per-entry accuracy at the reproducer points; oracle and bounds as in "lda_x: per-entry accuracy
# at the reproducer points" (`lda_tests.jl`).
@testitem "lda_c_pz: per-entry accuracy at the reproducer points" setup = [PerEntry] begin
    using .PerEntry: entries_ok, control_inputs
    f = lda_c_pz()
    # Full polarization with the empty channel raised, kept (n_r < 9.007) and replaced.
    @test entries_ok(f, Val(3), (1.0, 0.0))
    @test entries_ok(f, Val(3), (0.01, 0.0))
    @test entries_ok(f, Val(3), (20.0, 0.0))
    # Near ζ = 0, where the numerator of f(ζ), u₊^(4/3) + u₋^(4/3) − 2, cancels.
    for T in (Float64, Float32)
        @test entries_ok(lda_c_pz(T), Val(2), (T(0.3), T(0.3) * (1 + 4eps(T))))
        @test entries_ok(lda_c_pz(T), Val(2), (T(0.5), T(0.49)))
    end
    g = lda_c_pz(Float32)
    @test entries_ok(g, Val(2), (1.0f0, 1.0f-6))
    @test entries_ok(g, Val(2), (1.0f10, 1.0f4))
    @test entries_ok(g, Val(3), (1.1345487f-10, 3.781829f-11))
    @test entries_ok(g, Val(2), 1.0f-15)
    for T in (Float64, Float32), x in control_inputs(lda_c_pz(T), T)
        @test entries_ok(lda_c_pz(T), Val(3), x...)
    end
end

# Rule 3 is strict on u± formed from the channels (`_zeta_parts`): at (1000, 1.1102230246251567e-13)
# u₋ = 2n_β/n_r rounds to ε_ζ exactly, so the factor is kept and v2rho2_ββ is large (about 4.7e6);
# one double below ε_ζ it is replaced and small. Exact: u₋ as `_zeta_parts` forms it. The mirrored
# point decides u₊ alike.
@testitem "PZ81 ζ-factor kept at u± = ε_ζ" begin
    f = lda_c_pz()
    ε = f.thresholds.zeta
    a, b = 1000.0, 1.1102230246251567e-13
    @test 2 * (b + 0.0) / (a + b) == ε
    @test 2 * (prevfloat(b) + 0.0) / (a + prevfloat(b)) < ε
    @test xc_derivatives(f, Val(2), (a, b)).v2rho2[3] > 1.0e6
    @test xc_derivatives(f, Val(2), (b, a)).v2rho2[1] > 1.0e6
    @test abs(xc_derivatives(f, Val(2), (a, prevfloat(b))).v2rho2[3]) < 1
end
