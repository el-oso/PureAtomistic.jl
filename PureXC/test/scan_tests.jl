# Tests of `scan_x` from the spec `mgga/mgga_x_scan.md`. Restricted rows give (n, σ, τ); polarized
# rows give ((n_α, n_β), (σ_αα, σ_αβ, σ_ββ), (τ_α, τ_β)), and vector fields are tuples in the layout
# of `xc_derivatives`.
@testmodule SCANReference begin
    using PureXC
    using ForwardDiff

    # Spec section 9, Libxc 7.0.0, Float64: restricted (n, σ, τ, (zk, vrho, vsigma, vtau), (v2rho2,
    # v2rhosigma, v2rhotau, v2sigma2, v2sigmatau, v2tau2)).
    const RESTRICTED = (
        (1.0e-6, 1.0e-14, 1.0e-8, (-0.006644322872259911, -0.00896906163331024, 2096.3879136033643, 0.003243647556056122), (-2005.5081371815722, -4.296231913384817e10, 9688.966178846573, 1.4633202123982172e18, 6.871577510547361e10, -756156.1620206746)),
        (0.01, 0.001, 0.02, (-0.144425055838266, -0.20233516431759566, -0.02572325645741388, 0.004988387476565412), (-6.8410423150277575, 1.3093293044227496, -0.07578529302144935, -218.5471434437828, 18.11990294247236, -1.4767405222570082)),
        (0.1, 0.01, 0.0125, (-0.4023654489584495, -0.5297988107081305, -0.07009399246803441, 0.05761572842403406), (-1.9165019694014636, 0.5065718613108614, 0.07401649931903366, 3.142344784268123, -1.9677307402011295, 1.2415644959415388)),
        (1.0, 0.5, 2.0, (-0.7724360622402454, -1.2520350048232527, -0.010686611074762518, 0.07091072098078265), (-0.3924954722275128, 0.017196806731662437, -0.014333581506736416, 0.000407919902150838, -0.0010475655504540596, -0.002371971425875718)),
        (100.0, 1.0e4, 1000.0, (-3.9555743320649834, -5.401645053409506, -1.039244568097085e-5, 0.007819035770267258), (-0.017113740410984256, 1.8808547339451417e-7, -5.651395359715832e-5, 4.853820097456514e-12, -3.0488329804534742e-9, 1.8758113894633023e-6)),
    )
    # Polarized: the point, (zk, vrho, vsigma, vtau) and the order-2 fields of section 9.
    const POLARIZED = (
        (
            ((0.3, 0.1), (0.02, 0.005, 0.01), (0.15, 0.03)),
            (-0.658596371377537, (-0.9855578100848732, -0.6726847412940331), (-0.021586208300964412, 0.0, -0.0793393858411166), (0.04770052993721471, 0.060525360020459995)),
            (
                (-1.0027697942120202, 0.0, -2.410865236430966), (0.14332348838741807, 0.0, 0.0, 0.0, 0.0, 1.1463581840803954),
                (-0.1413290045813895, 0.0, 0.0, -0.27422550060783274), (0.03477721067225569, 0.0, 0.0, 0.0, 0.0, 2.3966581666352753),
                (-0.06428088006983931, 0.0, 0.0, 0.0, 0.0, -1.4552171012698263), (0.11970735332961345, 0.0, 0.9210643884231724),
            ),
        ),
        (
            ((1.0, 0.001), (0.5, 1.0e-4, 1.0e-6), (5.0, 1.0e-3)),
            (-0.9306722395338078, (-1.239015316908391, -0.11072889475326915), (-0.0018073258297296635, 0.0, -0.8274652345126372), (-7.204165578556113e-5, 0.0006909503000891529)),
            (
                (-0.03899100605743951, 0.0, -19.635307915425045), (0.006934178709982396, 0.0, 0.0, 0.0, 0.0, -7799.810512437025),
                (-0.04599116054304009, 0.0, 0.0, 2.11510261849983), (9.621431538353818e-5, 0.0, 0.0, 0.0, 0.0, 3.2518540630500675e6),
                (-0.0005583236029025074, 0.0, 0.0, 0.0, 0.0, 138.89199419229786), (0.005611152707860634, 0.0, -1.6294788218254215),
            ),
        ),
    )

    reldiff(got::Real, want::Real) = iszero(want) ? (iszero(got) ? 0.0 : Inf) : abs(got - want) / abs(want)
    reldiff(got::Tuple, want::Tuple) = maximum(map(reldiff, got, want))
    total(ρ::Real) = ρ
    total(ρ::Tuple) = ρ[1] + ρ[2]
    flat(field) = field isa Tuple ? field : (field,)
    zeros_at(f, K, x...) = all(x -> all(iszero, flat(x)), values(xc_derivatives(f, Val(K), x...)))

    # Section 5 in BigFloat.
    const BIG_PARAMS = (c1 = big"0.667", c2 = big"0.8", d = big"1.24", k1 = big"0.065")

    # F_x(p, α) of (E2)–(E5) with rules 6–9 at the cutoff X, written from the spec independently of
    # the package's code: h_x¹ = 1 + k₁ − k₁/(1 + y/k₁), g_x = 1 − exp(−a₁p^(−1/4)), each branch of f.
    function spec_fx(p, α; c1 = BIG_PARAMS.c1, c2 = BIG_PARAMS.c2, d = BIG_PARAMS.d, k1 = BIG_PARAMS.k1, X = 200)
        μ = big(10) / 81
        b2 = sqrt(big(5913) / 405000)
        b1 = (big(511) / 13500) / (2 * b2)
        b3 = big"0.5"
        b4 = μ^2 / k1 - big(1606) / 18225 - b1^2
        u = abs(b4) * p / μ
        t4 = u > X ? zero(p) : μ * p * (b4 * p / μ) * exp(-u)
        w = b3 * (1 - α)^2
        t3 = w > X ? zero(α) : b2 * (1 - α) * exp(-w)
        y = μ * p + t4 + (b1 * p + t3)^2
        h1 = 1 + k1 - k1 / (1 + y / k1)
        q = α < 1 ? c1 * α / (1 - α) : α > 1 ? c2 / (α - 1) : big(Inf)
        fx = q > X || α == 1 ? zero(α) : α < 1 ? exp(-q) : -d * exp(-q)
        z = big"4.9479" * p^(-big(1) / 4)
        gx = z > X ? one(p) : 1 - exp(-z)
        return (h1 + fx * (big"1.174" - h1)) * gx
    end
    # (E1) at a restricted (n, σ, τ) after rules 3–5.
    function spec_e(n, σ, τ; kw...)
        π2 = big(π)^2
        p = σ / (4 * cbrt(3 * π2)^2 * n^(big(8) / 3))
        α = (τ - σ / (8 * n)) / (3 * cbrt(3 * π2)^2 / 10 * n^(big(5) / 3))
        return -3 * cbrt(3 / big(π)) / 4 * n^(big(4) / 3) * spec_fx(p, α; kw...)
    end
    # (E6) over the seven polarized inputs.
    spec_e(v::AbstractVector) = length(v) == 3 ? spec_e(v[1], v[2], v[3]) :
        (spec_e(2 * v[1], 4 * v[3], 2 * v[6]) + spec_e(2 * v[2], 4 * v[5], 2 * v[7])) / 2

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
    scaled_differences(got, want) = map((a, b) -> Float64(maximum(abs.(big.(a) .- b)) / maximum(abs, b)), map(v -> v isa Real ? [v] : v, got), map(v -> v isa Real ? [v] : v, want))

    # The restricted σ at the density n with reduced gradient s, and τ = τ^W + α·τ_unif, exact.
    sigma_at(n, s) = big(s)^2 * 4 * cbrt(3 * big(π)^2)^2 * big(n)^(big(8) / 3)
    tau_at(n, σ, α) = big(σ) / (8 * big(n)) + big(α) * 3 * cbrt(3 * big(π)^2)^2 / 10 * big(n)^(big(5) / 3)
    # The same for one channel of (E6) at its density nσ.
    channel_sigma(nσ, s) = big(s)^2 * 4 * cbrt(6 * big(π)^2)^2 * big(nσ)^(big(8) / 3)
    channel_tau(nσ, σσ, α) = big(σσ) / (8 * big(nσ)) + big(α) * 3 * cbrt(6 * big(π)^2)^2 / 10 * big(nσ)^(big(5) / 3)
    tau_unif(n) = tau_at(n, 0, 1)

    # The band ends of rule 6 for the default c₁, c₂ at the cutoff X, and Libxc's (section 7, Libxc
    # behavior).
    band(X) = (big(X) / (big(X) + BIG_PARAMS.c1), 1 + BIG_PARAMS.c2 / big(X))
    const LIBXC_BAND = (0.9818308872650648, 1.0220636308242315)

    # The points of the per-entry items, in the type T: restricted at the densities `ns`, the reduced
    # gradients s ∈ {0, 1e-3, 0.3, 1, 10, 100} and α ∈ {0, 0.01, 0.5, 0.97, 1, 1.02, 10, 1e4} (α = 1
    # only at s > 0: at s = 0 it is the uniform gas, "scan_x vtau at the uniform gas"), and a capped
    # point (τ = ½τ^W); polarized at the splits (n/2, n/2), (3n/4, n/4) and (n(1 − 10⁻⁶), 10⁻⁶·n), each
    # channel at the same s and α. A point outside the domain at the order is left out.
    function sweep(T, K, check; ns = (2.5e-15, 1.0e-9, 1.0e-3, 1.0, 1.0e3))
        f = scan_x(T)
        conv(x) = map(y -> y isa Tuple ? map(T, y) : T(y), x)
        fin(x) = all(y -> all(isfinite, flat(y)), x) && PureXC._inputs_ok(f, Val(K), x...)
        for n in ns, s in (0, 1.0e-3, 0.3, 1, 10, 100)
            for α in (0, 0.01, 0.5, 0.97, 1, 1.02, 10, 1.0e4)
                iszero(s) && α == 1 && continue
                σ = sigma_at(n, s)
                x = conv((n, σ, tau_at(n, σ, α)))
                fin(x) && check(f, Val(K), x...)
                for fr in ((big(1) / 2, big(1) / 2), (big(3) / 4, big(1) / 4), (1 - big(1.0e-6), big(1.0e-6)))
                    na, nb = big(n) * fr[1], big(n) * fr[2]
                    sa, sb = channel_sigma(na, s), channel_sigma(nb, s)
                    y = conv(((na, nb), (sa, zero(sa), sb), (channel_tau(na, sa, α), channel_tau(nb, sb, α))))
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

    # The skewed τ splits: polarized τ = (1e-20, 2), (2, 1e-20) and (τ_thr, 1e6·τ_unif(n_β)) at
    # (n_α, n_β) from just above n_thr to 1e3 and at a nearly empty channel, each channel at s = 0.3.
    function skewed(T, K, check)
        f = scan_x(T)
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

    # Points at each band end of rule 6 (X = 200) and of Libxc's band, ×(1 ± 1e-7) and ×(1 ± 1e-9),
    # α = 1 ± 1e-12 and α = 1, and the points midway between the two bands, restricted at n = 1 and
    # s ∈ {0.01, 0.3, 3}, and a polarized point with one channel at each band end.
    function band_points()
        lo, hi = band(200)
        αs = BigFloat[]
        for a in (lo, hi, big(LIBXC_BAND[1]), big(LIBXC_BAND[2])), r in (big(1.0e-7), big(1.0e-9))
            push!(αs, a * (1 - r), a * (1 + r))
        end
        append!(αs, (1 - big(1.0e-12), 1 + big(1.0e-12), big(1), (lo + big(LIBXC_BAND[1])) / 2, (hi + big(LIBXC_BAND[2])) / 2))
        pts = Any[]
        for s in (big"0.01", big"0.3", big(3)), α in αs
            σ = sigma_at(1, s)
            push!(pts, (1.0, Float64(σ), Float64(tau_at(1, σ, α))))
        end
        sa = channel_sigma(big"0.5", big"0.3")
        push!(pts, ((0.5, 0.5), (Float64(sa), 0.0, Float64(sa)), (Float64(channel_tau(big"0.5", sa, lo * (1 - big(1.0e-9)))), Float64(channel_tau(big"0.5", sa, hi * (1 + big(1.0e-9)))))))
        return pts
    end
end

# Oracle: the spec's Libxc 7.0.0 reference rows, restricted and polarized, orders 0 to 2. Tolerance
# (a): 1e-6 relative, the accuracy floor of every entry; the spec measured (E1)–(E6) in BigFloat
# against these rows at ≤ 4.5e-14 (restricted) and ≤ 2.1e-13 (polarized, the weak β channel
# n_β/n = 1e-3 of the second row). The entries that (E6) makes exactly zero are exact zeros.
@testitem "reference values of scan_x" setup = [SCANReference] begin
    using .SCANReference: RESTRICTED, POLARIZED, reldiff, total
    f = scan_x()
    for (n, σ, τ, w1, w2) in RESTRICTED
        r = xc_derivatives(f, Val(2), n, σ, τ)
        @test reldiff((r.e / n, r.vrho, r.vsigma, r.vtau), w1) <= 1.0e-6
        @test reldiff((r.v2rho2, r.v2rhosigma, r.v2rhotau, r.v2sigma2, r.v2sigmatau, r.v2tau2), w2) <= 1.0e-6
        for K in (0, 1)
            @test reldiff(xc_derivatives(f, Val(K), n, σ, τ).e / n, w1[1]) <= 1.0e-6
        end
    end
    for (x, w1, w2) in POLARIZED
        r = xc_derivatives(f, Val(2), x...)
        @test reldiff(r.e / total(x[1]), w1[1]) <= 1.0e-6
        @test all(reldiff.((r.vrho, r.vsigma, r.vtau), w1[2:4]) .<= 1.0e-6)
        @test all(reldiff.((r.v2rho2, r.v2rhosigma, r.v2rhotau, r.v2sigma2, r.v2sigmatau, r.v2tau2), w2) .<= 1.0e-6)
    end
end

# The code in BigFloat against (E1)–(E6) with rules 6–9 written independently from the spec
# (`spec_outputs`, nested ForwardDiff) at 512 bits, orders 0 to 2, at the section-9 rows and at the
# band points of rule 6 and of Libxc's band (`band_points`). Bound (b): 64·2^-256 relative to the
# largest entry of each order (an entry that (E6) makes exactly zero is held to the same absolute
# bound). In Float64 every entry within 1e-6 relative of the spec formula, (a).
@testitem "scan_x in BigFloat equals the spec formula" setup = [SCANReference] begin
    using .SCANReference: RESTRICTED, POLARIZED, flat_outputs, flat_spec, scaled_differences, band_points
    for x in [[(r[1], r[2], r[3]) for r in RESTRICTED]; [p[1] for p in POLARIZED]; band_points()]
        want = flat_spec(x)
        bx = map(y -> y isa Tuple ? big.(y) : big(y), x)
        r = setprecision(() -> xc_derivatives(scan_x(BigFloat), Val(2), bx...), BigFloat, 256)
        @test all(scaled_differences(flat_outputs(r), want) .<= 64 * ldexp(1.0, -256))
        got = flat_outputs(xc_derivatives(scan_x(), Val(2), x...))
        for (a, b) in zip(got, want), (u, v) in zip(a isa Real ? (a,) : a, b isa Real ? (b,) : b)
            @test iszero(v) ? iszero(u) : abs(big(u) - v) <= 1.0e-6 * abs(v)
        end
    end
end

# Section 5: c₁, c₂, d and k₁ are the decimals rounded once to the type; the rational and derived
# constants are their 256-bit BigFloat values rounded once (exact comparisons), and b₂, b₁, b₄ and
# (3/4)(3/π)^(1/3) match the spec's printed digits, (a) to those digits.
@testitem "scan_x constants" setup = [PerEntry] begin
    using .PerEntry: agrees
    for T in (Float64, Float32)
        f = scan_x(T)
        @test (f.c1, f.c2, f.d, f.k1) === map(T, (0.667, 0.8, 1.24, 0.065))
        @test f.tau_threshold === T(1.0e-20)
        exact = setprecision(BigFloat, 256) do
            π2 = big(π)^2
            μ = big(10) / 81
            b2 = sqrt(big(5913) / 405000)
            b1 = (big(511) / 13500) / (2 * b2)
            c4 = big(1606) / 18225 + b1^2
            (
                big"1.174", big"4.9479", μ, b1, b2, big"0.5", μ^2, c4, μ^2 / big"0.065" - c4, 3 * cbrt(3 / big(π)) / 4, 3 * cbrt(6 / big(π)) / 4,
                1 / (4 * cbrt(3 * π2)^2), 1 / (4 * cbrt(6 * π2)^2), 10 / (3 * cbrt(3 * π2)^2), 10 / (3 * cbrt(6 * π2)^2), big(5) / 3,
            )
        end
        @test Tuple(PureXC._scan_x_constants(T)) === map(T, exact)
        @test f.b4 === T(exact[9])
    end
    c = PureXC._scan_x_constants(BigFloat)
    @test agrees(0.12083045973594572, c.b2, 17) && agrees(0.15663207743548518, c.b1, 17) && agrees(0.12183151020599581, c.b4, 17)
    @test agrees(0.7385587663820224, c.cx3, 16)
    b = scan_x(BigFloat)
    @test (b.c1, b.c2, b.d, b.k1) == (big"0.667", big"0.8", big"1.24", big"0.065")
    # b₄ follows k₁ (section 5).
    g = PureXC.SCANExchange{Float64}(0.667, 0.8, 1.24, 0.1, scan_x().thresholds, 1.0e-20)
    @test abs(big(g.b4) - (c.μ2 / big(0.1) - c.c4)) <= 2 * eps() * abs(g.b4)
end

# Per entry (`PerEntry.entries_ok`: 1e-6 relative in Float64, the accuracy floor; `float32_bound` in
# Float32, (b)) over the points of `sweep` and of the skewed τ splits, orders 0 to 3.
@testitem "scan_x per entry at orders 0 to 3" setup = [SCANReference, PerEntry] begin
    using .SCANReference: sweep, skewed
    for T in (Float64, Float32), K in 0:3
        sweep(T, K, (x...) -> (@test PerEntry.entries_ok(x...)))
        skewed(T, K, (x...) -> (@test PerEntry.entries_ok(x...)))
    end
end

# The same at order 4. Run only with PUREXC_SWEEP=1.
@testitem "scan_x per entry at order 4" tags = [:sweep] setup = [SCANReference, PerEntry] begin
    for T in (Float64, Float32)
        SCANReference.sweep(T, 4, (x...) -> (@test PerEntry.entries_ok(x...)))
        SCANReference.skewed(T, 4, (x...) -> (@test PerEntry.entries_ok(x...)))
    end
end

# Per entry at the band points of rule 6 and of Libxc's band (`band_points`), orders 0 to 4, Float64,
# and at the same distances from the Float32 band ends (X = 85) in Float32, to `_float32_max_order`.
@testitem "scan_x per entry near the switching band" setup = [SCANReference, PerEntry] begin
    using .SCANReference: band_points, band, sigma_at, tau_at
    f = scan_x()
    for x in band_points(), K in 0:4
        @test PerEntry.entries_ok(f, Val(K), x...)
    end
    f32 = scan_x(Float32)
    lo, hi = band(85)
    for s in (big"0.01", big"0.3"), α in (lo * (1 - big(1.0e-6)), lo * (1 + big(1.0e-6)), hi * (1 - big(1.0e-6)), hi * (1 + big(1.0e-6)), big(1))
        σ = sigma_at(1, s)
        x = (1.0f0, Float32(σ), Float32(tau_at(1, Float32(σ), α)))
        for K in 0:min(PureXC._float32_max_order(typeof(f32)), 4)
            @test PerEntry.entries_ok(f32, Val(K), x...)
        end
    end
end

# The uniform gas: at σ = 0 and α = 1, f and all its α-derivatives are zero (rule 6) and (1 − α)²
# enters h_x¹ through t₃², so vtau and from order 3 v3tau3 are proportional to α − 1 there, fixed only
# by the rounding of τ against τ_unif(n) (each with condition 5.0e16 in the inputs), and are not
# within 1e-6; `test/scans/scan_x_entry_zeros.jl` measures the zone, |α − 1| below about 2e-10.
# Every other entry is within 1e-6 at orders 0 to 4, and vtau and v3tau3 are within 1e-6 at
# α = 1 + 1e-6.
@testitem "scan_x vtau at the uniform gas" setup = [SCANReference, PerEntry] begin
    using .SCANReference: tau_unif
    using .PerEntry: entries_ok, entry_errors
    f = scan_x()
    x = (1.0, 0.0, Float64(tau_unif(1)))
    for K in 0:4
        @test entries_ok(f, Val(K), x...; except = K >= 3 ? ((:vtau, 1), (:v3tau3, 1)) : ((:vtau, 1),))
    end
    @test_broken entry_errors(f, Val(1), x...).vtau <= 1.0e-6
    @test_broken entry_errors(f, Val(3), x...).v3tau3 <= 1.0e-6
    for K in (1, 3)
        @test entries_ok(f, Val(K), 1.0, 0.0, Float64(tau_unif(1) * (1 + big(1.0e-6))))
    end
end

# ∂e/∂p for each parameter p a Taylor variable (k₁ also through b₄); oracle the same functional in
# BigFloat with the same Taylor{BigFloat} parameter, (b): the coefficient within 100 eps of its own
# value and the value within 4 eps.
@testitem "scan_x parameter gradients" begin
    using PureTaylor
    names = (:c1, :c2, :d, :k1)
    function build(i, v)
        d = scan_x(PureTaylor.value(v) isa BigFloat ? BigFloat : Float64)
        ps = Base.setindex((d.c1, d.c2, d.d, d.k1), v, i)
        return PureXC.SCANExchange{typeof(v)}(ps..., d.thresholds, d.tau_threshold)
    end
    for i in eachindex(names)
        p64 = getfield(scan_x(), names[i])
        f = build(i, variable(Val(1), Val(1), Val(1), p64))
        fb = build(i, variable(Val(1), Val(1), Val(1), big(p64)))
        # Points with α > 1, α < 1 twice, the polarized row (α < 1 in both channels) and a polarized
        # point with α > 1 in both. c₁ enters only where α < 1, c₂ and d only where α > 1: elsewhere
        # the coefficient is exactly zero in both.
        nonzero = 0
        for x in ((0.01, 1.0e-3, 0.02), (1.0, 0.5, 2.0), (0.1, 0.01, 0.05), ((0.3, 0.1), (0.02, 0.005, 0.01), (0.15, 0.03)), ((0.3, 0.1), (0.02, 0.005, 0.01), (0.5, 0.2)))
            e = energy_density(f, x...)
            eb = energy_density(fb, map(y -> y isa Tuple ? big.(y) : big(y), x)...)
            @test e isa Taylor
            d, db = PureTaylor.coefficient(e, (1,)), PureTaylor.coefficient(eb, (1,))
            @test iszero(db) ? iszero(d) : abs(d - db) <= 100 * eps() * abs(db)
            nonzero += !iszero(db)
            @test abs(PureTaylor.value(e) - PureTaylor.value(eb)) <= 4 * eps() * abs(PureTaylor.value(eb))
        end
        @test nonzero >= 2
    end
    @test_throws "xc: xc_derivatives needs a functional whose number type is not a Taylor" xc_derivatives(build(4, variable(Val(1), Val(1), Val(1), 0.065)), Val(1), 0.3, 0.1, 0.2)
end

@testitem "scan_x result types" begin
    x = ((0.3f0, 0.1f0), (0.02f0, 0.005f0, 0.01f0), (0.1f0, 0.05f0))
    r = @inferred xc_derivatives(scan_x(Float32), Val(3), x...)
    @test r.e isa Float32 && all(v -> v isa Tuple{Vararg{Float32}}, values(r)[2:end])
    @test (@inferred xc_derivatives(scan_x(Float32), Val(1), 0.3f0, 0.02f0, 0.1f0)).vtau isa Float32
    @test (@inferred xc_derivatives(scan_x(Float32), Val(2), 0.3f0, 0.02f0, 0.1f0)).v2tau2 isa Float32
    @test (@inferred xc_derivatives(scan_x(), Val(2), 0.3f0, 0.02f0, 0.1f0)).v2tau2 isa Float64
    @test (@inferred energy_density(scan_x(Float32), 0.3f0, 0.02f0, 0.1f0)) isa Float32
    @test (@inferred xc_derivatives(scan_x(BigFloat), Val(2), 0.3, 0.02, 0.1)).v2tau2 isa BigFloat
    @test family(scan_x()) === :mgga && kind(scan_x()) === :exchange
end

# The array call equals the point calls (==), restricted and polarized, at ordinary points and at
# points on both branches of f, near the band, below the g_x cutoff, a capped point and τ at the
# floor.
@testitem "scan_x array call equals the point calls" setup = [SCANReference] begin
    for T in (Float64, Float32), K in 0:3
        f = scan_x(T)
        ρ = T[0.3, 0.01, 1.0, 1.0e-3, 0.1, 1.0e-3, 1.0, 1.0, 1.0]
        σ = T[0.02, 1.0e-3, 1.0e4, 1.0e-30, 1.0e-3, 0.0, 0.5, 1.0e-12, 1.0e-3]
        τ = T[0.1, 0.05, 50.0, 0.0, 0.000625, 5.0, 2.871234, 2.871234, 200.0]
        out = xc_outputs(f, Val(K), ρ, σ, τ)
        xc_evaluate!(out, f, Val(K), ρ, σ, τ)
        for j in eachindex(ρ)
            r = xc_derivatives(f, Val(K), ρ[j], σ[j], τ[j])
            @test all(name -> out[name][1, j] === getfield(r, name), keys(r))
        end
        ρp = T[0.3 1.0 0.1; 0.1 1.0e-6 0.05]
        σp = T[0.02 1.0e4 1.0e-3; 0.005 0 0; 0.01 0 1.0e-3]
        τp = T[0.1 50.0 0.00125; 0.05 0.0 1.0]
        outp = xc_outputs(f, Val(K), ρp, σp, τp)
        xc_evaluate!(outp, f, Val(K), ρp, σp, τp)
        for j in axes(ρp, 2)
            r = xc_derivatives(f, Val(K), (ρp[1, j], ρp[2, j]), (σp[1, j], σp[2, j], σp[3, j]), (τp[1, j], τp[2, j]))
            @test all(name -> Tuple(outp[name][:, j]) === SCANReference.flat(getfield(r, name)), keys(r))
        end
    end
end

@testitem "scan_x widens to its default" begin
    f = scan_x(Float32)
    w = PureXC._widened(f, Float64)
    d = scan_x()
    @test (w.c1, w.c2, w.d, w.k1, w.b4) === (d.c1, d.c2, d.d, d.k1, d.b4)
    @test w.thresholds == PureXC._thresholds_in(Float64, f.thresholds)
    @test w.tau_threshold === Float64(1.0f-20)
    g = PureXC.SCANExchange{Float32}(f.c1, f.c2, f.d, 0.07f0, f.thresholds, f.tau_threshold)
    @test PureXC._widened(g, Float64).k1 == Float64(0.07f0)
end

# The array layer for scan_x, as for tpss_x (`TPSSArrays` of tpss_tests.jl, with scan_x).
@testmodule SCANArrays begin
    using PureXC
    using ..MGGAArrays: MGGAArrays
    functionals(T) = (scan_x(T), XC(((1, scan_x(T)), (0.5, scan_x(T)))))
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

# Equal to the point calls (==) with Array, strided view, OffsetArray and reshaped inputs and
# outputs, both spins, orders 0 to 3, over several blocks of points (209); the output axes follow
# the inputs.
@testitem "scan_x array layer equals the point calls" setup = [MGGAFixtures, MGGAArrays, SCANArrays] begin
    using OffsetArrays
    using .MGGAArrays: agrees
    using .SCANArrays: functionals, inputs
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

# The dense loop (`Array`s) and the checked loop (views of them) agree bit for bit at point counts
# that are not multiples of the vector width times the interleave count.
@testitem "scan_x dense and checked loops agree" setup = [MGGAFixtures, MGGAArrays, SCANArrays] begin
    using .SCANArrays: functionals, inputs
    for T in (Float64, Float32), polarized in (false, true), f in functionals(T), K in 0:2, n in (1, 7, 63, 65, 16385)
        x = inputs(T, n; polarized)
        k = Val(K)
        dense = xc_evaluate!(xc_outputs(f, k, x...), f, k, x...)
        xv = map(a -> view(a, axes(a)...), x)
        @test isequal(dense, xc_evaluate!(xc_outputs(f, k, xv...), f, k, xv...))
    end
end

# An XC of scan_x terms equals its weighted terms: each term evaluated in the evaluation type of the
# XC and the sum rounded once to the result type (exact: 1·a and 0.5·b are exact, then one rounding
# of the sum and one to T).
@testitem "scan_x in an XC" setup = [MGGAFixtures, MGGAArrays, SCANArrays] begin
    using .SCANArrays: inputs
    @test family(XC(((1, scan_x()),))) === :mgga
    for T in (Float64, Float32), polarized in (false, true), K in 0:2
        a = scan_x(T)
        f = XC(((1, a), (0.5, a)))
        S = PureXC._evaluation_type(f, T, Val(K))
        ae = PureXC._functional_in(a, T, S)
        y = inputs(T, 20; polarized)
        out = xc_evaluate!(xc_outputs(f, Val(K), y...), f, Val(K), y...)
        oa = xc_evaluate!(xc_outputs(ae, Val(K), y...), ae, Val(K), y...)
        @test all(n -> out[n] == T.(oa[n] .+ S(0.5) .* oa[n]), keys(out))
    end
end

# Per entry (`PerEntry.entries_ok`) on a seeded sample of the oracle grid (`test/libxc/grid.jl`):
# 250 restricted and 250 polarized points above the thresholds, orders 0 to 2, in Float64 and, at
# the points that stay above the Float32 thresholds and in the domain, in Float32.
@testitem "scan_x per entry on a seeded sample of the oracle grid" setup = [PerEntry] begin
    using Random: Xoshiro
    Base.include(@__MODULE__, joinpath(@__DIR__, "libxc", "grid.jl"))
    to32(p) = map(x -> x isa Tuple ? Float32.(x) : Float32(x), p)
    for (spin, seed) in ((:restricted, 20261214), (:polarized, 20261215))
        f, f32 = scan_x(), scan_x(Float32)
        above = filter(p -> is_above(p, thresholds_of(f)), grid_points(:mgga, spin))
        sample = above[rand(Xoshiro(seed), eachindex(above), 250)]
        for p in sample, K in 0:2
            @test PerEntry.entries_ok(f, Val(K), p...)
            q = to32(p)
            if is_above(q, thresholds_of(f32)) && PureXC._inputs_ok(f32, Val(K), q...)
                @test PerEntry.entries_ok(f32, Val(K), q...)
            end
        end
    end
end

# scan() is scan_x + scan_c with weights 1: each output entry is the sum of the two terms, each
# evaluated in the evaluation type S of the XC at that order (Float64 for Float32 above
# `_float32_max_order`), rounded once to T. Bound (b), per entry: |out − (x + c)| ≤ eps(T)·(|x| + |c|),
# with x + c formed exactly, which covers the rounding of the sum in S and the rounding to T (each
# within eps/2 of |x| + |c|); measured against |x| + |c|, not the result, which exchange and
# correlation of opposite signs can make far smaller. Where both terms are 0 the entry must be 0; where
# x + c is beyond floatmax(T) the entry is the infinity of its sign. floatmin(T) is subtracted from
# each difference: an entry far below it rounds to 0 or a subnormal.
@testitem "scan equals the sum of its terms" setup = [SCANCReference] begin
    @test family(scan()) === :mgga
    @test scan() === XC(((1, scan_x()), (1, scan_c())))
    @test scan(Float32) isa PureXC.XC{Float32}
    flat(v) = v isa Tuple ? v : (v,)
    for T in (Float64, Float32), K in 0:3, x in SCANCReference.points()
        f = scan(T)
        S = PureXC._evaluation_type(f, T, Val(K))
        xt = map(a -> a isa Tuple ? T.(a) : T(a), x)
        xs = map(a -> a isa Tuple ? S.(a) : S(a), xt)
        PureXC._inputs_ok(f, Val(K), xt...) || continue
        out = xc_derivatives(f, Val(K), xt...)
        rx = xc_derivatives(PureXC._functional_in(scan_x(T), T, S), Val(K), xs...)
        rc = xc_derivatives(PureXC._functional_in(scan_c(T), T, S), Val(K), xs...)
        @test keys(out) == keys(rx) == keys(rc)
        ok = true
        for n in keys(out), (g, a, b) in zip(flat(out[n]), flat(rx[n]), flat(rc[n]))
            want, scale = big(a) + big(b), abs(big(a)) + abs(big(b))
            over = abs(want) > floatmax(T)
            good = over ? isinf(g) && sign(g) == sign(want) : max(abs(big(g) - want) - floatmin(T), 0) <= eps(T) * scale
            good || println("scan{", T, "} K = ", K, " ", n, " at ", xt, ": ", g, " against ", Float64(want))
            ok &= good
        end
        @test ok
    end
end

# A Float32 call of scan() is evaluated in Float64 at every order and rounded once
# (`_float32_max_order`), also at points of the accepted domain where a pure Float32 order-0
# evaluation is out of its bound (σ = 1.5e24, τ = 1.9e38).
@testitem "scan evaluates Float32 calls in Float64" begin
    f32 = scan(Float32)
    f64 = PureXC._functional_in(f32, Float32, Float64)
    @test PureXC._float32_max_order(typeof(f32)) == -1
    for x in (
                (1.0f-12, 1.0f10, 1.0f20), (2.0f0, 1.0f3, 5.0f0),
                ((5.0f-16, 5.0f-16), (1.5231511f24, 0.0f0, 1.5231511f24), (1.9039388f38, 1.9039388f38)),
                ((0.3f0, 0.1f0), (0.02f0, 0.005f0, 0.01f0), (0.05f0, 0.02f0)),
            ), K in 0:2
        PureXC._inputs_ok(f32, Val(K), x...) || continue
        got = xc_derivatives(f32, Val(K), x...)
        want = xc_derivatives(f64, Val(K), map(a -> a isa Tuple ? Float64.(a) : Float64(a), x)...)
        for n in keys(got), (g, w) in zip(got[n] isa Tuple ? got[n] : (got[n],), want[n] isa Tuple ? want[n] : (want[n],))
            @test isequal(g, Float32(w))
        end
    end
end
