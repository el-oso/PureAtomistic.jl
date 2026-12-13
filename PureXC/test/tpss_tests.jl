# Tests of `tpss_x` from the spec `mgga/mgga_x_tpss.md`. Restricted rows give (n, σ, τ); polarized
# rows give ((n_α, n_β), (σ_αα, σ_αβ, σ_ββ), (τ_α, τ_β)), and vector fields are tuples in the layout
# of `xc_derivatives`.
@testmodule TPSSReference begin
    using PureXC
    using ForwardDiff

    # Spec section 9, Libxc 7.0.0, Float64: restricted (n, σ, τ, (zk, vrho, vsigma, vtau), (v2rho2,
    # v2rhosigma, v2rhotau, v2sigma2, v2sigmatau, v2tau2)).
    const RESTRICTED = (
        (1.0e-6, 1.0e-14, 2.0e-9, (-0.009315968074692066, -0.008238912494936374, -166520.10955851976, 0.0774473950722437), (-2350.5937857017984, -6.823926993851791e10, 427201.04572504526, 1.269664659031772e19, -1.449334791757849e13, -1.9958269884110007e7)),
        (0.01, 0.001, 0.05, (-0.22825726994550086, -0.1995672045223114, -0.3958396213022526, 9.376923306930966e-5), (14.165722096164657, -79.65204489728285, 0.05070996708404607, 498.33642264435974, -0.05508619610953601, -0.004697514706857614)),
        (1.0, 0.5, 0.3, (-0.7565568218934684, -0.9973104261775326, -0.025902339406592718, 0.04620889905673011), (-0.3403911409750944, 0.011454834888410353, -0.014637561870593977, -0.030905914310199154, 0.12857900680129095, -0.344408160433408)),
        (100.0, 1.0e4, 200.0, (-3.483425934921989, -4.638338170051875, -0.0001008985089845997, 0.006202957765534789), (-0.015450424131050411, -1.8928667804573796e-8, -1.696637312386017e-6, -2.8318782043990468e-9, 6.358228926316947e-7, -5.655979798235456e-5)),
    )
    # Polarized: the point, (zk, vrho, vsigma, vtau) and the order-2 fields of section 9.
    const POLARIZED = (
        (
            ((0.3, 0.1), (0.02, 0.005, 0.01), (0.1, 0.05)),
            (-0.5848454357223708, (-0.8429365291630762, -0.5770300680831014), (-0.04418984708480127, 0.0, -0.1429992157343097), (0.014565419530911962, 0.028907210171050687)),
            (
                (-0.9396605686175941, 0.0, -2.165228452204076), (0.03540125244380407, 0.0, 0.0, 0.0, 0.0, 1.155749781945165),
                (-0.005812435596500538, 0.0, 0.0, -0.07968605990996708), (-0.7876872355153048, 0.0, 0.0, 0.0, 0.0, -8.809217013744647),
                (0.5418564376444602, 0.0, 0.0, 0.0, 0.0, 3.7200371578130453), (-0.1920625150343502, 0.0, -1.2104174592924168),
            ),
        ),
        (
            ((1.0, 0.001), (0.5, 1.0e-4, 1.0e-6), (0.3, 1.0e-3)),
            (-0.9527935536204559, (-1.2571260077836202, -0.10013868491778742), (-0.03134414307036131, 0.0, -16.115039690117378), (0.054797272486535806, 0.000526915694243862)),
            (
                (-0.42628619946602003, 0.0, -84.34321569440766), (0.011287821354429588, 0.0, 0.0, 0.0, 0.0, 18561.168822273452),
                (-0.015612463202185806, 0.0, 0.0, 0.8803223174497318), (-0.0361865885897639, 0.0, 0.0, 0.0, 0.0, 753831.2282700929),
                (0.15750630838480806, 0.0, 0.0, 0.0, 0.0, 549.2004934992143), (-0.4253234109461404, 0.0, -1.512297318917367),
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
    const BIG_PARAMS = (κ = big"0.804", μ = big"0.21951", c = big"1.59096", e = big"1.537", b = big"0.4")

    # (E1)–(E4) as written in the spec, with forms 1 and 2 of section 4 and F_x = 1 + κx/(κ + x),
    # for a restricted (n, σ, τ) already raised and capped; independent of the package's code.
    function spec_e(n, σ, τ; κ = BIG_PARAMS.κ, μ = BIG_PARAMS.μ, c = BIG_PARAMS.c, e = BIG_PARAMS.e, b = BIG_PARAMS.b)
        π2 = big(π)^2
        p = σ / (4 * cbrt(3 * π2)^2 * n^(big(8) / 3))
        τu = 3 * cbrt(3 * π2)^2 / 10 * n^(big(5) / 3)
        z = σ / (8 * n * τ)
        α = (τ - σ / (8 * n)) / τu
        qb = 9 * (α - 1) / (20 * sqrt(1 + b * α * (α - 1))) + 2 * p / 3
        root = p * sqrt((1 + (τu / τ)^2) / 2)
        x = (
            (big(10) / 81 + c * z^2 / (1 + z^2)^2) * p + big(146) / 2025 * qb^2 - big(73) / 405 * qb * root +
                (big(10) / 81)^2 * p^2 / κ + 2 * sqrt(e) * big(10) / 81 * (3 * z / 5)^2 + e * μ * p^3
        ) / (1 + sqrt(e) * p)^2
        return -3 * cbrt(3 / big(π)) / 4 * n^(big(4) / 3) * (1 + κ * x / (κ + x))
    end
    # (E5) over the seven polarized inputs.
    spec_e(v::AbstractVector) = length(v) == 3 ? spec_e(v[1], v[2], v[3]) :
        (spec_e(2 * v[1], 4 * v[3], 2 * v[6]) + spec_e(2 * v[2], 4 * v[5], 2 * v[7])) / 2

    # The value, gradient and Hessian of `spec_e` by nested ForwardDiff on BigFloat at the current
    # precision, at the inputs flattened.
    function spec_outputs(x)
        v = big.(collect(Iterators.flatten(x)))
        return spec_e(v), ForwardDiff.gradient(spec_e, v), ForwardDiff.hessian(spec_e, v)
    end

    # The order-2 entries of `xc_derivatives` as pairs of input indices, restricted (3 inputs) and
    # polarized (7), in its layout.
    const PAIRS3 = [(1, 1), (1, 2), (1, 3), (2, 2), (2, 3), (3, 3)]
    const PAIRS7 = [
        (1, 1), (1, 2), (2, 2), (1, 3), (1, 4), (1, 5), (2, 3), (2, 4), (2, 5), (1, 6), (1, 7), (2, 6), (2, 7),
        (3, 3), (3, 4), (3, 5), (4, 4), (4, 5), (5, 5), (3, 6), (3, 7), (4, 6), (4, 7), (5, 6), (5, 7), (6, 6), (6, 7), (7, 7),
    ]

    # (e, order-1 entries, order-2 entries) of the outputs `r` of `xc_derivatives` at order 2, and of
    # `spec_outputs(x)` at 512 bits, in the same layout.
    flat_outputs(r) = (
        r.e, collect(Iterators.flatten(map(flat, (r.vrho, r.vsigma, r.vtau)))),
        collect(Iterators.flatten(map(flat, (r.v2rho2, r.v2rhosigma, r.v2rhotau, r.v2sigma2, r.v2sigmatau, r.v2tau2)))),
    )
    function flat_spec(x)
        e, g, H = setprecision(() -> spec_outputs(x), BigFloat, 512)
        return e, g, [H[i, j] for (i, j) in (length(g) == 3 ? PAIRS3 : PAIRS7)]
    end

    # The largest difference of `got` from `want` per order, relative to the largest |want| entry of
    # the order (so that an exact zero is held to the same absolute bound), as Float64.
    scaled_differences(got, want) = map((a, b) -> Float64(maximum(abs.(big.(a) .- b)) / maximum(abs, b)), map(v -> v isa Real ? [v] : v, got), map(v -> v isa Real ? [v] : v, want))

    # Points on both sides of the switches between the alternate forms of `_tpss_x_term`, in Float64,
    # restricted at n = 1 unless stated: α − 1 = 1 ∓ 1e-6 (g in v = 1/(α − 1) above it), α = 5 and
    # α = 1e12 (where the quotient form of g loses about 2α·eps in its α-derivatives), at
    # s = 0.3; r = τ_unif/τ = 1 ∓ 1e-6 (form 2 through 3z/5 above it) at s = 0.3; x = κ crossed at
    # s = 2.183601650153134 (α = 0.5; found by bisection of the spec formula in 512-bit BigFloat),
    # s(1 ∓ 1e-6), s = 10 and s = 1e6 (x ≈ 1e11, where 1 + κx/(κ + x) loses about x/κ·eps in its
    # x-derivatives) in the large form; and a polarized point with one channel on each side
    # of α = 2.
    function switch_points()
        n = big(1)
        τu = 3 * cbrt(3 * big(π)^2)^2 / 10
        σ3 = sigma_at(n, big"0.3")
        pts = Any[]
        for α in (2 - big(1.0e-6), 2 + big(1.0e-6), big(5), big(1.0e12))
            push!(pts, (1.0, Float64(σ3), Float64(tau_at(n, σ3, α))))
        end
        for d in (big(1.0e-6), -big(1.0e-6))
            push!(pts, (1.0, Float64(σ3), Float64(τu / (1 - d))))
        end
        sk = big"2.183601650153134"
        for s in (sk * (1 - big(1.0e-6)), sk * (1 + big(1.0e-6)), big(10), big(1.0e6))
            σ = sigma_at(n, s)
            push!(pts, (1.0, Float64(σ), Float64(tau_at(n, σ, big"0.5"))))
        end
        sa = channel_sigma(big"0.5", big"0.3")
        push!(pts, ((0.5, 0.5), (Float64(sa), 0.0, Float64(sa)), (Float64(channel_tau(big"0.5", sa, 2 - big(1.0e-6))), Float64(channel_tau(big"0.5", sa, 2 + big(1.0e-6))))))
        return pts
    end

    # The restricted σ at the density n with reduced gradient s, and τ = τ^W + α·τ_unif, exact.
    sigma_at(n, s) = big(s)^2 * 4 * cbrt(3 * big(π)^2)^2 * big(n)^(big(8) / 3)
    tau_at(n, σ, α) = big(σ) / (8 * big(n)) + big(α) * 3 * cbrt(3 * big(π)^2)^2 / 10 * big(n)^(big(5) / 3)
    # The same for one channel of (E5) at its density nσ.
    channel_sigma(nσ, s) = big(s)^2 * 4 * cbrt(6 * big(π)^2)^2 * big(nσ)^(big(8) / 3)
    channel_tau(nσ, σσ, α) = big(σσ) / (8 * big(nσ)) + big(α) * 3 * cbrt(6 * big(π)^2)^2 / 10 * big(nσ)^(big(5) / 3)

    # The points of the per-entry items, in the type T: restricted at the densities `ns`, the reduced
    # gradients s ∈ {0, 1e-3, 0.3, 1, 10, 100} and α ∈ {0, 0.01, 0.5, 1.005, 10, 1e4} (α = 0 at s = 0
    # is τ = 0, raised to τ_thr; low densities and small α put τ under τ_thr too), and a capped point
    # (τ = ½τ^W); polarized at the splits (n/2, n/2), (3n/4, n/4) and (n(1 − 10⁻⁶), 10⁻⁶·n), each
    # channel at the same s and α, and at skewed τ splits: each channel at its own τ extreme (τ_σ =
    # 1e-30, raised to τ_thr, in one channel with α = 1e4 in the other, and the mirror). The uniform
    # gas itself (σ = 0, α = 1) is the item "tpss_x vtau at the uniform gas". A point outside the
    # domain at the order (s² above `_tpss_x_s2_max`) is left out.
    function sweep(T, K, check; ns = (2.5e-15, 1.0e-9, 1.0e-3, 1.0, 1.0e3, 1.0e6))
        f = tpss_x(T)
        conv(x) = map(y -> y isa Tuple ? map(T, y) : T(y), x)
        fin(x) = all(y -> all(isfinite, flat(y)), x) && PureXC._inputs_ok(f, Val(K), x...)
        for n in ns, s in (0, 1.0e-3, 0.3, 1, 10, 100)
            for α in (0, 0.01, 0.5, 1.005, 10, 1.0e4)
                σ = sigma_at(n, s)
                x = conv((n, σ, tau_at(n, σ, α)))
                fin(x) && check(f, Val(K), x...)
                for fr in ((big(1) / 2, big(1) / 2), (big(3) / 4, big(1) / 4), (1 - big(1.0e-6), big(1.0e-6)))
                    na, nb = big(n) * fr[1], big(n) * fr[2]
                    sa, sb = channel_sigma(na, s), channel_sigma(nb, s)
                    y = conv(((na, nb), (sa, zero(sa), sb), (channel_tau(na, sa, α), channel_tau(nb, sb, α))))
                    # σ_αβ = ½√(σ_αα·σ_ββ) of the rounded σ_αα and σ_ββ, within its bound in T.
                    y = (y[1], (y[2][1], sqrt(y[2][1]) * sqrt(y[2][3]) / 2, y[2][3]), y[3])
                    fin(y) && check(f, Val(K), y...)
                end
            end
            σ = sigma_at(n, s)
            x = conv((n, σ, tau_at(n, σ, 0) / 2))
            fin(x) && s > 0 && check(f, Val(K), x...)
            na, nb = big(n) / 2, big(n) / 2
            sa = channel_sigma(na, s)
            for (ta, tb) in ((big(1.0e-30), channel_tau(nb, sa, 1.0e4)), (channel_tau(na, sa, 1.0e4), big(1.0e-30)))
                y = conv(((na, nb), (sa, zero(sa), sa), (ta, tb)))
                fin(y) && check(f, Val(K), y...)
            end
        end
        return
    end
end

# Oracle: the spec's Libxc 7.0.0 reference rows, restricted and polarized, orders 0 to 2. Tolerance
# (a): 1e-6 relative, the accuracy floor of every entry; the spec measured (E1)–(E5) in BigFloat against these rows
# at ≤ 3.5e-14 (restricted) and ≤ 2.2e-13 (polarized, its weak β channel n_β/n = 1e-3 bounded by
# eps·n/(2n_β), section 7). The entries that (E5) makes exactly zero (σ_αβ and the α–β cross
# entries) are exact zeros.
@testitem "reference values of tpss_x" setup = [TPSSReference] begin
    using .TPSSReference: RESTRICTED, POLARIZED, reldiff, total
    f = tpss_x()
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
        @test iszero(r.vsigma[2])
    end
end

# The code in BigFloat against (E1)–(E5) written independently from the spec (`spec_outputs`, nested
# ForwardDiff) at 512 bits, orders 0 to 2, at the section-9 rows. Bound (b): 64·2^-256 relative to
# the largest entry of each order (an entry that (E5) makes exactly zero is held to the same
# absolute bound); measured at most 12·2^-256 (v2 entries of the second restricted row).
@testitem "tpss_x in BigFloat equals the spec formula" setup = [TPSSReference] begin
    using .TPSSReference: RESTRICTED, POLARIZED, flat_outputs, flat_spec, scaled_differences
    for x in [[(r[1], r[2], r[3]) for r in RESTRICTED]; [p[1] for p in POLARIZED]]
        bx = map(y -> y isa Tuple ? big.(y) : big(y), x)
        r = setprecision(() -> xc_derivatives(tpss_x(BigFloat), Val(2), bx...), BigFloat, 256)
        @test all(scaled_differences(flat_outputs(r), flat_spec(x)) .<= 64 * ldexp(1.0, -256))
    end
end

# The alternate forms of `_tpss_x_term` against the spec formula, which has none of them, on both
# sides of each switch (`switch_points`: α = 2, r = τ_unif/τ = 1, x = κ, a point deep in x > κ and
# a polarized point with its channels on either side of α = 2), orders 0 to 2. The code in 256-bit
# BigFloat within 64·2^-256 relative to the largest entry of each order, (b) (measured at most
# 21.4·2^-256, just below x = κ); in Float64 every entry within 1e-6 relative (measured at most
# 3.5e-14, at α = 1e12). A form that departs from (E1)–(E4) on one side of its switch fails both, and
# so does the other form taken past its switch: the quotient form of g at α = 1e12 (1.8e-4) and
# 1 + κx/(κ + x) at s = 1e6 (4.3e-5).
@testitem "tpss_x forms on both sides of their switches" setup = [TPSSReference] begin
    using .TPSSReference: switch_points, flat_outputs, flat_spec, scaled_differences
    pts = switch_points()
    @test length(pts) == 11
    for x in pts
        want = flat_spec(x)
        bx = map(y -> y isa Tuple ? big.(y) : big(y), x)
        r = setprecision(() -> xc_derivatives(tpss_x(BigFloat), Val(2), bx...), BigFloat, 256)
        @test all(scaled_differences(flat_outputs(r), want) .<= 64 * ldexp(1.0, -256))
        got = flat_outputs(xc_derivatives(tpss_x(), Val(2), x...))
        for (a, b) in zip(got, want), (u, v) in zip(a isa Real ? (a,) : a, b isa Real ? (b,) : b)
            @test iszero(v) ? iszero(u) : abs(big(u) - v) <= 1.0e-6 * abs(v)
        end
    end
end

# Section 5: κ, μ, c, e and b are the decimals rounded once to the type; the rational and derived
# constants are their 256-bit BigFloat values rounded once (exact comparisons), and (3/4)(3/π)^(1/3)
# matches the spec's printed digits, (a) to those digits.
@testitem "tpss_x constants" setup = [PerEntry] begin
    using .PerEntry: agrees
    for T in (Float64, Float32)
        f = tpss_x(T)
        @test (f.κ, f.μ, f.c, f.e, f.b) === map(T, (0.804, 0.21951, 1.59096, 1.537, 0.4))
        @test f.tau_threshold === T(1.0e-20)
        exact = setprecision(BigFloat, 256) do
            π2 = big(π)^2
            (
                big(10) / 81, big(146) / 2025, big(73) / 405, 3 * cbrt(3 / big(π)) / 4, 3 * cbrt(6 / big(π)) / 4,
                1 / (4 * cbrt(3 * π2)^2), 1 / (4 * cbrt(6 * π2)^2), 3 * cbrt(3 * π2)^2 / 10, 3 * cbrt(6 * π2)^2 / 10,
            )
        end
        @test PureXC._tpss_x_constants(T) === map(T, exact)
    end
    @test agrees(0.7385587663820224, big(PureXC._tpss_x_constants(BigFloat)[4]), 16)
    b = tpss_x(BigFloat)
    @test (b.κ, b.μ, b.c, b.e, b.b) == (big"0.804", big"0.21951", big"1.59096", big"1.537", big"0.4")
end

# Per entry (`PerEntry.entries_ok`: 1e-6 relative in Float64, the accuracy floor; `float32_bound` in
# Float32, (b)) over the points of `sweep`, orders 0 to 3.
@testitem "tpss_x per entry at orders 0 to 3" setup = [TPSSReference, PerEntry] begin
    using .TPSSReference: sweep
    for T in (Float64, Float32), K in 0:3
        sweep(T, K, (x...) -> (@test PerEntry.entries_ok(x...)))
    end
end

# The same at orders 4 to 10, one order per item (each runs in a process of its own, `SWEEP_ALONE`
# of runtests.jl). Run only with PUREXC_SWEEP=1.
@testitem "tpss_x per entry at order 4" tags = [:sweep] setup = [TPSSReference, PerEntry] begin
    for T in (Float64, Float32)
        TPSSReference.sweep(T, 4, (x...) -> (@test PerEntry.entries_ok(x...)))
    end
end

@testitem "tpss_x per entry at order 5" tags = [:sweep] setup = [TPSSReference, PerEntry] begin
    for T in (Float64, Float32)
        TPSSReference.sweep(T, 5, (x...) -> (@test PerEntry.entries_ok(x...)))
    end
end

@testitem "tpss_x per entry at order 6" tags = [:sweep] setup = [TPSSReference, PerEntry] begin
    for T in (Float64, Float32)
        TPSSReference.sweep(T, 6, (x...) -> (@test PerEntry.entries_ok(x...)))
    end
end

@testitem "tpss_x per entry at order 7" tags = [:sweep] setup = [TPSSReference, PerEntry] begin
    for T in (Float64, Float32)
        TPSSReference.sweep(T, 7, (x...) -> (@test PerEntry.entries_ok(x...)))
    end
end

@testitem "tpss_x per entry at order 8" tags = [:sweep] setup = [TPSSReference, PerEntry] begin
    for T in (Float64, Float32)
        TPSSReference.sweep(T, 8, (x...) -> (@test PerEntry.entries_ok(x...)))
    end
end

@testitem "tpss_x per entry at order 9" tags = [:sweep] setup = [TPSSReference, PerEntry] begin
    for T in (Float64, Float32)
        TPSSReference.sweep(T, 9, (x...) -> (@test PerEntry.entries_ok(x...)))
    end
end

@testitem "tpss_x per entry at order 10" tags = [:sweep] setup = [TPSSReference, PerEntry] begin
    for T in (Float64, Float32)
        TPSSReference.sweep(T, 10, (x...) -> (@test PerEntry.entries_ok(x...)))
    end
end

# The uniform gas: at σ = 0 and α = 1, ∂e/∂τ (and ∂³e/∂n∂τ²) is proportional to α − 1, which the
# Float64 inputs fix only to the rounding of τ against τ_unif(n); its condition in n is about
# 1/|α − 1|, so no Float64 evaluation reaches 1e-6 there. `test/scans/tpss_x_entry_zeros.jl`
# measures the zone of vtau. Outside it the entry is within 1e-6.
@testitem "tpss_x vtau at the uniform gas" setup = [TPSSReference, PerEntry] begin
    using .TPSSReference: tau_at
    using .PerEntry: entries_ok, entry_errors
    f = tpss_x()
    x = (1.0, 0.0, Float64(tau_at(1, 0, 1)))
    # Every other entry is within 1e-6 at orders 0 to 4. vtau and, from order 3, v3rhotau2 are
    # proportional to α − 1 there (each with condition 5.0e16 in the inputs) and are not.
    for K in 0:4
        @test entries_ok(f, Val(K), x...; except = K >= 3 ? ((:vtau, 1), (:v3rhotau2, 1)) : ((:vtau, 1),))
    end
    @test_broken entry_errors(f, Val(1), x...).vtau <= 1.0e-6
    @test_broken entry_errors(f, Val(3), x...).v3rhotau2 <= 1.0e-6
    @test entries_ok(f, Val(1), 1.0, 0.0, Float64(tau_at(1, 0, 1 + big(1.0e-6))))
end

# ∂e/∂p for each parameter p a Taylor variable; oracle the same functional in BigFloat with the same
# Taylor{BigFloat} parameter, (b): the coefficient within 100 eps of its own value (measured at
# most 27.5 eps, over the five parameters and four points) and the value within 4 eps (measured at
# most 0.93 eps).
@testitem "tpss_x parameter gradients" begin
    using PureTaylor
    names = (:κ, :μ, :c, :e, :b)
    function build(i, v)
        d = tpss_x(PureTaylor.value(v) isa BigFloat ? BigFloat : Float64)
        ps = Base.setindex((d.κ, d.μ, d.c, d.e, d.b), v, i)
        return PureXC.TPSSExchange{typeof(v)}(ps..., d.thresholds, d.tau_threshold)
    end
    for i in eachindex(names)
        p64 = getfield(tpss_x(), names[i])
        f = build(i, variable(Val(1), Val(1), Val(1), p64))
        fb = build(i, variable(Val(1), Val(1), Val(1), big(p64)))
        for x in ((0.01, 1.0e-3, 0.05), (1.0, 0.5, 0.3), (100.0, 1.0e4, 200.0), ((0.3, 0.1), (0.02, 0.005, 0.01), (0.1, 0.05)))
            e = energy_density(f, x...)
            eb = energy_density(fb, map(y -> y isa Tuple ? big.(y) : big(y), x)...)
            @test e isa Taylor
            d, db = PureTaylor.coefficient(e, (1,)), PureTaylor.coefficient(eb, (1,))
            @test abs(d - db) <= 100 * eps() * abs(db)
            @test abs(PureTaylor.value(e) - PureTaylor.value(eb)) <= 4 * eps() * abs(PureTaylor.value(eb))
        end
    end
    @test_throws "xc: xc_derivatives needs a functional whose number type is not a Taylor" xc_derivatives(build(2, variable(Val(1), Val(1), Val(1), 0.21951)), Val(1), 0.3, 0.1, 0.2)
end

@testitem "tpss_x result types" begin
    x = ((0.3f0, 0.1f0), (0.02f0, 0.005f0, 0.01f0), (0.1f0, 0.05f0))
    r = @inferred xc_derivatives(tpss_x(Float32), Val(3), x...)
    @test r.e isa Float32 && all(v -> v isa Tuple{Vararg{Float32}}, values(r)[2:end])
    @test (@inferred xc_derivatives(tpss_x(Float32), Val(1), 0.3f0, 0.02f0, 0.1f0)).vtau isa Float32
    @test (@inferred xc_derivatives(tpss_x(Float32), Val(2), 0.3f0, 0.02f0, 0.1f0)).v2tau2 isa Float32
    @test (@inferred xc_derivatives(tpss_x(), Val(2), 0.3f0, 0.02f0, 0.1f0)).v2tau2 isa Float64
    @test (@inferred energy_density(tpss_x(Float32), 0.3f0, 0.02f0, 0.1f0)) isa Float32
    @test (@inferred xc_derivatives(tpss_x(BigFloat), Val(2), 0.3, 0.02, 0.1)).v2tau2 isa BigFloat
    @test family(tpss_x()) === :mgga && kind(tpss_x()) === :exchange
end

@testitem "tpss_x allocates nothing" tags = [:checks] begin
    using StrictModeTest, PureTaylor
    for T in (Float32, Float64)
        f = tpss_x(T)
        x = (T(0.3), T(0.02), T(0.1))
        xp = ((T(0.3), T(0.1)), (T(0.02), T(0.005), T(0.01)), (T(0.1), T(0.05)))
        for K in (1, 2)
            xc_derivatives(f, Val(K), x...)
            xc_derivatives(f, Val(K), xp...)
            @test (@test_noalloc xc_derivatives(f, Val(K), x[1], x[2], x[3])) isa NamedTuple
            @test (@test_noalloc xc_derivatives(f, Val(K), xp[1], xp[2], xp[3])) isa NamedTuple
        end
        for a in (map(v -> fill(v, 4), x), map(v -> repeat(collect(v), 1, 4), xp))
            out = xc_outputs(f, Val(2), a...)
            xc_evaluate!(out, f, Val(2), a...)
            @test (@test_noalloc xc_evaluate!(out, f, Val(2), a[1], a[2], a[3])) isa NamedTuple
        end
    end
    f0 = tpss_x()
    μ = variable(Val(1), Val(1), Val(1), f0.μ)
    f = PureXC.TPSSExchange{typeof(μ)}(f0.κ, μ, f0.c, f0.e, f0.b, f0.thresholds, f0.tau_threshold)
    energy_density(f, 0.3, 0.02, 0.1)
    @test (@test_noalloc energy_density(f, 0.3, 0.02, 0.1)) isa Taylor
end

# The array call equals the point calls (==), restricted and polarized, at ordinary points and at
# points that take the other forms: α > 2 (g in v = 1/(α − 1)), τ_unif/τ > 1, x > κ (large s), a
# capped point and τ at the floor.
@testitem "tpss_x array call equals the point calls" setup = [TPSSReference] begin
    for T in (Float64, Float32), K in 0:3
        f = tpss_x(T)
        ρ = T[0.3, 0.01, 1.0, 1.0e-3, 0.1, 1.0e-3]
        σ = T[0.02, 1.0e-3, 1.0e4, 1.0e-30, 1.0e-3, 0.0]
        τ = T[0.1, 0.05, 50.0, 0.0, 0.000625, 5.0]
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
            @test all(name -> Tuple(outp[name][:, j]) === TPSSReference.flat(getfield(r, name)), keys(r))
        end
    end
end

@testitem "tpss_x widens to its default" begin
    f = tpss_x(Float32)
    w = PureXC._widened(f, Float64)
    d = tpss_x()
    @test (w.κ, w.μ, w.c, w.e, w.b) === (d.κ, d.μ, d.c, d.e, d.b)
    @test w.thresholds == PureXC._thresholds_in(Float64, f.thresholds)
    @test w.tau_threshold === Float64(1.0f-20)
    g = PureXC.TPSSExchange{Float32}(0.9f0, f.μ, f.c, f.e, f.b, f.thresholds, f.tau_threshold)
    @test PureXC._widened(g, Float64).κ == Float64(0.9f0)
end

# The array layer for tpss_x, each property that the items of array_tests.jl check for the LDA and
# GGA functionals: the inputs of `MGGAArrays.inputs` (τ = 0 at point 1, τ below τ^W at point 2) with
# a zero density at point 3, a density below n_thr at point 4 and, polarized, an empty β channel at
# point 5; tpss_x alone and an XC of two tpss_x terms.
@testmodule TPSSArrays begin
    using PureXC
    using ..MGGAArrays: MGGAArrays
    functionals(T) = (tpss_x(T), XC(((1, tpss_x(T)), (0.5, tpss_x(T)))))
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

# Equal to the point calls (==) with Array, strided view, OffsetArray (offset points and spin
# dimension) and reshaped inputs and outputs, both spins, orders 0 to 3, over several blocks of
# points (209); the output axes follow the inputs.
@testitem "tpss_x array layer equals the point calls" setup = [MGGAFixtures, MGGAArrays, TPSSArrays] begin
    using OffsetArrays
    using .MGGAArrays: agrees
    using .TPSSArrays: functionals, inputs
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
@testitem "tpss_x dense and checked loops agree" setup = [MGGAFixtures, MGGAArrays, TPSSArrays] begin
    using .TPSSArrays: functionals, inputs
    for T in (Float64, Float32), polarized in (false, true), f in functionals(T), K in 0:2, n in (1, 7, 63, 65, 16385)
        x = inputs(T, n; polarized)
        k = Val(K)
        dense = xc_evaluate!(xc_outputs(f, k, x...), f, k, x...)
        xv = map(a -> view(a, axes(a)...), x)
        @test isequal(dense, xc_evaluate!(xc_outputs(f, k, xv...), f, k, xv...))
    end
end

# Mismatched axes and row counts throw `DimensionMismatch`; an output that shares memory with an
# input (τ included) or with another output throws.
@testitem "tpss_x array layer rejects mismatched axes and shared outputs" setup = [MGGAFixtures, MGGAArrays, TPSSArrays] begin
    using .TPSSArrays: inputs
    f = tpss_x()
    ρ, σ, τ = inputs(Float64, 10; polarized = false)
    out = xc_outputs(f, Val(1), ρ, σ, τ)
    @test_throws "ρ and τ must have the same axes" xc_evaluate!(out, f, Val(1), ρ, σ, τ[1:9])
    @test_throws "ρ and σ must have the same axes" xc_evaluate!(out, f, Val(1), ρ, σ[1:9], τ)
    @test_throws "xc: an output shares memory" xc_evaluate!(merge(out, (; vtau = reshape(τ, 1, :))), f, Val(1), ρ, σ, τ)
    @test_throws "xc: an output shares memory" xc_evaluate!(merge(out, (; vrho = out.e)), f, Val(1), ρ, σ, τ)
    ρp, σp, τp = inputs(Float64, 10; polarized = true)
    outp = xc_outputs(f, Val(1), ρp, σp, τp)
    @test_throws DimensionMismatch xc_evaluate!(outp, f, Val(1), ρp, σp, τp[:, 1:9])
    @test_throws "a polarized τ has two rows" xc_evaluate!(outp, f, Val(1), ρp, σp, τp[1:1, :])
    @test_throws "must all be vectors" xc_evaluate!(outp, f, Val(1), ρp, σp, τ)
    @test_throws "xc: an output shares memory" xc_evaluate!(merge(outp, (; vtau = view(τp, :, :))), f, Val(1), ρp, σp, τp)
    @test_throws "has 1 rows" xc_evaluate!(merge(outp, (; vtau = zeros(1, 10))), f, Val(1), ρp, σp, τp)
    @test_throws "xc: an output shares memory" xc_evaluate!(merge(out, (; e = reshape(ρ, 1, :))), f, Val(1), ρ, σ, τ)
    @test_throws "xc: an output shares memory" xc_evaluate!(merge(out, (; vsigma = reshape(view(σ, :), 1, :))), f, Val(1), ρ, σ, τ)
    @test_throws "xc: an output shares memory" xc_evaluate!(merge(outp, (; vrho = ρp)), f, Val(1), ρp, σp, τp)
    @test_throws "xc: an output shares memory" xc_evaluate!(merge(outp, (; vsigma = view(σp, :, :))), f, Val(1), ρp, σp, τp)
    # Disjoint rows of one matrix are not shared memory.
    buf = zeros(4, 10)
    @test xc_evaluate!(merge(outp, (; vrho = view(buf, 1:2, :), vtau = view(buf, 3:4, :))), f, Val(1), ρp, σp, τp) isa NamedTuple
end

# An invalid input at a point throws the message of `xc_derivatives` for the first invalid point,
# from the dense loop and from the checked one: a non-finite τ (restricted, and τβ), an s²
# (restricted, α and β channel) beyond the domain at order 6 (s²_max 2^28 in Float64, 2^20 in
# Float32) and a total density beyond n_max; the loop's input tests (`_inputs_ok`, `_inputs_excess`)
# agree with `_check_inputs` at invalid τ (τα and τβ) and at valid points.
@testitem "tpss_x array layer throws the input error of the first invalid point" setup = [MGGAFixtures, MGGAArrays, TPSSArrays] begin
    using .TPSSArrays: functionals, inputs
    throws(f, k, x...) =
    try
        PureXC._check_inputs(f, k, x...)
        false
    catch err
        err isa ArgumentError || rethrow()
        true
    end
    for T in (Float64, Float32), f in functionals(T)
        ρ, σ, τ = inputs(T, 70; polarized = false)
        τ[66], τ[68] = T(NaN), T(-1)
        for t in (τ, view(τ, :))
            @test_throws "xc: τ = NaN is not finite" xc_evaluate!(xc_outputs(f, Val(1), ρ, σ, τ), f, Val(1), ρ, σ, t)
        end
        ρ, σ, τ = inputs(T, 70; polarized = false)
        σ[67], τ[67] = floatmax(T) / 4, floatmax(T) / 4
        @test_throws "xc: reduced gradient s²" xc_evaluate!(xc_outputs(f, Val(6), ρ, σ, τ), f, Val(6), ρ, σ, τ)
        @test_throws "xc: reduced gradient s²" xc_evaluate!(xc_outputs(f, Val(6), ρ, σ, τ), f, Val(6), view(ρ, :), σ, τ)
        @test !PureXC._inputs_ok(f, Val(6), ρ[67], σ[67], τ[67]) && PureXC._inputs_excess(f, Val(6), ρ[67], σ[67], τ[67]) > 0
        # Polarized, each channel beyond s²_max, and densities beyond n_max (restricted and
        # polarized), through the dense and the checked loop.
        nmax = PureXC._mgga_density_max(f isa XC ? f.terms[1][2] : f, T, Val(6))
        ρp, σp, τp = inputs(T, 70; polarized = true)
        σp[:, 67] .= (floatmax(T) / 4, zero(T), zero(T))
        τp[:, 67] .= (floatmax(T) / 4, one(T))
        for r in (ρp, view(ρp, :, :))
            @test_throws "xc: reduced gradient s²_α" xc_evaluate!(xc_outputs(f, Val(6), ρp, σp, τp), f, Val(6), r, σp, τp)
        end
        σp[:, 67] .= (zero(T), zero(T), floatmax(T) / 4)
        τp[:, 67] .= (one(T), floatmax(T) / 4)
        for r in (ρp, view(ρp, :, :))
            @test_throws "xc: reduced gradient s²_β" xc_evaluate!(xc_outputs(f, Val(6), ρp, σp, τp), f, Val(6), r, σp, τp)
        end
        ρp, σp, τp = inputs(T, 70; polarized = true)
        ρp[:, 67] .= (nmax, nmax)
        for r in (ρp, view(ρp, :, :))
            @test_throws "xc: total density" xc_evaluate!(xc_outputs(f, Val(2), ρp, σp, τp), f, Val(2), r, σp, τp)
        end
        ρ, σ, τ = inputs(T, 70; polarized = false)
        ρ[67] = 2 * nmax
        for r in (ρ, view(ρ, :))
            @test_throws "xc: total density" xc_evaluate!(xc_outputs(f, Val(2), ρ, σ, τ), f, Val(2), r, σ, τ)
        end
        ρp, σp, τp = inputs(T, 70; polarized = true)
        τp[2, 66], τp[1, 68] = T(-Inf), T(-1)
        for t in (τp, view(τp, :, :))
            @test_throws "xc: τβ = -Inf is not finite" xc_evaluate!(xc_outputs(f, Val(1), ρp, σp, τp), f, Val(1), ρp, σp, t)
        end
        tiny = T === Float64 ? -1.0e-300 : -nextfloat(0.0f0)
        for bad in (tiny, T(-Inf), T(NaN)), y in ((T(0.3), T(0.02), bad), ((T(0.2), T(0.1)), (T(0.01), T(0.002), T(0.005)), (bad, T(0.15))), ((T(0.2), T(0.1)), (T(0.01), T(0.002), T(0.005)), (T(0.25), bad)))
            @test throws(f, Val(2), y...)
            @test !PureXC._inputs_ok(f, Val(2), y...)
            @test PureXC._inputs_excess(f, Val(2), y...) > 0
        end
        for y in ((T(0.3), T(0.02), T(0.5)), ((T(0.2), T(0.1)), (T(0.01), T(0.002), T(0.005)), (T(0.25), T(0.15))))
            @test !throws(f, Val(2), y...)
            @test PureXC._inputs_ok(f, Val(2), y...)
            @test PureXC._inputs_excess(f, Val(2), y...) <= 0
        end
    end
end

# No allocation with Array and view inputs, and into view, OffsetArray and reshape outputs.
@testitem "tpss_x array layer allocates nothing" tags = [:checks] setup = [MGGAFixtures, MGGAArrays, TPSSArrays] begin
    using StrictModeTest, OffsetArrays
    using .TPSSArrays: functionals, inputs
    allocated(out, f, k, x) = @allocated xc_evaluate!(out, f, k, x...)
    for T in (Float64, Float32), polarized in (false, true), f in functionals(T), wrap in (identity, a -> view(a, axes(a)...))
        x = map(wrap, inputs(T, 50; polarized))
        for outwrap in (identity, a -> view(a, axes(a)...), a -> OffsetArray(a, 0, 0), a -> reshape(view(vec(a), :), size(a)))
            out = map(outwrap, xc_outputs(f, Val(2), x...))
            xc_evaluate!(out, f, Val(2), x...)
            @test allocated(out, f, Val(2), x) == 0
            @test (@test_noalloc xc_evaluate!(out, f, Val(2), x[1], x[2], x[3])) === out
        end
    end
end

# An XC of tpss_x terms is a meta-GGA, rejects an LDA or GGA term, and equals its weighted terms:
# each term evaluated in the evaluation type of the XC and the sum rounded once to the result type
# (exact: 1·a and 0.5·b are exact, then one rounding of the sum and one to T).
@testitem "tpss_x in an XC" setup = [MGGAFixtures, MGGAArrays, TPSSArrays] begin
    using .TPSSArrays: inputs
    @test family(XC(((1, tpss_x()),))) === :mgga
    @test_throws "xc: an XC of meta-GGA terms cannot hold an LDA or GGA term" XC(((1, tpss_x()), (1, pbe_x())))
    for T in (Float64, Float32), polarized in (false, true), K in 0:2
        a = tpss_x(T)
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
@testitem "tpss_x per entry on a seeded sample of the oracle grid" setup = [PerEntry] begin
    using Random: Xoshiro
    Base.include(@__MODULE__, joinpath(@__DIR__, "libxc", "grid.jl"))
    to32(p) = map(x -> x isa Tuple ? Float32.(x) : Float32(x), p)
    for (spin, seed) in ((:restricted, 20261212), (:polarized, 20261213))
        f, f32 = tpss_x(), tpss_x(Float32)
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

# tpss() is tpss_x + tpss_c with weights 1: each output entry is the sum of the two terms, each
# evaluated in the evaluation type S of the XC at that order (Float64 for Float32 above
# `_float32_max_order`), rounded once to T. Bound (b), per entry: |out − (x + c)| ≤ eps(T)·(|x| + |c|),
# with x + c formed exactly, which covers the rounding of the sum in S and the rounding to T (each
# within eps/2 of |x| + |c|); measured against |x| + |c|, not the result, which exchange and
# correlation of opposite signs can make far smaller. Where both terms are 0 the entry must be 0; where
# x + c is beyond floatmax(T) the entry is the infinity of its sign. floatmin(T) is subtracted from
# each difference: an entry far below it (5e-50 against Float32) rounds to 0 or a subnormal.
@testitem "tpss equals the sum of its terms" setup = [TPSSCReference] begin
    @test family(tpss()) === :mgga
    @test tpss() === XC(((1, tpss_x()), (1, tpss_c())))
    @test tpss(Float32) isa PureXC.XC{Float32}
    flat(v) = v isa Tuple ? v : (v,)
    for T in (Float64, Float32), K in 0:3, x in TPSSCReference.points()
        f = tpss(T)
        S = PureXC._evaluation_type(f, T, Val(K))
        xt = map(a -> a isa Tuple ? T.(a) : T(a), x)
        xs = map(a -> a isa Tuple ? S.(a) : S(a), xt)
        PureXC._inputs_ok(f, Val(K), xt...) || continue
        out = xc_derivatives(f, Val(K), xt...)
        rx = xc_derivatives(PureXC._functional_in(tpss_x(T), T, S), Val(K), xs...)
        rc = xc_derivatives(PureXC._functional_in(tpss_c(T), T, S), Val(K), xs...)
        @test keys(out) == keys(rx) == keys(rc)
        ok = true
        for n in keys(out), (g, a, b) in zip(flat(out[n]), flat(rx[n]), flat(rc[n]))
            want, scale = big(a) + big(b), abs(big(a)) + abs(big(b))
            # A sum beyond floatmax(T) rounds to the infinity of its sign.
            over = abs(want) > floatmax(T)
            good = over ? isinf(g) && sign(g) == sign(want) : max(abs(big(g) - want) - floatmin(T), 0) <= eps(T) * scale
            good || println("tpss{", T, "} K = ", K, " ", n, " at ", xt, ": ", g, " against ", Float64(want))
            ok &= good
        end
        @test ok
    end
end
