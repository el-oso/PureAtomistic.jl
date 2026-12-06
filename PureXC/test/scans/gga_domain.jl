# The measurement of the domain limits of `b88_x` (`src/gga/b88_x.jl`; the modes `p86-…` and
# `mpw91-…` measure those of `p86_c` and `mpw91_x`, see `p86_scan` below): s²_max(T, K), the largest
# power of two of the PBE reduced gradient s² (restricted) or s_σ² (per channel) at which every
# output at order K is within its bound against the same functional in 256-bit BigFloat, at every
# power of two up to it; n_max(T, K), checked at the family value `_gga_density_max(T, Val(K))`;
# and the largest errors behind the bounds of `point_bound` in BLYPReference. Not run by the test
# suite.
#
#     julia --project=PureXC/test PureXC/test/scans/gga_domain.jl run W NW > out_W.txt
#     julia --project=PureXC/test PureXC/test/scans/gga_domain.jl summary out_*.txt
#     julia --project=PureXC/test PureXC/test/scans/gga_domain.jl floor
#     julia --project=PureXC/test PureXC/test/scans/gga_domain.jl underflow
#     julia --project=PureXC/test PureXC/test/scans/gga_domain.jl composition
#     julia --project=PureXC/test PureXC/test/scans/gga_domain.jl margins
#     julia --project=PureXC/test PureXC/test/scans/gga_domain.jl entry F W NW > entry_F_W.txt
#     julia --project=PureXC/test PureXC/test/scans/gga_domain.jl entry-summary entry_*.txt
#     julia --project=PureXC/test PureXC/test/scans/gga_domain.jl b88-switch
#     julia --project=PureXC/test PureXC/test/scans/gga_domain.jl b88-large
#     julia --project=PureXC/test PureXC/test/scans/gga_domain.jl p86-run W NW > p86_W.txt
#     julia --project=PureXC/test PureXC/test/scans/gga_domain.jl p86-summary p86_*.txt
#     julia --project=PureXC/test PureXC/test/scans/gga_domain.jl mpw91-run W NW > mpw91_W.txt
#     julia --project=PureXC/test PureXC/test/scans/gga_domain.jl mpw91-summary mpw91_*.txt
#
# `run W NW` evaluates the points whose index is W modulo NW (W = 0 … NW − 1), so NW processes
# cover every point once; `summary` merges their outputs.
#
# Points, for T ∈ {Float32, Float64} and K = 0 … 10, evaluated without the input check (so that
# points beyond the limits in src are measured too), each with the error of `point_error` of
# BLYPReference (per entry against the largest normalized Taylor coefficient of its order, in
# eps(T); a Float32 call above `_float32_max_order` evaluates in Float64 and rounds):
# - "s2": s² of 2^q, 3/4 of it and 1 − 2^−10 of it, recorded as q, for every q from 0 to
#   exponent(floatmax(T)), restricted; for q a multiple of 4 at the splits (n, 0), (n/2, n/2),
#   (3n/4, n/4) and (n, 1e-6), and for q within 6 below and 4 above `underflow_q` of the evaluation
#   type at every point of `sweep_points`, with each channel at that s_σ²; at the
#   densities n ∈ {2.5e-15, 2^−20, 1, 2^16, 2^64, 2^128, 2^256, n_max} (Float64) or
#   {2.5e-15, 2^−20, 1, 2^16, 2^32, n_max} (Float32); a point whose σ is not finite in T is
#   skipped. In the band where c_K is subnormal the errors vary between powers of two, so the
#   points below each power of two are sampled too;
# - "nmax": n = 2^p for p from P − 3 to P, P = exponent of the family n_max, restricted and at the
#   splits of `sweep_points`, at s² ∈ {0, 1, 2^8, 2^32};
# - "items": the points of "b88_x at orders 0 to 3" and "b88_x at orders 4 to 10" (`sweep_points`
#   at s² of 0, 1 and 1 − 2^−10 of the limit in src, recorded as 0, 1 and 2).
#
# `summary` prints, per type and order: the basis of `point_bound`, the largest error of "s2" with
# q ≤ 64, of "nmax" and of "items" at s² of 0 and 1 (Float64), and 10 times it; the measured
# s²_max, the largest q such that every point of "s2" with q' ≤ q is within `point_bound`; the
# largest error of "s2" up to that q, of "nmax" and of "items"; and the first failing point above
# the limit. It then prints, per order, the point of the Float64 basis maximum, the largest
# channel y₀ = x_σ² there and the cancellation of h(y(n)) at that y₀ and order
# (`composition_factors`).

using PureXC, PureTaylor, Printf

let ex = Meta.parseall(read(joinpath(dirname(@__DIR__), "blyp_tests.jl"), String))
    modex = only(filter(e -> Meta.isexpr(e, :macrocall) && e.args[1] == Symbol("@testmodule") && e.args[3] == :BLYPReference, ex.args))
    Core.eval(Main, Expr(:module, true, modex.args[3], modex.args[4]))
end
using .BLYPReference: BLYPReference
const B = BLYPReference

setprecision(BigFloat, 256)

const ORDERS = 0:10

function densities(T, K)
    f = b88_x(T)
    nmax = PureXC._gga_density_max(f, T, Val(K))
    T === Float64 && return [2.5e-15, 2.0^-20, 1.0, 2.0^16, 2.0^64, 2.0^128, 2.0^256, nmax]
    return [2.5f-15, 2.0f0^-20, 1.0f0, 2.0f0^16, 2.0f0^32, nmax]
end

# h's coefficients c₀ … c_K at y from c₀, c₁ and the recurrence of `_b88_h_recurrence`, in the
# BigFloat precision in effect.
function h_coefficients(y, K)
    t, r = sqrt(y), sqrt(1 + y)
    c = zeros(BigFloat, K + 1)
    c[1] = log1p(t + y / (1 + r)) / t
    K >= 1 && (c[2] = (1 / r - c[1]) / (2y))
    for j in 0:(K - 2)
        c[j + 3] = (-(j + 1) * (4j * (1 + 2y) + 6 + 8y) * c[j + 2] - (2j + 1)^2 * c[j + 1]) / ((j + 1) * (j + 2) * 4y * (1 + y))
    end
    return c
end

# The largest q at which |c_K| of h at y₀ = 4(6π²)^(2/3)·2^q, the x_σ² of s_σ² = 2^q, is at least
# floatmin(T) (exponent(floatmax(T)) if it is at every q), in 4096-bit BigFloat. Above it c_K, about
# h(y₀)·y₀^(−K), is subnormal in T.
function underflow_q(T, K)
    return setprecision(BigFloat, 4096) do
        c6 = 4 * cbrt(6 * big(π)^2)^2
        q = findfirst(q -> abs(h_coefficients(c6 * big(2.0)^q, K)[K + 1]) < floatmin(T), 0:exponent(floatmax(T)))
        isnothing(q) ? exponent(floatmax(T)) : q - 2
    end
end

# (kind, T, K, q or p, ρ, σ) for every point.
function all_points()
    out = Any[]
    for T in (Float32, Float64), K in ORDERS
        f = b88_x(T)
        qmax = exponent(floatmax(T))
        qu = min(underflow_q(PureXC._evaluation_type(f, T, Val(K)), K), qmax)
        for n in densities(T, K), q in 0:qmax, g in big(2.0)^q .* (1, big(3) / 4, 1 - big(2.0)^-10)
            push!(out, ("s2", T, K, q, n, B.gradient(T, n, g)))
            splits = if qu - 6 <= q <= qu + 4
                B.sweep_points(f, T, K)
            elseif q % 4 == 0
                ((n, zero(T)), (n / 2, n / 2), (n / 4 * 3, n / 4), (n, T(1.0e-6)))
            else
                ()
            end
            for ρ in splits
                push!(out, ("s2", T, K, q, ρ, B.gradient(T, ρ, g)))
            end
        end
        P = exponent(PureXC._gga_density_max(T, Val(K)))
        for p in (P - 3):P, ρ in B.sweep_points(f, T, K)
            x = ρ isa Tuple ? ρ : ldexp(one(T), p)
            ρ isa Tuple && (s = ldexp(one(T), p) / (ρ[1] + ρ[2]); x = (ρ[1] * s, ρ[2] * s))
            for g in (big(0), big(1), big(2.0)^8, big(2.0)^32)
                push!(out, ("nmax", T, K, p, x, B.gradient(T, x, g)))
            end
        end
        lim = big(PureXC._b88_x_s2_max(T, Val(K))) * (1 - big(2.0)^-10)
        for ρ in B.sweep_points(f, T, K), (i, g) in enumerate((big(0), big(1), lim))
            push!(out, ("items", T, K, i - 1, ρ, B.gradient(T, ρ, g)))
        end
    end
    return unique(filter(p -> all(isfinite, p[6]) && all(isfinite, p[5]), out))
end

function scan_points(w, nw)
    pts = all_points()
    res = Dict{Any, Tuple{Float64, Any}}()
    t0 = time()
    for i in eachindex(pts)
        mod(i, nw) == w || continue
        kind, T, K, q, ρ, σ = pts[i]
        f = b88_x(T)
        got = PureXC._xc_derivatives_unchecked(f, Val(K), ρ, σ)
        e = B.point_error(f, K, ρ, σ; allow = B.point_bound(f, T, K), got)
        key = (kind, string(T), K, q)
        old = get(res, key, (-1.0, nothing))
        e > old[1] && (res[key] = (e, (ρ, σ)))
    end
    for (k, v) in sort(collect(res); by = first)
        println("RESULT\t", join(k, "\t"), "\t", v[1], "\t", repr(v[2]))
    end
    @printf("DONE worker %d of %d, %.0f s\n", w, nw, time() - t0)
    return
end

function scan_summary(files)
    res = Dict{Any, Tuple{Float64, String}}()
    for file in files, line in eachline(file)
        startswith(line, "RESULT\t") || continue
        c = split(line, '\t')
        key = (c[2], c[3], parse(Int, c[4]), parse(Int, c[5]))
        e = parse(Float64, c[6])
        old = get(res, key, (-1.0, ""))
        e > old[1] && (res[key] = (e, c[7]))
    end
    println("type\tK\tbound basis\t10 × basis\tbound\tmeasured s²_max exponent\tsrc exponent\tmax s2 error up to it (at q)\tmax nmax error\tmax items error\tfirst failure above")
    for Ts in ("Float32", "Float64"), K in ORDERS
        T = Ts == "Float32" ? Float32 : Float64
        b = B.point_bound(b88_x(T), T, K)
        qs = sort([k[4] for k in keys(res) if k[1] == "s2" && k[2] == Ts && k[3] == K])
        isempty(qs) && continue
        qstar, worst, worstq, fail = -1, 0.0, -1, ""
        for q in qs
            e, at = res[("s2", Ts, K, q)]
            if e <= b
                qstar = q
                e > worst && ((worst, worstq) = (e, q))
            else
                fail = @sprintf("q = %d, error %.4g at %s", q, e, at)
                break
            end
        end
        mx(kind, ok = q -> true) = maximum((v[1] for (k, v) in res if k[1] == kind && k[2] == Ts && k[3] == K && ok(k[4])); init = -1.0)
        basis = max(mx("s2", q -> q <= 64), mx("nmax"), mx("items", q -> q <= 1))
        @printf("%s\t%d\t%.4g\t%.4g\t%.4g\t%d\t%d\t%.4g (%d)\t%.4g\t%.4g\t%s\n", Ts, K, basis, 10 * basis, b, qstar, exponent(PureXC._b88_x_s2_max(T, Val(K))), worst, worstq, mx("nmax"), mx("items"), fail)
    end
    println()
    println("Float64 bound basis: order, kind, error, point (ρ, σ), largest channel y₀ = x_σ² there, cancellation of h(y(n)) at that y₀ and order")
    for K in ORDERS
        cands = [(v[1], k[1], v[2]) for (k, v) in res if k[2] == "Float64" && k[3] == K && ((k[1] == "s2" && k[4] <= 64) || k[1] == "nmax" || (k[1] == "items" && k[4] <= 1))]
        e, kind, at = maximum(cands)
        ρ, σ = eval(Meta.parse(at))
        y0 = largest_y0(b88_x(), ρ, σ)
        @printf("%d\t%s\t%.4g\t%s\t%.4g\t%.3g\n", K, kind, e, at, Float64(y0), y0 > 0 ? composition_factors(y0, K)[K + 1] : NaN)
    end
    return
end

# The departure of v2sigma2 at σ = σ_thr² (the floor value of rule 3) from its limit at σ → 0, 4γβ²n⁻⁴
# (restricted, (E3)) and 2γβ²n_σ⁻⁴ (per channel, (E1)), in 2000-bit BigFloat from the spec
# formulas, at the densities of the item "b88_x v2sigma2 at the σ floor".
function scan_floor()
    f = b88_x()
    floor = f.thresholds.sigma_floor
    for n in (3.0e-15, 1.0e-12, 1.0e-10, 1.0e-6, 1.0)
        r, p = setprecision(BigFloat, 2000) do
            σ = variable(Val(1), Val(2), Val(1), BigFloat(floor))
            nb, b, g = BigFloat(n), BigFloat(f.β), BigFloat(f.γ)
            cx, c2 = 3 / BigFloat(4) * cbrt(6 / BigFloat(π)), cbrt(BigFloat(2))
            x = sqrt(σ) / nb^(4 // 3)
            u = c2 * x
            e = -cx / c2 * nb^(4 // 3) - c2 * b * nb^(4 // 3) * x * x / (1 + g * c2 * b * x * log(u + sqrt(1 + u * u)))
            ec = -nb^(4 // 3) * (cx + b * x * x / (1 + g * b * x * log(x + sqrt(1 + x * x))))
            (2 * e.c[3] / (4 * g * b^2 / nb^4) - 1, 2 * ec.c[3] / (2 * g * b^2 / nb^4) - 1)
        end
        @printf("n = %.3g: v2sigma2 at the floor / limit − 1: restricted %.4g, per channel (n_σ = n) %.4g\n", n, Float64(r), Float64(p))
    end
    return
end

# For each type and order K, the largest q at which |c_K| of h(y) at y₀ = 4(6π²)^(2/3)·2^q, the x_σ² of
# s_σ² = 2^q, is at least floatmin(T): c_K from c₀, c₁ and the recurrence of `_b88_h_recurrence` in
# 4096-bit BigFloat. Above it c_K, about h(y₀)·y₀^(−K), is subnormal in T.
function scan_underflow()
    for T in (Float32, Float64)
        qs = map(K -> underflow_q(T, K), ORDERS)
        println(T, ": largest q with |c_K| ≥ floatmin, K = 0 … 10: ", Tuple(qs))
    end
    return
end

# The cancellation in the series of h(y) in the density: at n_σ = 1/2 and s_σ² = 3 (y₀ = 3·4(6π²)^(2/3)),
# h(y(n)) with y(n) = y₀·(n/n_σ)^(−8/3) as `compose` forms it from h's coefficients c_j and the series
# of y in n (seed scale n_σ), in 256-bit BigFloat. Per order, the ratio of the composite with |c_j|
# and the coefficients of |y − y₀| to the magnitude of the composite: the growth of a rounding
# error of the terms relative to the result.
function scan_composition()
    y0 = 3 * 4 * cbrt(6 * big(π)^2)^2
    println("cancellation of h(y(n)) per order 0 … 10 at n_σ = 1/2, s_σ² = 3: ", join((@sprintf("%.3g", x) for x in composition_factors(y0, 10)), " "))
    return
end

# The ratio, per order 0 … K, of the composite with |c_j| and the coefficients of |y − y₀| to the
# magnitude of h(y(n)), y(n) = y₀·(n/n_σ)^(−8/3) with seed scale n_σ, in 256-bit BigFloat. It
# depends on y₀ alone.
function composition_factors(y0, K)
    c = B.h_exact(y0, K)
    n0 = big(0.5)
    u = variable(Val(1), Val(K), Val(1), n0, n0)
    y = big(y0) * (u / n0)^(-8 // 3)
    t = y - big(y0)
    tabs = typeof(t)(ntuple(i -> abs(t.c[i]), Val(K + 1)))
    habs = PureTaylor.compose(tabs + big(y0), ntuple(i -> abs(BigFloat(c[i])), Val(K + 1)), big(1.0))
    h = PureTaylor.compose(y, ntuple(i -> BigFloat(c[i]), Val(K + 1)), big(1.0))
    return [Float64(habs.c[i] / abs(h.c[i])) for i in 1:(K + 1)]
end

# The largest y₀ = x_σ² over the channels of the point (ρ, σ) above n_thr, with σ_σσ raised to the
# floor; restricted, that of the channel n/2.
function largest_y0(f, ρ, σ)
    t, fl = big(f.thresholds.density), big(f.thresholds.sigma_floor)
    ρ isa Tuple || return max(big(σ), fl) / 4 / (big(ρ) / 2)^(8 // 3)
    ys = [max(big(s), fl) / big(n)^(8 // 3) for (n, s) in ((ρ[1], σ[1]), (ρ[2], σ[3])) if big(n) > t]
    return isempty(ys) ? big(0) : maximum(ys)
end

# The measured values behind the (b) and (c) comparisons of the b88_x items "v2sigma2 at the σ
# floor", "gradient in β", "mixed ρ–σ partials" and "forms against the plain spec formulas"; and
# for the first, the largest y₀ = x_σ² at the floor over its densities and the cancellation of the
# σσ coefficients on its path: for y·h(y), the inverse of 1 + γβ·y·h and y times that inverse,
# the ratio of the sum of the magnitudes of the terms of the σ² coefficient to the magnitude of
# their sum (h's coefficients from `h_exact`; y is linear in σ).
function scan_margins()
    w = B.floor_v2sigma2_errors()
    @printf("v2sigma2 at the floor, relative error in eps: restricted %.3g, channel %.3g, restricted limit %.3g, channel limit %.3g\n", w[:restricted], w[:channel], w[:restricted_limit], w[:channel_limit])
    f = b88_x()
    fl = big(f.thresholds.sigma_floor)
    gb = big(f.γ) * big(f.β)
    worst_y, worst_ratio = big(0.0), big(0.0)
    for n in B.FLOOR_DENSITIES, y0 in (cbrt(big(4)) * fl / big(n)^(8 // 3), fl / big(n)^(8 // 3))
        c = B.h_exact(y0, 2)
        ratio(a, b) = (abs(a) + abs(b)) / abs(a + b)
        w0, w1, w2 = gb * y0 * c[1], gb * (c[1] + y0 * c[2]), gb * (c[2] + y0 * c[3])
        i1 = -w1 / (1 + w0)^2
        i2a, i2b = -w2 / (1 + w0)^2, w1^2 / (1 + w0)^3
        r = max(ratio(c[2], y0 * c[3]), ratio(i2a, i2b), ratio(i1, y0 * (i2a + i2b)))
        worst_y, worst_ratio = max(worst_y, y0), max(worst_ratio, r)
    end
    @printf("  largest y0 at the floor %.3g; largest cancellation ratio of a σ² coefficient %.4g\n", Float64(worst_y), Float64(worst_ratio))
    hb = maximum(B.FLOOR_DENSITIES) do n
        maximum((cbrt(4.0) * f.thresholds.sigma_floor / n^(8 / 3), f.thresholds.sigma_floor / n^(8 / 3))) do y0
            E, c = B.h_bound(y0, 2), B.h_exact(y0, 2)
            maximum(Float64(2 * E[j] / abs(c[j]) / eps()) for j in 1:3)
        end
    end
    @printf("  largest bound 2·h_bound of h's coefficients c₀ … c₂ at those y0, relative, in eps: %.4g\n", hb)
    @printf("gradient in β, relative error in eps: max %.3g\n", maximum(B.beta_gradient_errors()))
    @printf("mixed ρ–σ partials, relative to the largest entry of the field: max %.3g\n", Float64(B.mixed_partial_errors()))
    @printf("forms against the plain spec formulas, eps of 256-bit BigFloat: max %.4g\n", maximum(B.plain_errors()))
    return
end


# LYP (`src/gga/lyp_c.jl`). The same measurements as for `b88_x`, with the reduced gradient s² of
# `_lyp_c_s2_max` (σ/(4(3π²)^(2/3)·n^(8/3)) at the total density, `lyp_gradient` of BLYPReference)
# and the points of `lyp_sweep_points`, which add the densities where e^(−cm) leaves the domain of
# `fast_exp` and underflows:
# - "s2": s² of 2^q for every q from 0 to exponent(floatmax(T)), and 3/4 and 1 − 2^−10 of it for q
#   within 16 of the top, restricted; for q a multiple of 4 at the splits (n, 0), (n/2, n/2),
#   (3n/4, n/4) and (n, 1e-6); for q ∈ {0, 16, 32, 64}, for q a multiple of 4 within 160 of the top and
#   for q within 12 of the top at every point of `lyp_sweep_points`; at the densities n_thr, 2n_thr,
#   3e-11, 4e-11, 4.7e-11, 5e-11, 5.5e-11 and 6.4e-11 (cm from 786 to 640), 1e-10, 2e-10, 5e-10, 1e-9,
#   2e-9 and 5e-9 (cm from 546 to 148), 1e-8, 1e-6, 2^−20, 1, 2^16,
#   2^64, 2^128, 2^256 and n_max (Float64) or n_thr, 2n_thr, 1e-8, 2.6e-8, 2^−20, 1, 2^16, 2^32 and
#   n_max (Float32). e is affine in σ: the errors change with q only where its σ terms come to
#   dominate it, from s² near 2^440 at densities from 1e-10 to 1e-9;
# - "nmax": as for `b88_x`, with `lyp_sweep_points`;
# - a polarized point whose total density, summed exactly and in T, lies on different sides of
#   n_thr is skipped (`straddles`): rule 1 cuts it off in one evaluation and not in the other;
# - "items": the points of "lyp_c at orders 0 to 10" (`lyp_sweep_points` at s² of 0, 1 and
#   1 − 2^−10 of the limit in src, recorded as 0, 1 and 2).
#
#     julia --project=PureXC/test PureXC/test/scans/gga_domain.jl lyp-run W NW > lyp_W.txt
#     julia --project=PureXC/test PureXC/test/scans/gga_domain.jl lyp-summary lyp_*.txt
#     julia --project=PureXC/test PureXC/test/scans/gga_domain.jl lyp-composition
#     julia --project=PureXC/test PureXC/test/scans/gga_domain.jl lyp-margins
#
# `lyp-summary` prints per type and order the bound basis, the measured s²_max and the first failure
# above it, as `summary` does, per order the point of the Float64 basis maximum, and per spin case,
# type and order the measured s²_max and the largest error at the n_max points.

function lyp_densities(T, K)
    nmax = PureXC._gga_density_max(lyp_c(T), T, Val(K))
    T === Float64 && return [1.0e-14, 2.0e-14, 3.0e-11, 4.0e-11, 4.7e-11, 5.0e-11, 5.5e-11, 6.4e-11, 1.0e-10, 2.0e-10, 5.0e-10, 1.0e-9, 2.0e-9, 5.0e-9, 1.0e-8, 1.0e-6, 2.0^-20, 1.0, 2.0^16, 2.0^64, 2.0^128, 2.0^256, nmax]
    return [1.0f-14, 2.0f-14, 1.0f-8, 2.6f-8, 2.0f0^-20, 1.0f0, 2.0f0^16, 2.0f0^32, nmax]
end

function lyp_all_points()
    out = Any[]
    for T in (Float32, Float64), K in ORDERS
        qmax = exponent(floatmax(T))
        sweep = B.lyp_sweep_points(T, K)
        for n in lyp_densities(T, K), q in 0:qmax
            gs = q >= qmax - 16 ? big(2.0)^q .* (1, big(3) / 4, 1 - big(2.0)^-10) : (big(2.0)^q,)
            for g in gs
                push!(out, ("s2", T, K, q, n, B.lyp_gradient(T, n, g)))
                if q % 4 == 0
                    for ρ in ((n, zero(T)), (n / 2, n / 2), (n / 4 * 3, n / 4), (n, T(1.0e-6)))
                        push!(out, ("s2", T, K, q, ρ, B.lyp_gradient(T, ρ, g)))
                    end
                end
            end
        end
        for q in unique([0, 16, 32, 64, filter(q -> q % 4 == 0, (qmax - 160):qmax)..., (qmax - 12):qmax...]), ρ in sweep
            push!(out, ("s2", T, K, q, ρ, B.lyp_gradient(T, ρ, big(2.0)^q)))
        end
        P = exponent(PureXC._gga_density_max(T, Val(K)))
        for p in (P - 3):P, ρ in sweep
            x = ρ isa Tuple ? ρ : ldexp(one(T), p)
            ρ isa Tuple && (s = ldexp(one(T), p) / (ρ[1] + ρ[2]); x = (ρ[1] * s, ρ[2] * s))
            for g in (big(0), big(1), big(2.0)^8, big(2.0)^32)
                push!(out, ("nmax", T, K, p, x, B.lyp_gradient(T, x, g)))
            end
        end
        lim = big(PureXC._lyp_c_s2_max(T, Val(K))) * (1 - big(2.0)^-10)
        for ρ in sweep, (i, g) in enumerate((big(0), big(1), lim))
            push!(out, ("items", T, K, i - 1, ρ, B.lyp_gradient(T, ρ, g)))
        end
    end
    return unique(filter(p -> all(isfinite, p[6]) && all(isfinite, p[5]) && !B.straddles(lyp_c(p[2]), p[5]), out))
end

function lyp_scan_points(w, nw)
    pts = lyp_all_points()
    res = Dict{Any, Tuple{Float64, Any}}()
    t0 = time()
    for i in eachindex(pts)
        mod(i, nw) == w || continue
        kind, T, K, q, ρ, σ = pts[i]
        f = lyp_c(T)
        got = PureXC._xc_derivatives_unchecked(f, Val(K), ρ, σ)
        e = B.point_error(f, K, ρ, σ; allow = B.point_bound(f, T, K), got)
        key = (kind, string(T), K, q, ρ isa Tuple ? "polarized" : "restricted")
        old = get(res, key, (-1.0, nothing))
        e > old[1] && (res[key] = (e, (ρ, σ)))
    end
    for (k, v) in sort(collect(res); by = first)
        println("RESULT\t", join(k, "\t"), "\t", v[1], "\t", repr(v[2]))
    end
    @printf("DONE worker %d of %d, %.0f s\n", w, nw, time() - t0)
    return
end

# The largest q of the "s2" entries of `res` (keyed by (kind, type, K, q)) such that every entry
# with q' ≤ q is within the bound b, with the largest error up to it, its q, and the first failure.
function lyp_s2_limit(res, Ts, K, b)
    qs = sort([k[4] for k in keys(res) if k[1] == "s2" && k[2] == Ts && k[3] == K])
    qstar, worst, worstq, fail = -1, 0.0, -1, ""
    for q in qs
        e, at = res[("s2", Ts, K, q)]
        if e <= b
            qstar = q
            e > worst && ((worst, worstq) = (e, q))
        else
            fail = @sprintf("q = %d, error %.4g at %s", q, e, at)
            break
        end
    end
    return qstar, worst, worstq, fail
end

function lyp_scan_summary(files)
    res = Dict{Any, Tuple{Float64, String}}()
    byspin = Dict("restricted" => Dict{Any, Tuple{Float64, String}}(), "polarized" => Dict{Any, Tuple{Float64, String}}())
    for file in files, line in eachline(file)
        startswith(line, "RESULT\t") || continue
        c = split(line, '\t')
        key = (c[2], c[3], parse(Int, c[4]), parse(Int, c[5]))
        e = parse(Float64, c[7])
        for d in (res, byspin[c[6]])
            old = get(d, key, (-1.0, ""))
            e > old[1] && (d[key] = (e, c[8]))
        end
    end
    println("type\tK\tbound basis\t10 × basis\tbound\tmeasured s²_max exponent\tsrc exponent\tmax s2 error up to it (at q)\tmax nmax error\tmax items error\tfirst failure above")
    for Ts in ("Float32", "Float64"), K in ORDERS
        T = Ts == "Float32" ? Float32 : Float64
        b = B.point_bound(lyp_c(T), T, K)
        qs = sort([k[4] for k in keys(res) if k[1] == "s2" && k[2] == Ts && k[3] == K])
        isempty(qs) && continue
        qstar, worst, worstq, fail = -1, 0.0, -1, ""
        for q in qs
            e, at = res[("s2", Ts, K, q)]
            if e <= b
                qstar = q
                e > worst && ((worst, worstq) = (e, q))
            else
                fail = @sprintf("q = %d, error %.4g at %s", q, e, at)
                break
            end
        end
        mx(kind, ok = q -> true) = maximum((v[1] for (k, v) in res if k[1] == kind && k[2] == Ts && k[3] == K && ok(k[4])); init = -1.0)
        basis = max(mx("s2", q -> q <= 64), mx("nmax"), mx("items", q -> q <= 1))
        @printf("%s\t%d\t%.4g\t%.4g\t%.4g\t%d\t%d\t%.4g (%d)\t%.4g\t%.4g\t%s\n", Ts, K, basis, 10 * basis, b, qstar, exponent(PureXC._lyp_c_s2_max(T, Val(K))), worst, worstq, mx("nmax"), mx("items"), fail)
    end
    println()
    println("Float64 bound basis: order, kind, error, point (ρ, σ)")
    for K in ORDERS
        cands = [(v[1], k[1], v[2]) for (k, v) in res if k[2] == "Float64" && k[3] == K && ((k[1] == "s2" && k[4] <= 64) || k[1] == "nmax" || (k[1] == "items" && k[4] <= 1))]
        e, kind, at = maximum(cands)
        @printf("%d\t%s\t%.4g\t%s\n", K, kind, e, at)
    end
    println()
    println("spin\ttype\tK\tmeasured s²_max exponent\tfirst failure above\tlargest error at the n_max points (family n_max exponent)")
    for spin in ("restricted", "polarized"), Ts in ("Float32", "Float64"), K in ORDERS
        T = Ts == "Float32" ? Float32 : Float64
        d = byspin[spin]
        qstar, _, _, fail = lyp_s2_limit(d, Ts, K, B.point_bound(lyp_c(T), T, K))
        nm = maximum((v[1] for (k, v) in d if k[1] == "nmax" && k[2] == Ts && k[3] == K); init = -1.0)
        @printf("%s\t%s\t%d\t%d\t%s\t%.4g (%d)\n", spin, Ts, K, qstar, fail, nm, exponent(PureXC._gga_density_max(T, Val(K))))
    end
    return
end


# The cancellation in the series of e^(−cm), m = n^(−1/3), in the density, at n = 1e-6, 1e-8 and
# 5e-11: the composite exp(y(n)), y = −c·n^(−1/3), with seed scale n, in 256-bit BigFloat. Per order
# 0 … 10, the ratio of the composite of e^(y₀) with the magnitudes of the coefficients of y − y₀ to
# the magnitude of the composite: the growth of a rounding error of the terms relative to the result.
function lyp_scan_composition()
    c = big(lyp_c().c)
    for n0 in (1.0e-6, 1.0e-8, 5.0e-11)
        nb = big(n0)
        u = variable(Val(1), Val(10), Val(1), nb, nb)
        y = -c * u^(-1 // 3)
        y0 = PureTaylor.value(y)
        t = y - y0
        tabs = typeof(t)(ntuple(i -> abs(t.c[i]), Val(11)))
        h, habs = exp(y), exp(y0) * exp(tabs)
        @printf("n = %.3g (cm = %.4g): cancellation of e^(−cm) per order 0 … 10: %s\n", n0, Float64(-y0), join((@sprintf("%.3g", Float64(habs.c[i] / abs(h.c[i]))) for i in 1:11), " "))
    end
    return
end

# The measured values behind the (b) and (c) comparisons of the lyp_c items "(E4) against (E1)",
# "parameter gradients", "forms against the plain spec formulas", "fully polarized" and "at low
# density".
function lyp_scan_margins()
    r = B.e4_e1_ratios()
    np = length(B.E4_E1_POINTS)
    for K in 0:3
        xs = [r[4 * (i - 1) + K + 1] for i in 1:np]
        i = argmax(xs)
        @printf("(E4) against (E1), K = %d: largest |r − m|/(eps·(|r| + Σ|terms|)) %.3g at %s\n", K, xs[i], repr(B.E4_E1_POINTS[i]))
    end
    cancel = map(B.E4_E1_POINTS) do (n, σ)
        p = xc_derivatives(lyp_c(), Val(3), (n / 2, n / 2), (σ / 4, σ / 4, σ / 4))
        mp = B.restricted_from_polarized(p, 3)
        maximum(Float64(v[2] / abs(v[1])) for v in values(mp) if !iszero(v[1]))
    end
    i = argmax(cancel)
    @printf("  largest cancellation Σ|terms|/|m| of a mapped field %.3g at %s\n", cancel[i], repr(B.E4_E1_POINTS[i]))
    # The cancellation of the six terms of the polarized σ bracket W·S at n_α = n_β = n/2,
    # σ_αα = σ_αβ = σ_ββ = σ/4 (values, with W = 1): Σ|terms|/|sum|.
    bracket = map(B.E4_E1_POINTS) do (n, σ)
        nb, s = big(n), big(σ) / 4
        m = nb^(-1 // 3)
        c, d = big(lyp_c().c), big(lyp_c().d)
        δ = c * m + d * m / (1 + d * m)
        x, P = big(1) / 2, big(1) / 4
        t = (P * (47 - 7δ) / 18 * 4s, -P * (45 - δ) / 18 * 2s, -P * (δ - 11) / 9 * s, -4s / 3, -x^2 * s, -x^2 * s)
        Float64(sum(abs, t) / abs(sum(t)))
    end
    i = argmax(bracket)
    @printf("  largest cancellation of the polarized σ bracket at those points %.3g at %s\n", bracket[i], repr(B.E4_E1_POINTS[i]))
    # The cancellation of the polarized σ terms as src evaluates them, S = c_αα·σ_αα + c_αβ·σ_αβ +
    # c_ββ·σ_ββ with c_αα = P·((1 − 3δ)/9 − (δ − 11)/9·x_α) − x_β², c_αβ = P·(47 − 7δ)/9 − 4/3, at
    # n_α = n_β = n/2, σ_αα = σ_αβ = σ_ββ = σ/4 (values): the sum of the magnitudes of the eight
    # elementary terms over |S|, and the cancellation within c_αβ alone.
    regrouped = map(B.E4_E1_POINTS) do (n, σ)
        nb, s = big(n), big(σ) / 4
        m = nb^(-1 // 3)
        c, d = big(lyp_c().c), big(lyp_c().d)
        δ = c * m + d * m / (1 + d * m)
        x, P = big(1) / 2, big(1) / 4
        ta = (P * (1 - 3δ) / 9 * s, -P * (δ - 11) / 9 * x * s, -x^2 * s)
        tb = (P * (47 - 7δ) / 9 * s, -4s / 3)
        S = 2 * sum(ta) + sum(tb)
        (Float64((2 * sum(abs, ta) + sum(abs, tb)) / abs(S)), Float64(sum(abs, tb) / abs(sum(tb))))
    end
    i = argmax(first.(regrouped))
    @printf("  largest cancellation of the σ terms as evaluated (regrouped) %.3g at %s; within c_αβ at most %.3g\n", regrouped[i][1], repr(B.E4_E1_POINTS[i]), maximum(last.(regrouped)))
    g = B.lyp_parameter_gradient_errors()
    @printf("parameter gradients (b, c, d × %d points), relative error in eps: max %.3g\n", length(B.LYP_GRADIENT_POINTS), maximum(g))
    p = B.lyp_plain_errors()
    i = argmax(p)
    @printf("forms against the plain spec formulas, eps of 256-bit BigFloat: max %.4g at %s\n", p[i], repr(B.LYP_PLAIN_POINTS[i]))
    ρ, σ = (1.0e3, 1.0e-14), (1.0, 0.0, 0.0)
    zk = xc_derivatives(lyp_c(), Val(0), ρ, σ).e / (ρ[1] + ρ[2])
    want = B.plain_lyp(0, ρ, σ).e / (big(ρ[1]) + big(ρ[2]))
    @printf("fully polarized zk at (1e3, 1e-14), σ_αα = 1: %.17g, exact %.17g, relative error %.3g eps\n", zk, Float64(want), Float64(abs(zk - want) / abs(want) / eps()))
    # The terms of e = A + B₀ + B_σ (`reference_scales`) at order 0, from `exact_big`.
    function terms(ρ, σ)
        fb = B.exact_big(lyp_c())
        ev(f, x) = B.U(f, Val(0), map(big, ρ), x).e
        A = ev(PureXC.LYPCorrelation{BigFloat}(fb.a, big(0), fb.c, fb.d, fb.thresholds), map(big, σ))
        e0 = ev(fb, zero.(map(big, σ)))
        Bc = [ev(fb, ntuple(i -> i == c ? big(σ[i]) : big(0), 3)) - e0 for c in 1:3]
        return A, e0 - A, Bc
    end
    A, B0, Bc = terms(ρ, σ)
    @printf("  there cm = %.4g, and the σ term is %.3g of the term B₀ with e^(−cm) at σ = 0\n", Float64(big(lyp_c().c) * (big(ρ[1]) + big(ρ[2]))^(-1 // 3)), Float64(abs(sum(Bc)) / abs(B0)))
    ρ, σ = (0.0078125, 0.00078125), (1.3676059f14, 3.1739323f12, 2.9464176f11)
    A, B0, Bc = terms(ρ, Float64.(σ))
    @printf("cancellation of the σ terms at %s: Σ|B_c|/|ΣB_c| = %.4g\n", repr((ρ, σ)), Float64(sum(abs, Bc) / abs(sum(Bc))))
    for (T, ns) in B.LYP_LOW_DENSITIES
        worst = maximum(B.point_error(lyp_c(T), K, n, s; allow = 0) for n in ns for K in 0:4 for s in (T(1.0e-20), B.lyp_gradient(T, n, big(1))))
        @printf("low density, %s, orders 0 to 4: largest point_error %.3g eps\n", T, worst)
    end
    for (T, ns) in B.LYP_LOW_DENSITIES
        worst, at = 0.0, nothing
        for n in ns, s in (T(1.0e-20), B.lyp_gradient(T, n, big(1))), K in 0:2, (name, g, w, cm) in B.lyp_entries(T, n, s, K)
            e = B.entry_error(T, g, w)
            e > worst && ((worst, at) = (e, (n, s, K, name, cm)))
        end
        @printf("low density, %s, orders 0 to 2: largest per-entry relative error %.4g eps at (n, σ, K, field, cm) = %s, %.3g·cm\n", T, worst, repr(at), worst / at[5])
    end
    return
end

# Mode `entry`: the per-entry criterion of the test module PerEntry (test/per_entry_tests.jl,
# `entries_ok`: each entry against its own exact value, 1e-6 relative in Float64, `float32_bound` in
# Float32; the exact value at 512 bits, without the 1024-bit check of `entries_ok`) at the top of
# each order's domain, for b88_x, lyp_c, pbe_x and pbe_c. For T, K and the functional's gradient
# limit 2^Q (s²_max of b88_x, lyp_c and pbe_x, t²_max of pbe_c): the gradient 2^q, 3/4 of it and
# 1 − 2^−10 of it for q ∈ {Q − 1, Q} ("top"), at the densities of `densities` (lyp_c:
# `lyp_densities`), restricted and at the splits (n, 0), (n/2, n/2), (3n/4, n/4) and (n, 1e-6); and
# n = 2^p for p ∈ {P − 1, P}, P the exponent of n_max, restricted and at the splits of
# `sweep_points`, at the gradients 0, 1 and 2^8 ("nmax"). Polarized points are taken at orders 0 to
# 4 only (`ENTRY_POLARIZED_ORDERS`): the oracle of an order-10 polarized point, a series of 3003
# coefficients in BigFloat, takes minutes. A point is evaluated in the domain only (`_inputs_ok`).
# `entry F W NW` prints, for the points of index W modulo NW, one line per failing point with its
# worst entry, and per (kind, T, K) the count of points and failures; `entry-summary files...`
# merges them.
let ex = Meta.parseall(read(joinpath(dirname(@__DIR__), "per_entry_tests.jl"), String))
    modex = only(filter(e -> Meta.isexpr(e, :macrocall) && e.args[1] == Symbol("@testmodule") && e.args[3] == :PerEntry, ex.args))
    Core.eval(Main, Expr(:module, true, modex.args[3], modex.args[4]))
end
let ex = Meta.parseall(read(joinpath(dirname(@__DIR__), "pbe_tests.jl"), String))
    modex = only(filter(e -> Meta.isexpr(e, :macrocall) && e.args[1] == Symbol("@testmodule") && e.args[3] == :PBEReference, ex.args))
    Core.eval(Main, Expr(:module, true, modex.args[3], modex.args[4]))
end
const ENTRY_POLARIZED_ORDERS = 0:4
const ENTRY_BUILDS = Dict("b88_x" => b88_x, "lyp_c" => lyp_c, "pbe_x" => pbe_x, "pbe_c" => pbe_c)

entry_limit(f::PureXC.B88Exchange, T, K) = exponent(PureXC._b88_x_s2_max(T, Val(K)))
entry_limit(f::PureXC.LYPCorrelation, T, K) = exponent(PureXC._lyp_c_s2_max(T, Val(K)))
entry_limit(f::PureXC.PBEExchange, T, K) = exponent(PureXC._pbe_x_s2_max(T, Val(K)))
entry_limit(f::PureXC.PBECorrelation, T, K) = exponent(PureXC._pbe_c_t2_max(T, Val(K)))

entry_gradient(f::PureXC.B88Exchange, T, ρ, g) = B.gradient(T, ρ, g)
entry_gradient(f::PureXC.LYPCorrelation, T, ρ, g) = B.lyp_gradient(T, ρ, g)
entry_gradient(f, T, ρ, g) = PBEReference.gradient(f, T, ρ, g)

entry_densities(f::PureXC.LYPCorrelation, T, K) = lyp_densities(T, K)
entry_densities(f, T, K) = densities(T, K)

function entry_points(name)
    build = ENTRY_BUILDS[name]
    out = Any[]
    for T in (Float32, Float64), K in ORDERS
        f = build(T)
        Q = entry_limit(f, T, K)
        for n in entry_densities(f, T, K), q in (Q - 1):Q, g in big(2.0)^q .* (1, big(3) / 4, 1 - big(2.0)^-10)
            for ρ in (n, (n, zero(T)), (n / 2, n / 2), (n / 4 * 3, n / 4), (n, T(1.0e-6)))
                push!(out, ("top", T, K, q, ρ, entry_gradient(f, T, ρ, g)))
            end
        end
        P = exponent(PureXC._gga_density_max(f, T, Val(K)))
        for p in (P - 1):P, ρ in B.sweep_points(f, T, K)
            x = ρ isa Tuple ? ρ : ldexp(one(T), p)
            ρ isa Tuple && (s = ldexp(one(T), p) / (ρ[1] + ρ[2]); x = (ρ[1] * s, ρ[2] * s))
            for g in (big(0), big(1), big(2.0)^8)
                push!(out, ("nmax", T, K, p, x, entry_gradient(f, T, x, g)))
            end
        end
    end
    ok(p) = (p[5] isa Real || p[3] in ENTRY_POLARIZED_ORDERS) && all(isfinite, p[6]) && all(isfinite, p[5]) && !B.straddles(build(p[2]), p[5]) && PureXC._inputs_ok(build(p[2]), Val(p[3]), p[5], p[6])
    return unique(filter(ok, out))
end

# The worst entry of `entries_ok` at one point: (ratio of error to bound, field, index, error,
# exact), ratio 0 where every entry passes.
function entry_worst(f, K, ρ, σ)
    got = xc_derivatives(f, Val(K), ρ, σ)
    T = typeof(got.e)
    want = PerEntry.exact_at(PerEntry.exact_spec, f, Val(K), (ρ, σ), 512)
    err = PerEntry.entrywise((g, w) -> PerEntry.entry_error(g, w, T), got, want)
    bnd = T === Float64 ? map(v -> v isa Tuple ? map(_ -> 1.0e-6, v) : 1.0e-6, err) :
        map(v -> v isa Tuple ? map(b -> b * eps(Float32), v) : v * eps(Float32), PerEntry.float32_bound(f, Val(K), ρ, σ))
    worst = (0.0, :none, 0, 0.0, 0.0)
    for k in keys(err), (i, (e, b, w)) in enumerate(zip(PerEntry.flat(err[k]), PerEntry.flat(bnd[k]), PerEntry.flat(want[k])))
        (iszero(e) || (isfinite(e) && e <= b)) && continue
        r = isfinite(e) ? e / b : Inf
        r > worst[1] && (worst = (r, k, i, e, Float64(w)))
    end
    return worst
end

function scan_entry(name, w, nw)
    pts = entry_points(name)
    build = ENTRY_BUILDS[name]
    counts = Dict{Any, Vector{Int}}()
    t0 = time()
    for i in eachindex(pts)
        mod(i, nw) == w || continue
        kind, T, K, q, ρ, σ = pts[i]
        r = entry_worst(build(T), K, ρ, σ)
        key = (name, kind, string(T), K)
        c = get!(counts, key, [0, 0])
        c[1] += 1
        if r[1] > 0
            c[2] += 1
            println("FAIL\t", join(key, "\t"), "\t", q, "\t", ρ isa Tuple ? "polarized" : "restricted", "\t", r[2], "[", r[3], "]\t", r[4], "\t", r[5], "\t", repr((ρ, σ)))
        end
    end
    for (k, v) in sort(collect(counts); by = string)
        println("COUNT\t", join(k, "\t"), "\t", v[1], "\t", v[2])
    end
    @printf("DONE %s worker %d of %d, %.0f s\n", name, w, nw, time() - t0)
    return
end

# b88_x on both sides of y_l = `_B88_LARGE_Y`: the largest ratio of an entry's error to its bound
# (`entries_ok`), per band of x_σ² ∈ [2^q, 2^(q+1)) for q from −2 to 14 (every 1/16 of a power of
# two), at n ∈ {1e-10, 1e-3, 1, 3.7, 1e5}, restricted and at the split (n, n/3) with σ_ββ = σ_αα/9,
# for the form of src (`_b88_term`) and for `_b88_small` at every x_σ² (`SmallB88`), in Float32 at
# orders 1 and 2 and in Float64 at orders 1, 2, 4 and 7. Oracle: `exact_spec` at 512 bits. Then, for
# Float64 at order 1, the largest ratio of src over the whole domain: s² = 2^q (restricted; the
# channel x_σ² is 4(3π²)^(2/3)·2^(q−2/3)) for q a multiple of 4 from 0 to 596 and every q from 600 to
# 684, times 1, 3/4 and 1 − 2^−10, at n ∈ {2.5e-15, 1e-3, 1, 2^16, 2^64, 2^128}, restricted and at the
# split (n, n/3) with σ_αα = σ/4 and σ_ββ = σ_αα/3^(8/3). Last, log₂|c₁| of `_b88_h`, c₁ = h′(y), at
# y = 2^640, 2^648, 2^649 and 2^650 in 512-bit BigFloat.
struct SmallB88{T} <: PureXC.AbstractGGA{T}
    f::PureXC.B88Exchange{T, T}
    thresholds::PureXC.Thresholds{T}
end
SmallB88(f) = SmallB88(f, f.thresholds)
PureXC._seed_scales(p::SmallB88, k::Val, ρ::NTuple{2, T}, σ::NTuple{3, T}) where {T} = PureXC._seed_scales(p.f, k, ρ, σ)
PureXC._seed_scales(p::SmallB88, k::Val, ρ::T, σ::T) where {T} = PureXC._seed_scales(p.f, k, ρ, σ)
PureXC._cutoff(p::SmallB88, ρ, σ) = PureXC._cutoff(p.f, ρ, σ)
PureXC._check_gga_domain(p::SmallB88, k::Val, ρ, σ) = PureXC._check_gga_domain(p.f, k, ρ, σ)
small_term(f, n, σ) = PureXC._b88_small(f, n, PureXC._reduced_gradient2(n, σ, one(PureXC.value(n))))
function PureXC._energy_density(p::SmallB88, ρ, σ)
    t = p.thresholds
    return -2 * small_term(p.f, PureXC._raise(ρ / 2, t.density), PureXC._raise(σ, t.sigma_floor) / 4)
end
function PureXC._energy_density(p::SmallB88, ρ::Tuple, σ::Tuple)
    t = p.thresholds
    ch(r, g) = (e = small_term(p.f, PureXC._raise(r, t.density), PureXC._raise(g, t.sigma_floor)); ifelse(PureXC.value(r) <= t.density, zero(e), e))
    return -(ch(ρ[1], σ[1]) + ch(ρ[2], σ[3]))
end

function switch_ratio(f, K, got, x)
    T = typeof(got.e)
    err, _ = PerEntry.errors_and_exact(f, Val(K), x, got)
    bnd = T === Float64 ? map(v -> v isa Tuple ? map(_ -> 1.0e-6, v) : 1.0e-6, err) :
        map(v -> v isa Tuple ? map(b -> b * eps(Float32), v) : v * eps(Float32), PerEntry.float32_bound(f, Val(K), x...))
    w = 0.0
    for k in keys(err), (e, b) in zip(PerEntry.flat(err[k]), PerEntry.flat(bnd[k]))
        w = max(w, iszero(e) ? 0.0 : (isfinite(e) ? e / b : Inf))
    end
    return w
end

function scan_b88_switch()
    @printf("y_l = %g\n", PureXC._B88_LARGE_Y)
    for (T, K) in ((Float32, 1), (Float32, 2), (Float64, 1), (Float64, 2), (Float64, 4), (Float64, 7))
        f = b88_x(T)
        sm = SmallB88(f)
        rows = String[]
        for qb in -2:14
            w_src, w_small = 0.0, 0.0
            for n in T.((1.0e-10, 1.0e-3, 1.0, 3.7, 1.0e5)), q in qb:(1 / 16):(qb + 15 / 16)
                σ = T(4 * big(2.0)^q * (big(n) / 2)^(8 // 3))
                PureXC._exchange_domain_ok(f, Val(K), n, σ) || continue
                for x in ((n, σ), ((n, n / 3), (σ, zero(T), σ / 9)))
                    w_src = max(w_src, switch_ratio(f, K, xc_derivatives(f, Val(K), x...), x))
                    w_small = max(w_small, switch_ratio(f, K, xc_derivatives(sm, Val(K), x...), x))
                end
            end
            push!(rows, @sprintf("%d: %.2g %.2g", qb, w_src, w_small))
        end
        println(T, " K=", K, " (q: src small) ", join(rows, ", "))
        flush(stdout)
    end
    f = b88_x(Float64)
    worst, at = 0.0, nothing
    for n in (2.5e-15, 1.0e-3, 1.0, 2.0^16, 2.0^64, 2.0^128), q in [0:4:596; 600:684], fr in (1, big(3) / 4, 1 - big(2.0)^-10)
        σ = Float64(big(2.0)^q * fr * PureXC._pbe_x_c3(BigFloat) * big(n)^(8 // 3))
        isfinite(σ) || continue
        for x in ((n, σ), ((n, n / 3), (σ / 4, 0.0, σ / 4 * (1 / 3)^(8 / 3))))
            PureXC._inputs_ok(f, Val(1), x...) || continue
            r = switch_ratio(f, 1, xc_derivatives(f, Val(1), x...), x)
            r > worst && ((worst, at) = (r, (q, x)))
        end
    end
    @printf("Float64 K=1 over the domain: largest ratio %.3g at q = %d, %s\n", worst, at[1], repr(at[2]))
    setprecision(BigFloat, 512) do
        for q in (640, 648, 649, 650)
            y = big(2.0)^q
            c1 = 1 / (2y * sqrt(1 + y)) - asinh(sqrt(y)) / (2y * sqrt(y))
            @printf("c₁ of _b88_h at y = 2^%d: 2^%.1f (2^(p+2)·floatmin(Float64) = 2^-967)\n", q, Float64(log2(abs(c1))))
        end
    end
    return
end

function scan_entry_summary(files)
    counts = Dict{Any, Vector{Int}}()
    fails = Dict{Any, Dict{String, Int}}()
    for file in files, line in eachline(file)
        c = split(line, '\t')
        if c[1] == "COUNT"
            v = get!(counts, Tuple(c[2:5]), [0, 0])
            v[1] += parse(Int, c[6])
            v[2] += parse(Int, c[7])
        elseif c[1] == "FAIL"
            d = get!(fails, Tuple(c[2:5]), Dict{String, Int}())
            tag = string("q ", c[6], " ", c[7], " ", c[8])
            d[tag] = get(d, tag, 0) + 1
        end
    end
    println("function\tkind\ttype\tK\tpoints\tfailing\tfailing points by q (or p), spin and worst entry")
    for (k, v) in sort(collect(counts); by = kv -> (kv[1][1], kv[1][2], kv[1][3], parse(Int, kv[1][4])))
        d = get(fails, k, Dict{String, Int}())
        println(join(k, "\t"), "\t", v[1], "\t", v[2], "\t", join((string(t, ": ", n) for (t, n) in sort(collect(d))), "; "))
    end
    return
end

# The domain of `p86_c` (`src/gga/p86_c.jl`), and with the modes `mpw91-…` that of `mpw91_x`
# (`src/gga/mpw91_x.jl`): for T ∈ {Float32, Float64} and K = 0 … 10, the
# per-entry error of `PerEntry.entry_errors` (each entry against its own exact value, `exact_spec`
# at 512 bits) over its bound (`p86_bound`: 1e-6 in Float64; in Float32 `float32_bound`, of the
# evaluation `xc_derivatives` makes, times eps(Float32)), at the densities n = 2^p for p from P − 3
# to P (P the exponent of the family n_max) and at 1e-15, 2^−20 and 1, restricted and at (3n/4, n/4)
# with parallel gradients, at σ = 0 and at the PBE reduced gradient s² = 2^q for q from −64 to
# exponent(floatmax(T)) in steps of 8 where σ is finite in T. `p86-summary` prints per type and
# order the largest error over its bound, the point, and the largest q with every point up to it
# within the bound (the measured s²_max; "none" where every q passes).
function p86_bound(f, k, x, T)
    T === Float64 && return nothing
    return PerEntry.float32_bound(f, k, x...)
end

function p86_points(build = p86_c)
    pts = Any[]
    for T in (Float32, Float64), K in ORDERS
        P = exponent(PureXC._gga_density_max(T, Val(K)))
        c3 = 4 * cbrt(3 * big(π)^2)^2
        for n in vcat(T[1.0e-15, 2.0^-20, 1], [ldexp(one(T), p) for p in (P - 3):P]), q in vcat(-1000, -64:8:exponent(floatmax(T)))
            σn = q == -1000 ? big(0) : big(2.0)^q * c3 * big(n)^(8 // 3)
            σ = T(σn)
            isfinite(σ) || continue
            push!(pts, (T, K, q, n, σ))
            a, b = T(n * 3 / 4), T(n / 4)
            saa, sbb = T(σn * 9 / 16), T(σn / 16)
            push!(pts, (T, K, q, (a, b), (saa, T(sqrt(big(saa)) * sqrt(big(sbb)), RoundDown), sbb)))
        end
    end
    return pts
end

function p86_scan(w, nw, build = p86_c, label = "P86")
    pts = p86_points(build)
    for i in eachindex(pts)
        (i - 1) % nw == w || continue
        T, K, q, ρ, σ = pts[i]
        f = build(T)
        x = (ρ, σ)
        got = PureXC._xc_derivatives_unchecked(f, Val(K), x...)
        err = PerEntry.entry_errors(f, Val(K), x...; got)
        bnd = p86_bound(f, Val(K), x, T)
        worst = 0.0
        for name in keys(err)
            for (j, e) in enumerate(PerEntry.flat(err[name]))
                b = isnothing(bnd) ? 1.0e-6 : PerEntry.flat(bnd[name])[j] * eps(Float32)
                worst = max(worst, iszero(e) ? 0.0 : e / b)
            end
        end
        println(label, "\t", T, "\t", K, "\t", q, "\t", worst, "\t", repr(x))
        flush(stdout)
    end
    return
end

function p86_summary(files, label = "P86")
    res = Dict{Tuple{String, Int}, Vector{Tuple{Int, Float64, String}}}()
    for file in files, line in eachline(file)
        startswith(line, label * "\t") || continue
        c = split(line, '\t')
        push!(get!(res, (c[2], parse(Int, c[3])), Tuple{Int, Float64, String}[]), (parse(Int, c[4]), parse(Float64, c[5]), c[6]))
    end
    println("type\tK\tpoints\tmax error/bound\tat\tmeasured s²_max exponent")
    for (k, v) in sort(collect(res); by = first)
        m = argmax(t -> t[2], v)
        bad = filter(t -> !(t[2] <= 1), v)
        lim = isempty(bad) ? "none" : string(maximum(t -> t[1], filter(t -> t[1] < minimum(b -> b[1], bad), v); init = -10000))
        println(k[1], "\t", k[2], "\t", length(v), "\t", @sprintf("%.4g", m[2]), "\t", m[3], "\t", lim)
    end
    return
end

if ARGS[1] == "margins"
    scan_margins()
elseif ARGS[1] == "composition"
    scan_composition()
elseif ARGS[1] == "underflow"
    scan_underflow()
elseif ARGS[1] == "floor"
    scan_floor()
elseif ARGS[1] == "run"
    scan_points(parse(Int, ARGS[2]), parse(Int, ARGS[3]))
elseif ARGS[1] == "summary"
    scan_summary(ARGS[2:end])
elseif ARGS[1] == "lyp-run"
    lyp_scan_points(parse(Int, ARGS[2]), parse(Int, ARGS[3]))
elseif ARGS[1] == "lyp-summary"
    lyp_scan_summary(ARGS[2:end])
elseif ARGS[1] == "lyp-composition"
    lyp_scan_composition()
elseif ARGS[1] == "lyp-margins"
    lyp_scan_margins()
elseif ARGS[1] == "lyp-count"
    println(length(lyp_all_points()), " points")
elseif ARGS[1] == "entry"
    scan_entry(ARGS[2], parse(Int, ARGS[3]), parse(Int, ARGS[4]))
elseif ARGS[1] == "b88-switch"
    scan_b88_switch()
elseif ARGS[1] == "b88-large"
    @printf("large-gradient form against the plain spec formulas, relative per entry: max %.3g\n", Float64(B.large_form_errors()))
elseif ARGS[1] == "entry-summary"
    scan_entry_summary(ARGS[2:end])
elseif ARGS[1] == "entry-count"
    println(length(entry_points(ARGS[2])), " points")
elseif ARGS[1] == "p86-run"
    p86_scan(parse(Int, ARGS[2]), parse(Int, ARGS[3]))
elseif ARGS[1] == "p86-summary"
    p86_summary(ARGS[2:end])
elseif ARGS[1] == "p86-count"
    println(length(p86_points()), " points")
elseif ARGS[1] == "mpw91-run"
    p86_scan(parse(Int, ARGS[2]), parse(Int, ARGS[3]), mpw91_x, "MPW91")
elseif ARGS[1] == "mpw91-summary"
    p86_summary(ARGS[2:end], "MPW91")
elseif ARGS[1] == "mpw91-count"
    println(length(p86_points(mpw91_x)), " points")
elseif ARGS[1] == "count"
    println(length(all_points()), " points")
else
    error("usage: gga_domain.jl run W NW | summary files... | count | floor | underflow | composition | margins | lyp-run W NW | lyp-summary files... | lyp-count | lyp-composition | lyp-margins | entry F W NW | entry-summary files... | entry-count F | b88-switch | b88-large | p86-run W NW | p86-summary files... | p86-count | mpw91-run W NW | mpw91-summary files... | mpw91-count")
end
