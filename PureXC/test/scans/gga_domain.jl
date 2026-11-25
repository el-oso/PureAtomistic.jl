# The measurement of the domain limits of `b88_x` (`src/gga/b88_x.jl`): s²_max(T, K), the largest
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
# - "items": the points of "b88_x at orders 0 to 10" (`sweep_points` at s² of 0, 1 and
#   1 − 2^−10 of the limit in src, recorded as 0, 1 and 2).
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
elseif ARGS[1] == "count"
    println(length(all_points()), " points")
else
    error("usage: gga_domain.jl run W NW | summary files... | count | floor | underflow | composition | margins")
end
