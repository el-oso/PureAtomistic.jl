# G of (E1) of `lda/lda_c_vwn.md`, as `_vwn_G` of `src/lda/vwn.jl` forms it and as printed. Not run
# by the test suite.
#
#     julia --project=PureXC/test PureXC/test/scans/vwn_g_forms.jl
#
# The printed form is ln[x²/X(x)] + (2b/Q)·atan(y) − r₀·(ln[(x − x₀)²/X(x)] + (2(b + 2x₀)/Q)·atan(y)),
# y = Q/(2x + b), with the logarithms as log1p((b x + c)/x²) and log1p(((−2x₀ − b) x + x₀² − c)/X),
# times A (`printed_G` below). For the five parameter sets (P, F, α of `lda_c_vwn`, P_RPA, F_RPA of
# `lda_c_vwn_rpa`), at 4001 values of x = r_s^(1/2) log-spaced over [0.01, 250] (the x of a density
# from n_thr = 1e-15 upward is at most 249) and rounded to Float32, so exact in both types:
#
# - identity: `_vwn_G` and the printed form in 512-bit BigFloat on the series of x at order 4,
#   with the sets formed at 512 bits from the printed decimals; the largest relative difference of
#   a coefficient;
# - errors: `_vwn_G` and the printed form evaluated in Float64 and in Float32 on the Taylor series
#   of x at orders 0 to 4, against the printed form evaluated in 512-bit BigFloat with the same
#   parameters converted exactly; per order, the largest relative error of a coefficient in eps
#   of the type in each decade of x, which shows how it grows with x.

using PureXC, PureTaylor, Printf

const DECIMALS = (
    ("P", ("0.0310907", "-0.10498", "3.72744", "12.9352")),
    ("F", ("0.01554535", "-0.32500", "7.06042", "18.0578")),
    ("α", ("-α", "-0.00475840", "1.13107", "13.0045")),
    ("P_RPA", ("0.0310907", "-0.409286", "13.0720", "42.7198")),
    ("F_RPA", ("0.01554535", "-0.743294", "20.1231", "101.578")),
)

function set512(d)
    return setprecision(BigFloat, 512) do
        A = d[1] == "-α" ? -1 / (6 * big(π)^2) : parse(BigFloat, d[1])
        x₀, b, c = map(s -> parse(BigFloat, s), d[2:4])
        (A, x₀, b, c, sqrt(4c - b^2), b * x₀ / (x₀^2 + b * x₀ + c))
    end
end

function printed_G(x, (A, x₀, b, c, Q, r₀))
    X = x * (x + b) + c
    t = fast_atan(Q / (2x + b))
    l1 = -fast_log1p((b * x + c) / (x * x))
    l2 = fast_log1p(((-2x₀ - b) * x + (x₀ * x₀ - c)) / X)
    return A * (l1 + 2b / Q * t - r₀ * (l2 + 2(b + 2x₀) / Q * t))
end

const XS = unique(Float32.(exp.(range(log(0.01), log(250.0); length = 4001))))
const ORDERS = 0:4
const BINS = ((0.01, 0.1), (0.1, 1.0), (1.0, 10.0), (10.0, 100.0), (100.0, 251.0))

series(x::T, ::Val{K}) where {T, K} = PureTaylor.variable(Val(1), Val(K), Val(1), x, one(T))
coeffs(t::PureTaylor.Taylor{1, K}) where {K} = [PureTaylor.coefficient(t, (k,)) for k in 0:K]

function main()
    sets = map(d -> set512(d[2]), DECIMALS)
    println("identity (512-bit, largest relative difference of a coefficient to order 4, x in [0.01, 250]):")
    setprecision(BigFloat, 512) do
        for (i, (name, _)) in enumerate(DECIMALS)
            worst = maximum(XS) do x
                a = coeffs(printed_G(series(big(x), Val(4)), sets[i]))
                g = coeffs(PureXC._vwn_G(series(big(x), Val(4)), sets[i]))
                maximum(k -> Float64(abs(g[k] - a[k]) / abs(a[k])), eachindex(a))
            end
            @printf("  %-6s %.3e\n", name, worst)
        end
    end
    worst = Dict{Any, Float64}()
    for T in (Float64, Float32), K in ORDERS
        println("\n$T order $K: largest relative coefficient error, eps($T)")
        println("  set     form       x in [0.01,0.1) [0.1,1) [1,10) [10,100) [100,250]")
        for (i, (name, _)) in enumerate(DECIMALS)
            sT = map(v -> T(v), sets[i])
            sB = map(v -> setprecision(() -> BigFloat(v), BigFloat, 512), sT)
            ep, eg = Float64[], Float64[]
            for x in XS
                xT = T(x)
                ref = setprecision(() -> coeffs(printed_G(series(BigFloat(xT), Val(K)), sB)), BigFloat, 512)
                err(g) = maximum(k -> Float64(abs(big(g[k]) - ref[k]) / abs(ref[k])) / eps(T), eachindex(ref))
                push!(ep, err(coeffs(printed_G(series(xT, Val(K)), sT))))
                push!(eg, err(coeffs(PureXC._vwn_G(series(xT, Val(K)), sT))))
            end
            for (form, v) in (("printed", ep), ("_vwn_G", eg))
                bins = map(((a, b),) -> maximum(v[(XS .>= a) .& (XS .< b)]), BINS)
                @printf("  %-6s  %-8s  %s\n", name, form, join((@sprintf("%9.3g", e) for e in bins), " "))
            end
            worst[(T, K)] = max(get(worst, (T, K), 0.0), maximum(eg))
        end
    end
    println("\n_vwn_G, largest error over the five sets and every x:")
    for T in (Float64, Float32)
        println("  $T: ", join((@sprintf("order %d %.3g", K, worst[(T, K)]) for K in ORDERS), ", "))
    end
    return
end

main()
