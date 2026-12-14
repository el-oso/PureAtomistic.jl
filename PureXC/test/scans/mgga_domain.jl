# The domain of `tpss_x` (or, with `scan_x`, `m06l_x`, `m062x_x`, `m06l_c` or `m062x_c`, of that functional) per order: the largest power of two s²_max of the reduced gradient p = s²
# (restricted; polarized each channel's s_σ²) at which every output entry at order K is within its
# bound against `exact_spec` (PerEntry: 1e-6 relative in Float64, `float32_bound` in Float32, at
# 512 bits), at densities up to n_max of the meta-GGA family (`_mgga_density_max`). Not run by the
# test suite.
#
#     julia --project=PureXC/test PureXC/test/scans/mgga_domain.jl K [polarized] [scan_x|m06l_x|m062x_x|m06l_c|m062x_c]
#
# Points, in the type T, for s² = 2^j (j = 0, 4, 8, … while σ is finite in T): densities n = 1.37·2^p,
# p ∈ {−48, −30, −10, 0, 10, 30, 44, 100, 200, 300, 380} below n_max, and τ = λ·τ^W + α·τ_unif with
# (λ, α) ∈ {(1, 0), (1.5, 0), (3, 0), (10, 0), (1, 0.5), (1, 10)}; polarized at the split (3n/4, n/4),
# each channel at the same s and τ rule. A point with λ = 1 and α > 0 is left out where α·τ_unif is
# below 1e-3·τ^W, where Float64 does not hold τ − τ^W to three digits.
#
# The outputs are those of `_xc_derivatives_unchecked`, so that the domain check of `xc_derivatives`
# (`_tpss_x_s2_max`, the result of this scan) does not decide. An entry that exceeds its bound in
# Float64 and whose condition in the inputs (`raw_condition_in`) is at least 1e-6/(16·eps(Float64))
# is not determined to 1e-6 by its Float64 inputs, whatever the
# evaluation; it is counted apart ("ill-conditioned") and does not decide s²_max. Such entries are
# vtau and its derivatives at τ = τ^W (z = 1, α = 0), where vtau tends to zero as p grows. Every
# other failure, at the smallest j where one occurs, is printed and ends the scan of that type: the
# order's s²_max is 2^(j − 4).
#
# Measured with Julia 1.13.5 (Apple M6, and x86-64 Linux for restricted order 2 and polarized orders
# 3 and 10), s²_max as powers of two, restricted / polarized; the last column counts the
# ill-conditioned Float64 entries skipped, restricted / polarized:
#
#    K   Float64       Float32      ill-conditioned
#    0   1020 / 1020   124 / 124    0 / 0
#    1   1020 / 1020   124 / 124    347 / 716
#    2   68 / 60       124 / 124    196 / 324
#    3   68 / 60       124 / 124    584 / 991
#    4   68 / 60       124 / 124    1095 / 1822
#    5   68 / 60       124 / 124    1796 / 2975
#    6   28 / 28       20 / 20      0 / 0
#    7   24 / 24       20 / 20      0 / 0
#    8   20 / 20       16 / 16      0 / 0
#    9   16 / 16       12 / 12      0 / 0
#   10   12 / 12       8 / 8        0 / 0
#
# 2^1020 (Float64) and 2^124 (Float32) are the largest j of the scan: no failure up to there. In
# Float32 order 0 is evaluated in Float32 and orders from 1 in Float64 and rounded once
# (`_float32_max_order`); the check is that of the shipped call (`entries_ok` on the outputs of
# `_xc_derivatives_unchecked` of the Float32 functional), so a Float32 limit of 2^124 at orders 1
# to 5 states that every entry of those calls is within its bound up to s² = 2^124.
# `_tpss_x_s2_max` takes the smaller of the restricted and polarized values at each order.
#
# `scan_x` adds the τ rules (1, 1e4), (1, 1e12) and (1, 1e30), α far above the band of its switching
# function. Measured with Julia 1.13.5 (Apple M6), orders 0 to 4, s²_max as powers of two,
# restricted / polarized, and the ill-conditioned Float64 entries skipped:
#
#    K   Float64       Float32       ill-conditioned
#    0   512 / 512     64 / 64       585 / 1097
#    1   512 / 512     48 / 48       2356 / 4443
#    2   344 / 344     124 / 124     3865 / 7377
#    3   116 / 112     112 / 100     1995 / 3729
#    4   96 / 96       84 / 76       2560 / 5036
#
# Float64 orders 0 and 1 end where (b₁p + t₃)² overflows; Float32 order 0 where it overflows in
# Float32, and order 1 where vtau loses its bound (Float32 orders from 2 are evaluated in Float64).
# No α limit appears up to α = 1e30. `_scan_x_s2_max` takes the smaller value at each order.
#
#     julia --project=PureXC/test PureXC/test/scans/mgga_domain.jl K [polarized] m06l_x
#
# `m06l_x` takes the τ rules of `scan_x`. Measured with Julia 1.13.5 (Apple M6), orders 0 to 4,
# s²_max as powers of two, restricted / polarized; no Float64 entry was ill-conditioned:
#
#    K   Float64        Float32
#    0   1016 / 1016    120 / 120
#    1   524 / 524      60 / 60
#    2   344 / 344      124 / 124
#    3   256 / 256      124 / 124
#    4   204 / 204      124 / 124
#
# Float64 order 0 ends where x² overflows; order 1 where vsigma (near 1e-300), and from
# order 2 where the τ cross entries (near 1e-190 at order 2) lose their bound. Float32 order 0 ends
# where x² overflows, order 1 where vtau (near 1e-33) loses its bound; Float32 orders from 2 are
# evaluated in Float64. No α limit appears up to α = 1e30. `_m06_x_s2_max` holds these values.
#
#     julia --project=PureXC/test PureXC/test/scans/mgga_domain.jl K [polarized] m06l_c
#
# `m06l_c` takes the τ rules of `scan_x`. Measured with Julia 1.13.5 (x86-64 Linux), orders 0 to 4,
# s²_max as powers of two, restricted / polarized; no ill-conditioned Float64 entry was skipped:
#
#    K   Float64       Float32
#    0   1012 / 1012   124 / 124
#    1   1012 / 1012   124 / 124
#    2   344 / 344     124 / 124
#    3   256 / 256     124 / 124
#    4   204 / 204     124 / 124
#
# `_m06_c_s2_max` takes the smaller value at each order.
#
#     julia --project=PureXC/test PureXC/test/scans/mgga_domain.jl K [polarized] m062x_c
#
# `m062x_c` measured the same, order by order and number type: Float64 2^1012, 2^1012, 2^344, 2^256
# and 2^204 at orders 0 to 4, Float32 2^124 (Julia 1.13.5, aarch64 macOS), restricted and polarized.

using PureXC, Printf

let ex = Meta.parseall(read(joinpath(dirname(@__DIR__), "per_entry_tests.jl"), String))
    modex = only(filter(e -> Meta.isexpr(e, :macrocall) && e.args[1] == Symbol("@testmodule") && e.args[3] == :PerEntry, ex.args))
    Core.eval(Main, Expr(:module, true, modex.args[3], modex.args[4]))
end
const E = PerEntry

# The inputs at s² = 2^j, density n and the τ rule (λ, α), for the channel constant k (3 or 6).
function channel(n, j, λ, α, k)
    σ = big(2.0)^j * 4 * cbrt(k * big(π)^2)^2 * big(n)^(big(8) / 3)
    return σ, λ * σ / (8 * big(n)) + big(α) * 3 * cbrt(k * big(π)^2)^2 / 10 * big(n)^(big(5) / 3)
end

function point(::Type{T}, n, j, λ, α, polarized) where {T}
    polarized || return (στ = channel(n, j, λ, α, 3); (T(n), T(στ[1]), T(στ[2])))
    na, nb = big(n) * 3 / 4, big(n) / 4
    a, b = channel(na, j, λ, α, 6), channel(nb, j, λ, α, 6)
    return ((T(na), T(nb)), (T(a[1]), zero(T), T(b[1])), (T(a[2]), T(b[2])))
end

finite(x) = all(y -> all(isfinite, y isa Tuple ? y : (y,)), x)

# (ok, ill-conditioned count) of the entries at x.
function check(f, K, x)
    T = typeof(f.thresholds.density)
    got = PureXC._xc_derivatives_unchecked(f, Val(K), x...)
    err = E.entry_errors(f, Val(K), x...; got)
    T === Float32 && return E.entries_ok(f, Val(K), x...; got), 0
    bad = [(nm, i) for nm in keys(err) for (i, e) in enumerate(E.flat(err[nm])) if !(e <= 1.0e-6)]
    isempty(bad) && return true, 0
    κ = E.raw_condition_in(f, Val(K), x...)
    limit = 1.0e-6 / (16 * eps(Float64))
    ill = count(((nm, i),) -> E.flat(κ[nm])[i] >= limit, bad)
    return ill == length(bad), ill
end

function scan(::Type{T}, K, polarized, build) where {T}
    f = build(T)
    P = exponent(PureXC._mgga_density_max(f, T, Val(K)))
    J = T === Float64 ? 1020 : 124
    ill = 0
    for j in 0:4:J
        for p in (-48, -30, -10, 0, 10, 30, 44, 100, 200, 300, 380), (λ, α) in TAU_RULES[build]
            p >= P && continue
            n = 1.37 * 2.0^p
            λ == 1 && α > 0 && big(2.0)^j * 5 / 3 > 1.0e3 * α && continue
            x = point(T, n, j, λ, α, polarized)
            finite(x) || continue
            ok, c = check(f, K, x)
            ill += c
            if !ok
                @printf("%-7s K=%d %s: first failure at s² = 2^%d, %s\n", T, K, polarized ? "polarized " : "restricted", j, string(x))
                E.entries_ok(f, Val(K), x...; got = PureXC._xc_derivatives_unchecked(f, Val(K), x...))
                return j - 4, ill
            end
        end
    end
    return J, ill
end

# The τ rules of each functional: `scan_x` adds α far above the band of its switching function.
const TAU_RULES = Dict(
    tpss_x => ((1, 0), (1.5, 0), (3, 0), (10, 0), (1, 0.5), (1, 10)),
    scan_x => ((1, 0), (1.5, 0), (3, 0), (10, 0), (1, 0.5), (1, 10), (1, 1.0e4), (1, 1.0e12), (1, 1.0e30)),
    m06l_x => ((1, 0), (1.5, 0), (3, 0), (10, 0), (1, 0.5), (1, 10), (1, 1.0e4), (1, 1.0e12), (1, 1.0e30)),
    m062x_x => ((1, 0), (1.5, 0), (3, 0), (10, 0), (1, 0.5), (1, 10), (1, 1.0e4), (1, 1.0e12), (1, 1.0e30)),
    m06l_c => ((1, 0), (1.5, 0), (3, 0), (10, 0), (1, 0.5), (1, 10), (1, 1.0e4), (1, 1.0e12), (1, 1.0e30)),
    m062x_c => ((1, 0), (1.5, 0), (3, 0), (10, 0), (1, 0.5), (1, 10), (1, 1.0e4), (1, 1.0e12), (1, 1.0e30)),
)

K = parse(Int, ARGS[1])
polarized = "polarized" in ARGS[2:end]
functional = "scan_x" in ARGS[2:end] ? scan_x : "m06l_x" in ARGS[2:end] ? m06l_x : "m062x_x" in ARGS[2:end] ? m062x_x : "m06l_c" in ARGS[2:end] ? m06l_c : "m062x_c" in ARGS[2:end] ? m062x_c : tpss_x
for T in (Float64, Float32)
    j, ill = scan(T, K, polarized, functional)
    @printf("RESULT %s %-7s K=%2d %-10s s²_max = 2^%d  ill-conditioned entries skipped: %d\n", functional, T, K, polarized ? "polarized" : "restricted", j, ill)
end
