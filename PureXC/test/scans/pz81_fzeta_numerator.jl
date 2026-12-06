# The effect of the cancellation of the numerator of f(ζ), u₊^(4/3) + u₋^(4/3) − 2, on the Float32
# outputs of polarized `lda_c_pz` near ζ = 0. Not run by the test suite.
#
#     julia --project=PureXC/test PureXC/test/scans/pz81_fzeta_numerator.jl
#
# Points: the reproducer points (0.3, 0.3(1 + 4 eps)) and (0.5, 0.49) of `pz_tests.jl`, and
# (a, a(1 + δ)) for a ∈ {1e-12, 1e-8, 1e-4, 1e-2, 0.3, 1, 100, 1e4} and δ = 2^-1 … 2^-23, all in
# Float32, at orders 0 to 2 (`_float32_max_order`); the entries of a point are numbered in the order
# e; e, vrho_α, vrho_β; e, vrho_α, vrho_β, v2rho2_αα, v2rho2_αβ, v2rho2_ββ. Each entry's error against `exact_spec`
# (`entry_errors` of PerEntry), in eps(Float32), is measured twice: as shipped, and with the
# numerator formed in Float64 from the same Float32 factors 1 ± ζ and rounded once to Float32 (a
# method of `_eps_c` redefined in this process only), which removes the Float32 rounding of the
# cancelling sum. Printed: per point set, the largest error, the largest error over its bound
# (`float32_bound`), and the largest increase of an entry's error that the Float32 numerator causes,
# absolute and over the entry's bound; and the largest absolute error of the value of f(ζ) in Float32.

using PureXC, PureTaylor, Printf

for (file, name) in (("per_entry_tests.jl", :PerEntry),)
    ex = Meta.parseall(read(joinpath(dirname(@__DIR__), file), String))
    modex = only(filter(e -> Meta.isexpr(e, :macrocall) && e.args[1] == Symbol("@testmodule") && e.args[3] == name, ex.args))
    Core.eval(Main, Expr(:module, true, modex.args[3], modex.args[4]))
end
using .PerEntry: entry_errors, float32_bound

flat(x) = x isa Tuple ? collect(x) : [x]

const G = lda_c_pz(Float32)
const REPRODUCERS = [(0.3f0, 0.3f0 * (1 + 4eps(Float32))), (0.5f0, 0.49f0)]
const SWEEP = [(a, a * (1 + δ)) for a in (1.0f-12, 1.0f-8, 1.0f-4, 1.0f-2, 0.3f0, 1.0f0, 1.0f2, 1.0f4) for δ in Float32.(2.0 .^ -(1:23))]

# Every entry at orders 0 to 2, in one vector per point.
allentries(nt_of_K) = reduce(vcat, [reduce(vcat, map(flat, values(nt_of_K(K)))) for K in 0:2])
errors(p) = allentries(K -> entry_errors(G, Val(K), p)) ./ eps(Float32)
bounds(p) = allentries(K -> float32_bound(G, Val(K), p))

# The absolute error of f(ζ) in Float32, formed as `_eps_c` forms it at order 0, in eps(Float32).
function fzeta_error(a::Float32, b::Float32)
    up, um = 2a / (a + b), 2b / (a + b)
    f32 = (up * cbrt(up) + um * cbrt(um) - 2) / (cbrt(16.0f0) - 2)
    return setprecision(BigFloat, 512) do
        ζ = (big(a) - big(b)) / (big(a) + big(b))
        exact = ((1 + ζ)^(big(4) / 3) + (1 - ζ)^(big(4) / 3) - 2) / (cbrt(big(16)) - 2)
        Float64(abs(big(f32) - exact)) / eps(Float32)
    end
end

const SETS = (("reproducers", REPRODUCERS), ("sweep", SWEEP))
const SHIPPED = Dict(s => map(errors, pts) for (s, pts) in SETS)
const BOUNDS = Dict(s => map(bounds, pts) for (s, pts) in SETS)

w64(t::Taylor{N, K, M, Float32, L}) where {N, K, M, L} = Taylor{N, K, M, Float64, L}(Float64.(t.c))
n32(t::Taylor{N, K, M, Float64, L}) where {N, K, M, L} = Taylor{N, K, M, Float32, L}(Float32.(t.c))

@eval PureXC @inline function _eps_c(f::PZ81Correlation{Float32}, rs, ζ, up, um, εζ)
    R = typeof(value(ζ))
    U, P = f.U, f.P
    r, lr = fast_sqrt(rs), fast_log(rs)
    qU, qP = _pz_denominator(U, rs, r), _pz_denominator(P, rs, r)
    w = inv(qU * qP)
    εU = _pz_select(rs, U[1] * (qP * w), _pz_high(U, rs, lr))
    εP = _pz_select(rs, P[1] * (qU * w), _pz_high(P, rs, lr))
    p, m = _zeta_factors(ζ, convert(R, up), convert(R, um))
    e = Float64(convert(R, εζ))
    fz = Main.n32((_zeta_pow43(Main.w64(p), e) + _zeta_pow43(Main.w64(m), e) - 2) / (cbrt(16.0) - 2))
    return εU + fz * (εP - εU)
end

for (s, pts) in SETS
    E0, B = SHIPPED[s], BOUNDS[s]
    E1 = map(errors, pts)
    rise = [E0[i] .- E1[i] for i in eachindex(pts)]
    i = argmax(j -> maximum(rise[j]), eachindex(pts))
    j = argmax(rise[i])
    @printf(
        "%s (%d points): largest error %.3g eps (numerator in Float64: %.3g eps), largest error/bound %.3g\n",
        s, length(pts), maximum(maximum, E0), maximum(maximum, E1), maximum(k -> maximum(E0[k] ./ B[k]), eachindex(pts))
    )
    @printf(
        "  largest increase %.3g eps at %s entry %d (%.4g → %.4g eps, bound %.4g eps); largest increase/bound %.3g\n",
        rise[i][j], string(pts[i]), j, E1[i][j], E0[i][j], B[i][j], maximum(k -> maximum(rise[k] ./ B[k]), eachindex(pts))
    )
    @printf("  largest absolute error of f(ζ): %.3g eps\n", maximum(p -> fzeta_error(p...), pts))
end
