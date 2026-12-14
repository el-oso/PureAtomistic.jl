# The zones around the zeros of vtau and v2tau2 of restricted `m06l_x()` (Float64) at σ = 0 in which
# they exceed 1e-6 relative against `exact_spec`. Not run by the test suite.
#
#     julia --project=PureXC/test PureXC/test/scans/m06_entry_zeros.jl [m06l_x]
#
# At σ = 0 (raised to σ_thr²) F_x = 1 and x² ≈ 0, so e/e^LSDA = f(w) + h(0, z) depends on τ only
# through t̃ = τ/n^(5/3): with τ = λ·τ^LSDA(n) the zeros of vtau and v2tau2 lie at the same λ at every
# density. f(w) of degree 11 gives several. Each zero λ* in [1e-3, 1e4] is located by bisection on
# the 256-bit BigFloat functional between sign changes on a logarithmic grid; at
# τ = τ^LSDA(n)·λ*·(1 + d) for d = ±1e-4 … ±1e-15 the errors of `xc_derivatives` at order 2 against
# `exact_spec` (512 bits) are measured at the densities n = 10^j, j = −9, −6, …, 6, with τ the Float64
# value nearest the exact τ; the printed values are the largest over n, with the largest condition of
# the entry in the inputs (`raw_condition_in`) over the same densities.
#
# Measured on Apple M6, Julia 1.13.5:
#
#   vtau zeros at λ* = 0.0607322, 0.208848, 11.2603
#   v2tau2 zeros at λ* = 0.100108, 0.280048, 0.515377, 0.856138, 1.59699, 2.04698, 4.22795,
#                        4.98142, 22.6709
#
#   |d|      largest error over the zeros    condition
#   1e-4     3.2e-11                         2.7e4
#   1e-6     2.8e-9                          2.7e6
#   1e-8     4.4e-7                          2.7e8
#   1e-10    3.4e-5                          2.7e10    above 1e-6
#   1e-12    4.1e-3                          2.7e12    above 1e-6
#   1e-15    4.0                             2.9e15    above 1e-6
#
# The error is at most 7.4·eps(Float64) times the condition at every zero and d: the zones in which
# vtau and v2tau2 exceed 1e-6 are |τ/τ* − 1| below about 1e-9, set by the condition of the entries,
# not by the evaluation.
#
# The entry-zero zones of `m06l_c`: around the zeros of g_αβ (u ≈ 0.93373) and g_σσ (u ≈ 0.16062),
# where a term of e changes sign and an entry can cross zero, the points at which some output entry
# at order K exceeds its per-entry bound (PerEntry: 1e-6 relative in Float64 against `exact_spec`,
# `float32_bound` in Float32). Not run by the test suite.
#
#     julia --project=PureXC/test PureXC/test/scans/m06_entry_zeros.jl m06l_c
#
# Points: u = u₀(1 + δ) with u₀ the zero (bisected in Float64) and δ = ±10^−q, q = 1, 1.5, …, 9,
# and δ = 0, at restricted densities n ∈ {1e-4, 1e-2, 1, 1e2} and τ = τ^W + a·τ^LSDA, a ∈ {0.5, 2,
# 10}; for g_αβ, Y = 2x_σ² is set from u, for g_σσ, x_σ². Orders 0 to 4, Float64 and Float32.
# For each zero, order and type the scan prints the number of failing points, the largest
# |δ| among them (the zone's half-width) and the entries that fail.
#
# Measured with Julia 1.13.5 (x86-64 Linux): no failing point at either zero, any order 0 to 4, in
# Float64 or Float32 (Float32 is evaluated in Float64, `_float32_max_order`): the zones are empty.
#
# `m062x_c`: the zeros of g_αβ (u ≈ 0.82574) and g_σσ (u ≈ 0.06477 and 0.82081); measured the same
# way (Julia 1.13.5, aarch64 macOS): no failing point at any zero, order 0 to 4, either type.

using PureXC

let ex = Meta.parseall(read(joinpath(dirname(@__DIR__), "per_entry_tests.jl"), String))
    modex = only(filter(e -> Meta.isexpr(e, :macrocall) && e.args[1] == Symbol("@testmodule") && e.args[3] == :PerEntry, ex.args))
    Core.eval(Main, Expr(:module, true, modex.args[3], modex.args[4]))
end

module M06EntryZeros
    using PureXC, Printf
    using StrictMode: @strict_function, @strict_policy
    const E = Main.PerEntry
    const F = m06l_x()
    const FB = m06l_x(BigFloat)

    τ_lsda(n) = 3 * cbrt(3 * big(π)^2)^2 / 10 * big(n)^(big(5) / 3)
    entry(::Val{N}, λ::BigFloat) where {N} = getfield(xc_derivatives(FB, Val(2), big(1.0), big(0.0), λ * τ_lsda(1)), N)::BigFloat

    function zeros_of(name::Val)
        grid = exp10.(range(big(-3), big(4); length = 701))
        found = BigFloat[]
        for i in firstindex(grid):(lastindex(grid) - 1)
            a, b = grid[i], grid[i + 1]
            fa, fb = entry(name, a), entry(name, b)
            sign(fa) == sign(fb) && continue
            for _ in 1:200
                m = (a + b) / 2
                fm = entry(name, m)
                sign(fm) == sign(fa) ? ((a, fa) = (m, fm)) : (b = m)
            end
            push!(found, (a + b) / 2)
        end
        return found
    end

    function report(name::Val{N}) where {N}
        for λ in zeros_of(name)
            @printf("#   %s zero at λ = %.6g\n", N, Float64(λ))
            for d in (1.0e-4, 1.0e-6, 1.0e-8, 1.0e-10, 1.0e-12, 1.0e-15), s in (1, -1)
                w, κw = 0.0, 0.0
                for j in -9:3:6
                    n = 10.0^j
                    x = (n, 0.0, Float64(τ_lsda(n) * λ * (1 + s * big(d))))
                    w = max(w, getfield(E.entry_errors(F, Val(2), x...), N)::Float64)
                    κw = max(κw, getfield(E.raw_condition_in(F, Val(2), x...), N)::Float64)
                end
                @printf("#     %+.0e   error %.2e   condition %.1e%s\n", s * d, w, κw, w > 1.0e-6 ? "   above 1e-6" : "")
            end
        end
        return nothing
    end

    const NAMES = [(Val{:vtau},), (Val{:v2tau2},)]
    @strict_function signatures = [(Float64,), (Int,)] τ_lsda
    @strict_function signatures = [(Val{:vtau}, BigFloat), (Val{:v2tau2}, BigFloat)] entry
    @strict_function signatures = NAMES zeros_of
    @strict_function signatures = NAMES report

    @strict_policy (:typestable, :noboxing)
end

module M06CEntryZeros

    using StrictMode: @strict_function, @strict_policy

    g(c, u) = evalpoly(u, c)

    function zero_of(c, lo, hi)
        for _ in 1:100
            m = (lo + hi) / 2
            sign(g(c, m)) == sign(g(c, lo)) ? (lo = m) : (hi = m)
        end
        return (lo + hi) / 2
    end

    @strict_function signatures = [(NTuple{5, Float64}, Float64)] g
    @strict_function signatures = [(NTuple{5, Float64}, Float64, Float64)] zero_of
    @strict_policy (:typestable, :noboxing)

end

using .M06CEntryZeros: g, zero_of
using Printf
const E = PerEntry

function zones(name)
    build, brackets = if name == "m06l_c"
        m06l_c, ((0.9, 0.95), ((0.15, 0.17),))
    elseif name == "m062x_c"
        m062x_c, ((0.8, 0.85), ((0.05, 0.08), (0.8, 0.84)))
    else
        error("m06_entry_zeros.jl: no zeros for $name")
    end
    p = PureXC._m06_c_parameters(build())
    css, cab, γss, γab = p[1], p[2], big(p[5]), big(p[6])
    kls = 3 * cbrt(6 * big(π)^2)^2 / 10
    zs = (("g_αβ", big(zero_of(cab, brackets[1]...)), γab, 2), [("g_σσ", big(zero_of(css, b...)), γss, 1) for b in brackets[2]]...)
    δs = vcat([big(0)], [s * big(10)^(-q) for q in 1:0.5:9 for s in (-1, 1)])
    for (zn, u0, γ, m) in zs, T in (Float64, Float32), K in 0:4
        f = build(T)
        fails, widest, names = 0, big(0), Set{Symbol}()
        for n in (1.0e-4, 1.0e-2, 1.0, 1.0e2), a in (0.5, 2, 10), δ in δs
            u = u0 * (1 + δ)
            x2 = u / (γ * (1 - u)) / m                # x_σ² of each channel
            nσ = big(n) / 2
            σ = 4 * x2 * nσ^(big(8) / 3)              # restricted σ = 4σ_σσ
            τ = σ / (8 * big(n)) + 2 * a * kls * nσ^(big(5) / 3)
            x = (T(n), T(σ), T(τ))
            got = PureXC._xc_derivatives_unchecked(f, Val(K), x...)
            if T === Float64
                err = E.entry_errors(f, Val(K), x...; got)
                bad = [nm for nm in keys(err) if any(e -> !(e <= 1.0e-6), E.flat(err[nm]))]
            else
                bad = E.entries_ok(f, Val(K), x...; got) ? Symbol[] : [:any]
            end
            isempty(bad) && continue
            fails += 1
            widest = max(widest, abs(δ))
            union!(names, bad)
        end
        @printf("%s %-5s %-7s K=%d: %d failing points, half-width |δ| ≤ %.1e, entries %s\n", name, zn, T, K, fails, Float64(widest), join(sort!(collect(names)), ","))
        flush(stdout)
    end
    return
end

if get(ARGS, 1, "m06l_x") == "m06l_x"
    setprecision(BigFloat, 256) do
        M06EntryZeros.report(Val(:vtau))
        M06EntryZeros.report(Val(:v2tau2))
    end
else
    zones(ARGS[1])
end
