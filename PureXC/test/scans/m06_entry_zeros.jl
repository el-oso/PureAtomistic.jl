# The zones around the zeros of vtau and v2tau2 of restricted `m06l_x()` (Float64) at σ = 0 in which
# they exceed 1e-6 relative against `exact_spec`. Not run by the test suite.
#
#     julia --project=PureXC/test PureXC/test/scans/m06_entry_zeros.jl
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

setprecision(BigFloat, 256) do
    M06EntryZeros.report(Val(:vtau))
    M06EntryZeros.report(Val(:v2tau2))
end
