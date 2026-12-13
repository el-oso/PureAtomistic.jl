# The zone around the zeros of vtau and v3tau3 of restricted `scan_x()` (Float64) at the uniform gas
# (σ = 0, α = 1) in which they exceed 1e-6 relative against `exact_spec`. Not run by the test suite.
#
#     julia --project=PureXC/test PureXC/test/scans/scan_x_entry_zeros.jl
#
# At σ = 0 (raised to σ_thr²) f_x is zero with every derivative near α = 1 (rule 6) and (1 − α)²
# enters h_x¹ through t₃², so vtau and v3tau3 are proportional to α − 1. At τ = τ_unif(n)·(1 + d)
# for d = ±1e-4 … ±1e-15, the errors of `xc_derivatives` at order 3 against `exact_spec` (512 bits)
# are measured at the densities n = 10^j, j = −9, −6, …, 6, with τ the Float64 value nearest the
# exact τ; the printed values are the largest over n, with the largest condition of each entry in
# the inputs (`raw_condition_in`) over the same densities.
#
# Measured on Apple M6, Julia 1.13.5:
#
#   d        vtau error, condition     v3tau3 error, condition
#   ±1e-4    2.24e-12, 2.7e4           2.24e-12, 2.7e4
#   ±1e-6    3.20e-10, 2.7e6           3.20e-10, 2.7e6
#   ±1e-8    2.51e-8,  2.7e8           2.51e-8,  2.7e8
#   ±1e-9    1.71e-7,  2.7e9           1.71e-7,  2.7e9
#   ±1e-10   2.15e-6,  2.7e10          2.15e-6,  2.7e10    above 1e-6
#   ±1e-12   2.12e-4,  2.7e12          2.12e-4,  2.7e12    above 1e-6
#   ±1e-15   2.35e-1,  2.8e15          2.35e-1,  2.8e15    above 1e-6
#
# The error is at most 0.4·eps(Float64) times the condition at every d: the zone in which vtau and
# v3tau3 exceed 1e-6 is |α − 1| below about 2e-10, set by the condition of the entries, not by the
# evaluation.

using PureXC, Printf

let ex = Meta.parseall(read(joinpath(dirname(@__DIR__), "per_entry_tests.jl"), String))
    modex = only(filter(e -> Meta.isexpr(e, :macrocall) && e.args[1] == Symbol("@testmodule") && e.args[3] == :PerEntry, ex.args))
    Core.eval(Main, Expr(:module, true, modex.args[3], modex.args[4]))
end
const E = PerEntry
const F = scan_x()

τ_unif(n) = 3 * cbrt(3 * big(π)^2)^2 / 10 * big(n)^(big(5) / 3)

function main()
    for d in (1.0e-4, 1.0e-6, 1.0e-8, 1.0e-9, 1.0e-10, 1.0e-11, 1.0e-12, 1.0e-13, 1.0e-14, 1.0e-15), s in (1, -1)
        w1, w3, κ1, κ3 = 0.0, 0.0, 0.0, 0.0
        for j in -9:3:6
            n = 10.0^j
            x = (n, 0.0, Float64(τ_unif(n) * (1 + s * big(d))))
            e = E.entry_errors(F, Val(3), x...)
            κ = E.raw_condition_in(F, Val(3), x...)
            w1, w3 = max(w1, e.vtau), max(w3, e.v3tau3)
            κ1, κ3 = max(κ1, κ.vtau), max(κ3, κ.v3tau3)
        end
        @printf("#   %+.0e   vtau %.2e (condition %.1e)   v3tau3 %.2e (condition %.1e)%s\n", s * d, w1, κ1, w3, κ3, max(w1, w3) > 1.0e-6 ? "   above 1e-6" : "")
    end
    return
end

main()
