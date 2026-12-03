# The measurement of the centered terms M_j = `_B88_H_TERMS_FLOAT64` and `_B88_H_TERMS_FLOAT32` of
# `_b88_h` (`src/gga/b88_x.jl`) at the switch y_s = `_B88_H_SWITCH`, and of the errors of its
# coefficients, against h(y) = sinh⁻¹(√y)/√y and its coefficients in 2000-bit BigFloat (`h_exact`
# of BLYPReference), at orders 0 to 10. Not run by the test suite.
#
#     julia --project=PureXC/test PureXC/test/scans/b88_h_switch.jl terms
#     julia --project=PureXC/test PureXC/test/scans/b88_h_switch.jl src
#
# `terms`: for each type T (Float64, Float32) and j = 1 … 10, M_j is the smallest number of terms
# beyond the first at which the truncation of the Taylor series of c_j at y_c = y_s/2 is at most
# eps(T)/8 of |c_j| at y₀ = 0 and at y₀ = y_s (the ends of the band, where it converges slowest).
#
# `src`: for the constants in src, the largest error of `_b88_h` per order j, in eps(T) of each
# exact coefficient (less floatmin(T)), and its ratio to the bound of the `_b88_h` test
# (`2·h_bound` of BLYPReference), over the points y₀ = y_s·2^−k for k = 0 … 140, y_s·(1 − i/32)
# for i = 1 … 31, the next float of T above y_s and y_s·(1 + 2^−k) for k = 6 … 30 (where the
# largest errors lie), y_s·(1 + i/32) for i = 1 … 32, y_s·2^k for k = 1 … 110 and the points of
# that test.

using PureXC, PureTaylor, Printf

let ex = Meta.parseall(read(joinpath(dirname(@__DIR__), "blyp_tests.jl"), String))
    modex = only(filter(e -> Meta.isexpr(e, :macrocall) && e.args[1] == Symbol("@testmodule") && e.args[3] == :BLYPReference, ex.args))
    Core.eval(Main, Expr(:module, true, modex.args[3], modex.args[4]))
end
using .BLYPReference: BLYPReference
const B = BLYPReference

const KMAX = 10

small_points(ys) = unique([[ys * 2.0^-k for k in 0:140]; [ys * (1 - i / 32) for i in 1:31]])
large_points(ys) = unique([[ys * (1 + 2.0^-k) for k in 6:30]; [ys * (1 + i / 32) for i in 1:32]; [ys * 2.0^k for k in 1:110]])

function scan_terms()
    ys = PureXC._B88_H_SWITCH
    yc = big(ys) / 2
    d = B.h_exact(yc, KMAX + 200)
    for T in (Float64, Float32)
        ends = Dict(y => B.h_exact(T(y), KMAX) for y in (ys, 0.0) if y > 0)
        Ms = map(1:KMAX) do j
            for M in 0:200
                ok = all((0.0, ys)) do y
                    x = big(T(y)) - yc
                    s = sum(d[j + i + 1] * binomial(big(j + i), big(j)) * x^i for i in 0:M)
                    # At y₀ = 0 the exact c_j is the Maclaurin coefficient a_j.
                    want = y == 0 ? sum(d[j + i + 1] * binomial(big(j + i), big(j)) * (-yc)^i for i in 0:199) : ends[y][j + 1]
                    abs(s - want) <= big(eps(T)) / 8 * abs(want)
                end
                ok && return M
            end
            return typemax(Int)
        end
        println(T, ": M_j for j = 1…10: ", Ms)
    end
    return
end

const TEST_POINTS = (1.0e-40, 1.0e-20, 1.0e-6, 0.3, 1.0, 5.0, 1.0e4, 1.0e30)

function scan_src()
    ys = PureXC._B88_H_SWITCH
    println("src: y_s = ", ys, ", M = ", PureXC._B88_H_TERMS_FLOAT64, " (Float64), ", PureXC._B88_H_TERMS_FLOAT32, " (Float32)")
    for T in (Float64, Float32)
        pts = filter(isfinite, [T.(unique([small_points(ys); large_points(ys); collect(TEST_POINTS); [ys / 2, ys, 2ys]])); nextfloat(T(ys))])
        err, ratio = zeros(KMAX + 1), zeros(KMAX + 1)
        at = Vector{Any}(nothing, KMAX + 1)
        for y in pts
            e, r = B.h_errors(y, KMAX)
            for j in eachindex(e)
                e[j] > err[j] && ((err[j], at[j]) = (e[j], y))
                ratio[j] = max(ratio[j], r[j])
            end
        end
        println(T, ": largest error per order j = 0…10, eps of the coefficient (at y0):")
        println("  ", join((@sprintf("%.3g (%.3g)", err[j], at[j]) for j in eachindex(err)), ", "))
        println(T, ": largest error over the bound 2·h_bound per order: ", join((@sprintf("%.3g", x) for x in ratio), " "))
        flush(stdout)
    end
    return
end

isempty(ARGS) || ARGS[1] == "terms" ? scan_terms() : nothing
isempty(ARGS) || ARGS[1] == "src" ? scan_src() : nothing
