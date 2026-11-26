# The measurement of the switch y_s = `_B88_H_SWITCH` between the two forms of `_b88_h`
# (`src/gga/b88_x.jl`) and of the Maclaurin terms M(K) = `_B88_H_TERMS_FLOAT64` and
# `_B88_H_TERMS_FLOAT32`, against h(y) = sinh⁻¹(√y)/√y and its coefficients in 2000-bit BigFloat
# (`h_exact` of BLYPReference), at orders 0 to 10. Not run by the test suite.
#
#     julia --project=PureXC/test PureXC/test/scans/b88_h_switch.jl
#
# For each candidate y_s and type T (Float64, Float32) and each order K, M(K) is the smallest number
# of terms beyond the first at which the truncation of every Maclaurin coefficient c_j, j ≤ K, at
# y₀ = y_s (where it is largest) is at most eps(T)/8 of |c_j|. With that M, the scan prints the
# largest error of the Maclaurin form over y₀ ≤ y_s and of the recurrence form over y₀ > y_s, in
# eps(T) of each exact coefficient (less floatmin(T)), per order j. The forward recurrence loses
# accuracy as y₀ → 0, the Maclaurin form as y₀ → 1, so the largest error of the two forms at their
# common order is smallest where their growth factors meet.
#
# Then, for the constants in src, the largest error of `_b88_h` per order and its ratio to the
# bound of the `_b88_h` test (`2·h_bound` of BLYPReference) over the same points and the points of
# that test.
#
# Points: y₀ = y_s·2^−k for k = 0 … 140 and y_s·(1 − i/32) for i = 1 … 31 (Maclaurin form);
# y_s·(1 + i/32) for i = 1 … 32 and y_s·2^k for k = 1 … 110 (recurrence form).

using PureXC, PureTaylor, Printf

let ex = Meta.parseall(read(joinpath(dirname(@__DIR__), "blyp_tests.jl"), String))
    modex = only(filter(e -> Meta.isexpr(e, :macrocall) && e.args[1] == Symbol("@testmodule") && e.args[3] == :BLYPReference, ex.args))
    Core.eval(Main, Expr(:module, true, modex.args[3], modex.args[4]))
end
using .BLYPReference: BLYPReference
const B = BLYPReference

const KMAX = 10
const CANDIDATES = (0.125, 0.25, 0.375, 0.5, 0.5625, 0.625, 0.75)

small_points(ys) = unique([[ys * 2.0^-k for k in 0:140]; [ys * (1 - i / 32) for i in 1:31]])
large_points(ys) = unique([[ys * (1 + i / 32) for i in 1:32]; [ys * 2.0^k for k in 1:110]])

const EXACT = Dict{Any, Vector{BigFloat}}()
exact(y) = get!(() -> B.h_exact(y, KMAX), EXACT, y)

relerr(got, want, T) = Float64(max(abs(big(got) - want) - floatmin(T), 0) / abs(want) / eps(T))

# The exact Maclaurin coefficients a_k, k ≤ n.
function maclaurin_terms(n)
    a = BigFloat[1]
    for k in 1:n
        push!(a, -a[end] * (2k - 1)^2 / (2k * (2k + 1)))
    end
    return a
end

# The smallest M at which the truncation of c_j, j ≤ K, at y_s is at most eps(T)/8 of |c_j|.
function terms_needed(ys, K, T)
    y = big(T(ys))
    c = exact(T(ys))
    a = maclaurin_terms(K + 400)
    return maximum(0:K) do j
        s = big(0)
        for M in 0:400
            s += a[j + M + 1] * binomial(big(j + M), big(j)) * y^M
            abs(s - c[j + 1]) <= big(eps(T)) / 8 * abs(c[j + 1]) && return M
        end
        return typemax(Int)
    end
end

function scan_candidates()
    for T in (Float64, Float32)
        println("type ", T)
        println("y_s\tK\tM(K)\tmax error per order j = 0…K: Maclaurin (y0 ≤ y_s) | recurrence (y0 > y_s), eps of the coefficient")
        for ys in CANDIDATES
            sp = T.(small_points(ys))
            lp = filter(isfinite, T.(large_points(ys)))
            rec = zeros(KMAX + 1)
            for y in lp
                # c_j = d_j/Y^j, exact (Y a power of two; `_b88_h_recurrence`).
                d = PureXC._b88_h_recurrence(y, Val(KMAX))
                e2 = exponent(PureXC._b88_h_scale(y))
                c = ntuple(i -> ldexp(d[i], -(i - 1) * e2), KMAX + 1)
                e = exact(y)
                for j in 0:KMAX
                    rec[j + 1] = max(rec[j + 1], relerr(c[j + 1], e[j + 1], T))
                end
            end
            Mprev = -1
            for K in 0:KMAX
                M = max(terms_needed(ys, K, T), Mprev)
                Mprev = M
                mac = zeros(K + 1)
                for y in sp
                    c = PureXC._b88_h_maclaurin(y, Val(K), Val(M))
                    e = exact(y)
                    for j in 0:K
                        mac[j + 1] = max(mac[j + 1], relerr(c[j + 1], e[j + 1], T))
                    end
                end
                worst = maximum(max.(mac, rec[1:(K + 1)]))
                @printf("%.4g\t%d\t%d\t%s | %s\tworst %.4g\n", ys, K, M, join((@sprintf("%.3g", x) for x in mac), " "), join((@sprintf("%.3g", x) for x in rec[1:(K + 1)]), " "), worst)
                flush(stdout)
            end
        end
    end
    return
end

const TEST_POINTS = (1.0e-40, 1.0e-20, 1.0e-6, 0.3, 1.0, 5.0, 1.0e4, 1.0e30)

function scan_src()
    ys = PureXC._B88_H_SWITCH
    println("src: y_s = ", ys, ", M = ", PureXC._B88_H_TERMS_FLOAT64, " (Float64), ", PureXC._B88_H_TERMS_FLOAT32, " (Float32)")
    for T in (Float64, Float32)
        pts = filter(isfinite, T.(unique([small_points(ys); large_points(ys); collect(TEST_POINTS); [ys / 2, ys, 2ys]])))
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

isempty(ARGS) || ARGS[1] == "candidates" ? scan_candidates() : nothing
isempty(ARGS) || ARGS[1] == "src" ? scan_src() : nothing
