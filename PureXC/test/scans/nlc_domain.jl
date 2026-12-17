# The domain of the VV10 grid sums at extreme γ/n²: one point with density n and γ = x n², x from 1 to
# 1e44, on the three-point grid G3 of `vv10_reference.jl` (the other two points keep their G3
# values), at order 1 in Float64 and Float32. For each type and n the scan prints the largest decade
# of x at which e, vrho and vsigma are all finite, the largest at which each is also within 1e-4 of
# the 256-bit BigFloat value of the closed forms (relative to the largest entry of the array), and
# the first decade at which any output is not finite. Not run by the test suite.
#
#     julia --project=PureXC/test PureXC/test/scans/nlc_domain.jl

module NLCDomain

using PureXC
using StrictMode: @strict_policy

# The BigFloat closed forms of `vv10_reference.jl`; including it prints its row checks first.
include(joinpath(@__DIR__, "vv10_reference.jl"))
const Reference = VV10Reference

const R = [0.0 1.5 0.0; 0.0 0.0 2.0; 0.0 0.0 1.0]
const W = [0.5, 1.25, 2.0]

# Largest relative deviation of `got` from `want`, scaled by the largest entry of `want`.
function deviation(got, want)
    scale = maximum(abs, want)
    iszero(scale) && return Float64(maximum(abs, got))
    return Float64(maximum(abs.(BigFloat.(got) .- want)) / scale)
end

# The outputs of the term at one point set in the type T and their deviation from the reference.
function evaluate(::Type{T}, n1, x) where {T}
    term = vv10(T; b = T(6), C = T(0.01), density_threshold = T(1.0e-13))
    n = T[n1, 0.05, 0.001]
    g = T[n1 * n1 * x, 1.0e-3, 1.0e-7]
    out = (; e = zeros(T, 3), vrho = zeros(T, 3), vsigma = zeros(T, 3))
    ws = nlc_workspace(term, 3)
    nlc_evaluate!(out, ws, term, Val(1), T.(R), T.(W), n, g)
    # The reference takes the rounded inputs exactly.
    _, e, vrho, vsigma = Reference.grid(BigFloat.(T.(R)), BigFloat.(T.(W)), BigFloat.(n), BigFloat.(g), 6, 0.01)
    finite = all(isfinite, out.e) && all(isfinite, out.vrho) && all(isfinite, out.vsigma)
    dev = finite ? max(deviation(out.e, e), deviation(out.vrho, vrho), deviation(out.vsigma, vsigma)) : Inf
    return finite, dev
end

function scan(::Type{T}) where {T}
    qs = 0:2:44
    println("== ", T, ": n; last finite decade of x; last decade within 1e-4; first non-finite decade")
    for p in -13:2
        n1 = T(10)^p
        # A γ beyond the range of T is rejected by the input check, so the sweep stops at the last
        # decade with a finite γ.
        xs = filter(q -> isfinite(n1 * n1 * T(10)^q), qs)
        res = [evaluate(T, n1, T(10)^q) for q in xs]
        lastfinite = findlast(first, res)
        lastgood = findlast(r -> r[1] && r[2] <= 1.0e-4, res)
        firstbad = findfirst(r -> !r[1], res)
        fmt(x) = isnothing(x) ? "none" : string("1e", xs[x])
        println("n = 1e", p, "  ", fmt(lastfinite), "  ", fmt(lastgood), "  ", fmt(firstbad))
    end
    return nothing
end

@strict_policy (:typestable, :noboxing)

end

NLCDomain.scan(Float32)
NLCDomain.scan(Float64)
