# The domain of the vdW-DF1 term: q0 over densities and reduced gradients, and the share of kernel
# arguments d = q0 R of a molecular-like grid that fall in each region of the kernel table. Not run by
# the test suite.
#
#     julia --project=PureXC/test PureXC/test/scans/vdw_q0_domain.jl
#
# Part 1: for each decade of n and each reduced gradient s (γ = (2 k_F n s)²), q0 of the term in
# Float64 and Float32 against the 256-bit value of `vdw_q0_reference.jl`: the largest relative
# error, and whether q0 is finite.
# Part 2: random points of density n(r) = 10 exp(-2|r|) (a decaying atom-like density, 0 to 40 bohr),
# above the density threshold; the pairs (i, j) by region of the table (S = d + d′ < 1, the
# patches, the continuation above d = 200, and the asymptote for min(d, d′) ≥ 24), and the largest
# error of the asymptote against the reference quadrature at the switch.

module VdWDomain

using PureXC, Random
using StrictMode: @strict_policy

include(joinpath(@__DIR__, "vdw_q0_reference.jl"))
include(joinpath(@__DIR__, "vdw_kernel_reference.jl"))

const SVALUES = [0.0, 0.5, 2.0, 10.0, 100.0]
const REGIONS = ["small", "patch", "continuation", "asymptote"]

# The largest relative error of q0 of `t` over the reduced gradients SVALUES at density n, or Inf
# where q0 is not finite.
function q0_error(t, n::Float64)
    T = PureXC._nlc_number_type(t)
    kF = cbrt(3 * pi^2 * n)
    worst = 0.0
    for s in SVALUES
        g = (2 * kF * n * s)^2
        want = setprecision(BigFloat, 256) do
            VdWQ0Reference.q0(big(T(n)), big(T(g)))
        end
        q = PureXC._nlc_point(t, Val(0), T(n), T(g)).p[1]
        isfinite(q) || return Inf
        worst = max(worst, Float64(abs(big(q) - want) / abs(want)))
    end
    return worst
end

function part1()
    println("== q0: n; largest relative error over s = ", SVALUES, " in Float64, Float32 (Inf: not finite)")
    t64, t32 = PureXC.vdw_df1(), PureXC.vdw_df1(Float32)
    for p in -14:2
        n = 10.0^p
        println("n = 1e", p, "  ", q0_error(t64, n), "  ", q0_error(t32, n))
    end
    return nothing
end

# The region of the table of the pair of arguments (d1, d2).
function region(d1, d2)
    lo, hi = minmax(d1, d2)
    return lo >= 24 ? 4 : d1 + d2 < 1 ? 1 : hi > 200 ? 3 : 2
end

# Points of a decaying density n(r) = 10 exp(-2|r|) above the density threshold of `term`.
function sample(term, rng, count)
    pts = [(2 .* randn(rng, 3) .* (1 + 6 * rand(rng))) for _ in 1:count]
    n = [10 * exp(-2 * sqrt(sum(abs2, p))) for p in pts]
    keep = findall(>=(term.density), n)
    return pts[keep], n[keep]
end

function part2()
    term = PureXC.vdw_df1()
    pts, n = sample(term, MersenneTwister(3), 600)
    N = length(n)
    q0 = [PureXC._nlc_point(term, Val(0), n[i], (2 * n[i])^2).p[1] for i in 1:N]
    counts = zeros(Int, 4)
    dmax = 0.0
    for i in 1:N, j in 1:N
        i == j && continue
        R = sqrt(sum(abs2, pts[i] .- pts[j]))
        d1, d2 = q0[i] * R, q0[j] * R
        dmax = max(dmax, d1, d2)
        counts[region(d1, d2)] += 1
    end
    println("== table regions over ", N * (N - 1), " ordered pairs; largest d = ", dmax)
    foreach(k -> println(REGIONS[k], " ", counts[k]), 1:4)
    cfg = VdWKernelReference.default_config(Float64)
    worst = 0.0
    for lo in [24.0, 30.0, 60.0], hi in [24.0, 40.0, 100.0]
        hi >= lo || continue
        want = VdWKernelReference.kernel_phi(hi, lo, cfg)
        got = PureXC.vdw_kernel(PureXC.VDW_KERNEL_TABLE, hi, lo).phi
        worst = max(worst, abs(got - want) / abs(want))
    end
    println("asymptote vs reference, relative: ", worst)
    return nothing
end

@strict_policy (:typestable, :noboxing)

end

VdWDomain.part1()
VdWDomain.part2()
