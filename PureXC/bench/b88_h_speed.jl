# Interleaved timing of `b88_x` with `_b88_h_coefficients` selecting its coefficient set by a
# branch (the shipped form) against the same code with both sets computed and selected by `ifelse`.
#
#   julia --project=PureXC/bench PureXC/bench/b88_h_speed.jl [rounds] [seconds per sample]
#
# Float64, one thread. The "ifelse" arm is a renamed copy of PureXC/src/gga/b88_x.jl evaluated into
# PureXC with the body of `_b88_h_coefficients` replaced; every other method is identical. For
# K = 0 to 3, restricted and polarized, in sweep order and shuffled, it times `xc_derivatives`
# over the points one call at a time and `xc_evaluate!` over the same points as arrays. Each round
# times both arms, alternating which goes first; the speed-up of a round is ifelse/branch time
# (> 1: the branch is faster), reported as median [min, max] over rounds. It prints `uptime`
# before and after, and the allocations at Val(2).
using PureXC, PureTaylor, Chairmarks, Printf, Statistics, Random
const PX = PureXC

const SRC = read(joinpath(pkgdir(PureXC), "src", "gga", "b88_x.jl"), String)
const BRANCH = "return y0 <= convert(T, _B88_H_SWITCH) ? _b88_h_maclaurin(y0, Val(K)) : _b88_h_recurrence(y0, Val(K))"
const IFELSE = """small = _b88_h_maclaurin(y0, Val(K))
large = _b88_h_recurrence(y0, Val(K))
return ifelse(y0 <= convert(T, _B88_H_SWITCH), small, large)"""
occursin(BRANCH, SRC) || error("the branch in `_b88_h_coefficients` is not where expected")
const COPY = replace(replace(SRC, BRANCH => IFELSE), "B88Exchange" => "B88IfElse", "_b88_" => "_b88i_", "_B88_" => "_B88I_", "b88_x" => "b88i_x")
Core.eval(PX, Meta.parseall(COPY))
const b88_ifelse = Base.invokelatest(getfield, PX, :b88i_x)

const ROUNDS = length(ARGS) >= 1 ? parse(Int, ARGS[1]) : 15
const SECS = length(ARGS) >= 2 ? parse(Float64, ARGS[2]) : 0.1
const C3 = 4 * cbrt(3 * big(π)^2)^2
const C6 = 4 * cbrt(6 * big(π)^2)^2

# Reduced gradients s² (restricted) / s_σ² (per channel); channel y₀ ≈ 60.8·s², so the first five
# are below y_s = 0.625 and the other six above.
const G = [1.0e-4, 1.0e-3, 3.0e-3, 5.0e-3, 1.0e-2, 2.0e-2, 0.1, 1.0, 3.0, 30.0, 1.0e4]
const NS = [ldexp(1.0, p) for p in -20:2:32]

rpts = [(n, Float64(g * C3 * big(n)^(8 // 3))) for n in NS for g in G]
function polsig(nα, nβ, gα, gβ)
    a, b = gα * C6 * big(nα)^(8 // 3), gβ * C6 * big(nβ)^(8 // 3)
    return (Float64(a), Float64(sqrt(a * b) / 2), Float64(b))
end
ppts = [
    ((n * a, n * (1 - a)), polsig(n * a, n * (1 - a), G[i], G[mod1(i + 3, length(G))]))
        for n in NS[1:2:end] for a in (0.5, 0.8) for i in eachindex(G)
]
rarr(p) = ([x[1] for x in p], [x[2] for x in p])
parr(p) = (reduce(hcat, [collect(x[1]) for x in p]), reduce(hcat, [collect(x[2]) for x in p]))
const CASES = [
    ("restricted", rpts), ("polarized", ppts),
    ("restricted shuffled", shuffle(Xoshiro(1), rpts)), ("polarized shuffled", shuffle(Xoshiro(2), ppts)),
]

# Sum of every output, so no derivative is dead code.
function run_xc(f, k::Val, pts)
    s = 0.0
    for (ρ, σ) in pts
        s += sum(x -> sum(x), values(xc_derivatives(f, k, ρ, σ)))
    end
    return s
end

load() = strip(read(`uptime`, String))
# Time the arms in alternating order per round; return one time vector per arm.
function interleave(fs)
    t = [Float64[] for _ in fs]
    for r in 1:ROUNDS
        for i in (isodd(r) ? eachindex(fs) : reverse(eachindex(fs)))
            push!(t[i], median(@be fs[i]() seconds = SECS).time)
        end
    end
    return t
end
su(t) = (r = t[1] ./ t[2]; @sprintf("%.2f [%.2f, %.2f]", median(r), minimum(r), maximum(r)))

println("load before: ", load())
rows = []
for K in 0:3, (case, pts) in CASES
    k = Val(K)
    # The arms' sums are bit-identical.
    sums = (run_xc(b88_x(), k, pts), run_xc(b88_ifelse(), k, pts))
    sums[1] === sums[2] || error("arms differ at K = $K, $case")
    tx = interleave([() -> run_xc(b88_ifelse(), k, pts), () -> run_xc(b88_x(), k, pts)])
    n = length(pts)
    push!(rows, ("xc_derivatives", K, case, median(tx[1]) * 1.0e9 / n, median(tx[2]) * 1.0e9 / n, su(tx)))
    ρ, σ = startswith(case, "polarized") ? parr(pts) : rarr(pts)
    fo, fn = b88_ifelse(), b88_x()
    oo, on = xc_outputs(fo, k, ρ, σ), xc_outputs(fn, k, ρ, σ)
    ta = interleave([() -> xc_evaluate!(oo, fo, k, ρ, σ), () -> xc_evaluate!(on, fn, k, ρ, σ)])
    all(i -> oo[i] == on[i], eachindex(oo)) || error("xc_evaluate! arms differ at K = $K, $case")
    push!(rows, ("xc_evaluate!", K, case, median(ta[1]) * 1.0e9 / n, median(ta[2]) * 1.0e9 / n, su(ta)))
    @printf("K=%d %-19s done\n", K, case)
end
println("load after: ", load())

println("\nns per point (median over rounds); speed-up = ifelse/branch per round, median [min, max]")
println("| call | K | case | ifelse | branch | speed-up |")
println("|---|---|---|---|---|---|")
for (c, K, case, a, b, s) in rows
    @printf("| %s | %d | %s | %.1f | %.1f | %s |\n", c, K, case, a, b, s)
end

alloc_xc(f, ρ, σ) = @allocated xc_derivatives(f, Val(2), ρ, σ)
println("\nallocations of xc_derivatives at Val(2), bytes:")
for (name, f) in (("ifelse", b88_ifelse()), ("branch", b88_x()))
    r, p = rpts[50], ppts[50]
    alloc_xc(f, r...); alloc_xc(f, p...)
    println("  ", name, ": restricted ", alloc_xc(f, r...), ", polarized ", alloc_xc(f, p...))
end
