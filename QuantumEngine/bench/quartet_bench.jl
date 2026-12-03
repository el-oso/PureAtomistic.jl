# Shell-quartet throughput of `eri_shell_quartet!`: ns per shell quartet and per primitive
# quartet for (ss|ss), (pp|pp), (dd|dd) and (ff|ff) with K = 1 and 3 primitives per shell, on four
# distinct centers, at the thread count Julia was started with (run it with `-t 1,0`). Each round
# times a batch of calls long enough to dwarf the clock's resolution; the figure is the minimum
# over 7 rounds. Writes `bench/results/quartet_<date>.json`.
#
#     julia --project=QuantumEngine -t 1,0 --gcthreads=1,0 QuantumEngine/bench/quartet_bench.jl

include(joinpath(@__DIR__, "common.jl"))
using QuantumEngine.Basis: BasisSet, Shell, ncart
using QuantumEngine.Integrals: MDEngine, eri_shell_quartet!

const ROUNDS = 7
const ROUND_NS = 50_000_000

# Four distinct centers (bohr), no two on a common axis, 1.4 to 3.1 bohr apart.
const CENTERS = ([0.0, 0.0, 0.0], [0.0, 0.0, 1.4], [1.2, 0.3, 2.1], [-0.7, 1.1, 0.9])
# K = 1: one exponent of valence size; K = 3: a tight, a valence and a diffuse primitive.
const PRIMITIVES = Dict(1 => ([0.8], [1.0]), 3 => ([5.0, 1.2, 0.3], [0.2, 0.5, 0.4]))

function quartet_case(l::Int, K::Int)
    e, c = PRIMITIVES[K]
    n = ncart(l)
    shells = [Shell(CENTERS[i], i, l, e, c, (i - 1) * n) for i in 1:4]
    bs = BasisSet(shells, 4n, "quartet l=$l K=$K")
    eng = MDEngine(bs)
    buf = zeros(n, n, n, n)
    ws = eng.workspaces[1]
    f() = eri_shell_quartet!(buf, ws, eng, 1, 2, 3, 4)
    f()
    t1 = time_ns()
    f()
    once = max(1, Int(time_ns() - t1))
    ncalls = max(1, cld(ROUND_NS, once))
    best = typemax(Int)
    for _ in 1:ROUNDS
        t0 = time_ns()
        for _ in 1:ncalls
            f()
        end
        best = min(best, Int(time_ns() - t0))
    end
    ns = best / ncalls
    all(isfinite, buf) || error("bench: non-finite integral in the l = $l, K = $K quartet")
    return (
        class = "($("spdf"[l + 1])$("spdf"[l + 1])|$("spdf"[l + 1])$("spdf"[l + 1]))", l, K,
        primitive_quartets = K^4, calls_per_round = ncalls, ns_per_shell_quartet = ns,
        ns_per_primitive_quartet = ns / K^4,
    )
end

function main()
    rows = [quartet_case(l, K) for l in 0:3 for K in (1, 3)]
    for r in rows
        println(json_line(r))
    end
    path = write_results(
        "quartet", (
            meta = run_meta(), rounds = ROUNDS, statistic = "min over rounds of (round time / calls)",
            centers_bohr = CENTERS, exponents = Dict(string(k) => v[1] for (k, v) in PRIMITIVES),
            coefficients = Dict(string(k) => v[2] for (k, v) in PRIMITIVES), cases = rows,
        )
    )
    return println(stderr, "wrote ", path)
end

main()
