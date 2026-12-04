# Shell-quartet throughput of `eri_shell_quartet!`: ns per shell quartet and per primitive
# quartet for (ss|ss), (pp|pp), (dd|dd) and (ff|ff) with K = 1 and 3 primitives per shell, on four
# distinct centers, at the thread count Julia was started with (run it with `-t 1,0`). Each of 7
# rounds is one Chairmarks `@be` of 50 ms, which chooses the evaluations per sample; the figure is
# the median per-call time over the samples of all rounds. Writes `bench/results/quartet_<date>.json`.
#
#     julia --project=QuantumEngine/bench -t 1,0 --gcthreads=1,0 QuantumEngine/bench/quartet_bench.jl

include(joinpath(@__DIR__, "common.jl"))
using QuantumEngine.Basis: BasisSet, Shell, ncart
using QuantumEngine.Integrals: MDEngine, eri_shell_quartet!

const ROUNDS = 7
const ROUND_SECONDS = 0.05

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
    samples = Float64[]
    evals = Int[]
    for _ in 1:ROUNDS
        b = @be f() seconds = ROUND_SECONDS
        append!(samples, (s.time * 1.0e9 for s in b.samples))
        append!(evals, (Int(s.evals) for s in b.samples))
    end
    sort!(samples)
    h = firstindex(samples) + length(samples) ÷ 2
    ns = isodd(length(samples)) ? samples[h] : (samples[h - 1] + samples[h]) / 2
    all(isfinite, buf) || error("bench: non-finite integral in the l = $l, K = $K quartet")
    return (
        class = "($("spdf"[l + 1])$("spdf"[l + 1])|$("spdf"[l + 1])$("spdf"[l + 1]))", l, K,
        primitive_quartets = K^4, samples = length(samples), evals_per_sample = extrema(evals), ns_per_shell_quartet = ns,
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
            meta = run_meta(), rounds = ROUNDS, statistic = "median per-call time over the Chairmarks samples of all rounds",
            centers_bohr = CENTERS, exponents = Dict(string(k) => v[1] for (k, v) in PRIMITIVES),
            coefficients = Dict(string(k) => v[2] for (k, v) in PRIMITIVES), cases = rows,
        )
    )
    return println(stderr, "wrote ", path)
end

main()
