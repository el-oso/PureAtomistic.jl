# The route-B probe of `test/scans/ad_scf_probe_b.jl` timed against the oracle's `hessian_total`
# cells: H2 and water RHF/STO-3G at their minima (`h2_min`, `water_min`) and benzene RHF/6-31G,
# each from its converged SCF (1e-10 mapping, untimed, as the oracle arm's setup), at the thread
# count Julia was started with. `time_calls` with 7 samples; the D11 decomposition (the probe's
# `parts`) of the median call is recorded. Before that, the cost of one shell quartet on
# second-order Taylor centers (`Taylor{9,2}` and `Taylor{12,2}`, the probe's type) against the
# Float64 quartet, for benzene/6-31G shell classes on four distinct carbon atoms. Writes
# `bench/results/ad_scf_probe_t<threads>_<date>.json`.
#
#     julia --project=QuantumEngine/bench -t N,0 --gcthreads=1,0 QuantumEngine/bench/ad_scf_probe_bench.jl

include(joinpath(@__DIR__, "common.jl"))
using QuantumEngine.Basis: BasisSet, Shell, ncart
using QuantumEngine.Integrals: MDEngine, IntegralThresholds, eri_shell_quartet!
using QuantumEngine.SCF: SCFOptions, HartreeFock, PackedJK, RestrictedReference, run_scf
using PureTaylor: Taylor
using StaticArrays: SVector
include(joinpath(PROJECT_DIR, "test", "scans", "ad_scf_probe_b.jl"))
using .ADSCFProbeB: probe_hessian_b

const REPS = 7

# The center `c` of the shell on atom `p` (of four), its coordinate k the Taylor variable
# 3(p − 1) + k of S where S has that many variables, else constant.
function taylor_center(::Type{S}, c, p::Int) where {N, L, S <: Taylor{N, 2, <:Any, Float64, L}}
    return SVector{3, S}(ntuple(k -> S(ntuple(j -> j == 1 ? c[k] : (3(p - 1) + k <= N && j == 1 + 3(p - 1) + k ? 1.0 : 0.0), Val(L))), Val(3)))
end

function quartet_ns(::Type{S}, shells) where {S}
    offsets = cumsum([0; [ncart(s.l) for s in shells]])
    ts = [Shell{S}(S === Float64 ? s.center : taylor_center(S, s.center, i), i, s.l, S.(s.exponents), S.(s.coefficients), offsets[i]) for (i, s) in enumerate(shells)]
    bs = BasisSet(ts, last(offsets), "quartet")
    eng = MDEngine(bs; thresholds = IntegralThresholds{S}(schwarz = 0.0, density = 0.0, primitive = 0.0))
    buf = zeros(S, (ncart(s.l) for s in shells)...)
    ws = eng.workspaces[1]
    _, med = time_calls(() -> eri_shell_quartet!(buf, ws, eng, 1, 2, 3, 4), REPS)
    return med
end

function quartet_rows()
    mol = case_molecule("benzene")
    bs = build_basis(mol, "6-31g")
    carbons = [findall(s -> s.atom == a, bs.shells) for a in 1:4]
    classes = (
        ("(ss|ss) K=6", s -> iszero(s.l) && length(s.exponents) == 6),
        ("(ss|ss) K=3", s -> iszero(s.l) && length(s.exponents) == 3),
        ("(pp|pp) K=3", s -> s.l == 1 && length(s.exponents) == 3),
        ("(pp|pp) K=1", s -> s.l == 1 && length(s.exponents) == 1),
    )
    rows = []
    for (label, pick) in classes
        shells = [bs.shells[only(filter(i -> pick(bs.shells[i]), carbons[a]))] for a in 1:4]
        f64 = quartet_ns(Float64, shells)
        t9 = quartet_ns(Taylor{9, 2, 511, Float64, 55}, shells)
        t12 = quartet_ns(ADSCFProbeB.TAYLOR2, shells)
        push!(rows, (class = label, float64_ns = f64, taylor9_ns = t9, taylor12_ns = t12, taylor9_ratio = t9 / f64, taylor12_ratio = t12 / f64))
        println(json_line(rows[end]))
    end
    return rows
end

function probe_row(case, basis)
    mol = case_molecule(case)
    bs = build_basis(mol, basis)
    r = run_scf(RestrictedReference(), mol, bs, HartreeFock(PackedJK()); options = SCFOptions(; energy_tol = 1.0e-10))
    args = (mol, bs, r.mo_coefficients[1], r.mo_energies[1], r.n_alpha, r.fock[1])
    parts = Vector{Float64}[]
    mn, med = time_calls(() -> push!(parts, probe_hessian_b(args...).parts), REPS)
    samples = copy(LAST_SAMPLES)
    # The parts of the latest call whose time is the median (the samples are the last calls).
    k = findlast(==(med), samples)
    decomposition = isnothing(k) ? nothing : parts[end - length(samples) + k]
    row = (case, basis, threads = Threads.nthreads(), min_ns = mn, median_ns = med, samples_ns = samples, decomposition_s = decomposition)
    println(json_line(row))
    return row
end

function main()
    quartets = quartet_rows()
    probes = [probe_row("h2_min", "sto-3g"), probe_row("water_min", "sto-3g"), probe_row("benzene", "6-31g")]
    path = write_results(
        "ad_scf_probe_t$(Threads.nthreads())", (
            meta = run_meta(), reps = REPS, statistic = "median per-call time",
            decomposition = "nuclear + one-electron fixed-density, two-electron fixed-density, first-order one-electron, first-order two-electron Fock, response solves with P^x and W^x, response contraction, polar tensor density term, dipole-derivative term (s)",
            quartets, probes,
        )
    )
    return println(stderr, "wrote ", path)
end

main()
