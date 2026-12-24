# Whole SCF runs with the exchange-correlation potential on one BLAS thread, as the command line sets it (`DFT.ONE_BLAS_THREAD`), and without,
# at Julia's own number of BLAS threads.
#
#     julia -t WORKERS --project=QuantumEngine/bench QuantumEngine/bench/survey/blas_threads.jl CASES METHODS ROUNDS
#
# The lists are separated by commas. 6-31G, the grid of level 1, fitted J, and for b3lyp fitted K, `energy_tol = 1e-8`; one warm process, the two arms
# in turn, medians with all samples in seconds.
include(joinpath(@__DIR__, "..", "common.jl"))

using Printf
using LinearAlgebra: BLAS
using QuantumEngine.SCF: SCFOptions, run_scf, KohnSham, RIJK, RestrictedReference
using QuantumEngine.DFT: DFT, grid_level_spec, resolve_functional

const WORKERS = Threads.nthreads()

function compare(case, name, rounds)
    mol = case_molecule(case)
    bs = build_basis(mol, "6-31g")
    method = KohnSham(resolve_functional(Val(Symbol(name)), Float64), RIJK(build_basis(mol, "def2-universal-jkfit")); grid = grid_level_spec(1))
    options = SCFOptions(; energy_tol = 1.0e-8, max_iterations = 100, memory_limit_bytes = 8 * 10^9, nworkers = WORKERS)
    samples = Dict(false => Int[], true => Int[])
    runs = Dict{Bool, Any}()
    # Round 0 warms up and is not kept.
    for i in 0:rounds, one in (isodd(i) ? (false, true) : (true, false))
        DFT.ONE_BLAS_THREAD[] = one
        t = time_ns()
        runs[one] = run_scf(RestrictedReference(), mol, bs, method; options)
        i > 0 && push!(samples[one], Int(time_ns() - t))
    end
    DFT.ONE_BLAS_THREAD[] = false
    before, after = (sorted_median(sort(samples[one])) / 1.0e9 for one in (false, true))
    seconds(one) = join((@sprintf("%.3f", s / 1.0e9) for s in samples[one]), ' ')
    @printf(
        "ROW %s/%s workers=%d BLAS=%d: %.3f s [%s], with one thread in the potential %.3f s [%s], speed-up %.2f; iterations %d and %d, energy difference %.1e\n",
        case, name, WORKERS, BLAS.get_num_threads(), before, seconds(false), after, seconds(true), before / after, runs[false].iterations, runs[true].iterations, runs[true].energy - runs[false].energy,
    )
    return flush(stdout)
end

for case in split(ARGS[1], ','), name in split(ARGS[2], ',')
    compare(String(case), String(name), parse(Int, ARGS[3]))
end
