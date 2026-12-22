# The memory of the benzene RHF/6-31G Hessian: the peak resident set of one call above that of the loaded and compiled
# package (`memory_above` of correlation_gate.jl), and beside it the peak of the whole process. A call that adds more than
# 100 MB exits with 1. Linux only.
#
#     julia --project=QuantumEngine/bench -t <threads>,0 --gcthreads=1,0 QuantumEngine/bench/hessian_memory.jl
#
# It prints one JSON line; those of 1 and 4 threads are in `bench/results/hessian_memory_benzene_<date>.jsonl`.

include(joinpath(@__DIR__, "correlation_gate.jl"))

const HESSIAN_MEMORY_LIMIT = 100 * 10^6

function hessian_memory()
    Sys.islinux() || error("bench: the memory of one call is measured on Linux only")
    threads = Threads.nthreads()
    BLAS.set_num_threads(threads)
    mol, _ = arm_case("benzene")
    options = SCFOptions(energy_tol = VIBRATIONS_CONVERGENCE, nworkers = threads)
    call() = Vibrations.hessian(Evaluator(HartreeFock(PackedJK()), "6-31g"; scf_options = options, nworkers = threads), mol; dipole = false)
    # The first call compiles what the measured one runs.
    check = sum(abs2, call().hessian)
    peak = status_bytes("VmHWM")
    # The meter sees an array of 16 MiB.
    probe = memory_above(() -> sum(ones(2^21)))
    probe >= 2^24 || error("bench: the memory meter reads $probe bytes for an array of $(2^24)")
    above = memory_above(call)
    peak = max(peak, status_bytes("VmHWM"))
    println(json_line((; kernel = "hessian_total", case = "benzene", basis = "6-31g", threads, commit = qe_commit(), cpu = cpu_model(), check, memory_above_package_bytes = above, maxrss_bytes = peak)))
    above <= HESSIAN_MEMORY_LIMIT || error("bench: the benzene Hessian adds $above bytes at $threads threads, the limit is $HESSIAN_MEMORY_LIMIT")
    return nothing
end

abspath(PROGRAM_FILE) == (@__FILE__) && hessian_memory()
