# The speed gate of the excited states, the polarizability and the Raman activities against the oracle's cached cells
# (`RESPONSE_ROWS` of oracle_gate.jl). The oracle is never run.
#
#     julia --project=QuantumEngine/bench QuantumEngine/bench/response_gate.jl measure
#         [--kernels tddft,raman] [--case water] [--lock "<result>"]
#
# One warm process per thread count (1 and 4) times every cell in `ROUNDS_CORRELATION` rounds of `REPS` calls (one call per
# round above 2 s). A cell's time is the median over all calls; its speed-up is the median of the faster oracle build over it.
# After the rounds one more call of every cell measures its memory, the peak resident set above that of the loaded and compiled
# package. A cell at or below 1 exits with 1. It needs QUANTUM_ENGINE_BASIS_DIR (the directory whose basis files are in the
# cache keys) and, with `--lock`, QUANTUM_ENGINE_ORACLE_COMMIT; `--lock` writes `bench/results/response_gate_<date>.json` with
# every sample.
#
# What is timed. `tddft`: ten states from a converged self-consistent field with the default iteration and the full kernel on
# the grid of the run; `tddft_dense`: the same with the whole matrix built and diagonalized, as the oracle does it. The
# oracle's kernel holds the second density derivative alone, on a grid of 50 × 110 points per atom, and it has no kernel for
# triplets, no coupling of the spins of an open shell and a wrong matrix for the full response, so its values are references for
# the spin-flip rows only (docs/src/response.md). `polarizability`: from the geometry, one self-consistent field and one
# response solve against six self-consistent fields. `raman`: from the geometry and the normal modes, against twelve
# self-consistent fields per mode.

include(joinpath(@__DIR__, "correlation_gate.jl"))
using QuantumEngine.Response: tddft, TDOptions, polarizability, polarizability_gradient, raman_activities
using QuantumEngine.Vibrations: hessian, analyze

# The kernels of this program that are timed against each kernel of the oracle.
const RESPONSE_VARIANTS = (tddft = ("tddft", "tddft_dense"), polarizability = ("polarizability",), raman = ("raman",))

# The method of the row's settings `s`.
function response_method(s)
    haskey(s, :functional) || return HartreeFock(PackedJK())
    return KohnSham(resolve_functional(Val(Symbol(s.functional)), Float64), PackedJK(); grid = grid_level_spec(s.grid_level))
end

"""
    response_call(kernel, case, s, threads) -> (call, report)

The timed call of `kernel` on `case` with the row's settings `s`, and the function that turns its value into `(; check, count)`: the sum of
the excitation energies (eV) and the number of states, the trace of the polarizability (a₀³), or the sum of the activities (Å⁴/amu).
"""
function response_call(kernel, case, s, threads)
    mol = Molecule(arm_case(case)[1].atoms; multiplicity = s.multiplicity)
    method = response_method(s)
    options = SCFOptions(energy_tol = s.scf_convergence, max_iterations = 200)
    if kernel in ("tddft", "tddft_dense")
        bs = build_basis(mol, s.basis)
        st = SCFState(s.multiplicity == 1 ? RestrictedReference() : UnrestrictedReference(), mol, bs, method; options)
        r = resume_scf(st)
        close(st)
        td = s.td == "rpa" ? :rpa : s.td == "spin_flip" ? :spin_flip : :tda
        o = TDOptions(; nstates = 10, method = td, triplets = s.td == "triplet", solver = kernel == "tddft" ? :davidson : :dense)
        return () -> tddft(r, st.builder, mol, bs; options = o, nworkers = threads),
            e -> (; check = sum(x.energy for x in e) * QuantumEngine.Units.HARTREE_TO_EV, count = length(e))
    end
    ev = Evaluator(method, s.basis; scf_options = options, nworkers = threads)
    if kernel == "polarizability"
        return () -> polarizability(ev, mol), α -> (; check = α[1, 1] + α[2, 2] + α[3, 3], count = 1)
    elseif kernel == "raman"
        modes = analyze(hessian(ev, mol), mol)
        return () -> raman_activities(polarizability_gradient(ev, mol), modes), S -> (; check = sum(S), count = length(S))
    end
    throw(ArgumentError("bench: unknown response kernel $kernel"))
end

# The cells: the kernel of this program and the row (oracle kernel, case, settings) it is compared with.
response_cells(kernels, case_filter) = [
    (kernel, row) for (row, (oracle, case, _)) in enumerate(RESPONSE_ROWS) for kernel in RESPONSE_VARIANTS[Symbol(oracle)]
        if kernel in kernels && (isempty(case_filter) || case == case_filter)
]

# The name of a row in the tables.
function row_name(row)
    oracle, case, s = RESPONSE_ROWS[row]
    return join((case, get(s, :functional, "hf"), s.basis, get(s, :td, oracle)), ' ')
end

function response_arm(kernels, case_filter)
    threads = Threads.nthreads()
    BLAS.set_num_threads(threads)
    cells = response_cells(kernels, case_filter)
    calls = Dict(c => response_call(c[1], RESPONSE_ROWS[c[2]][2], RESPONSE_ROWS[c[2]][3], threads) for c in cells)
    for round in 1:ROUNDS_CORRELATION, c in cells
        call, report = calls[c]
        value = Ref{Any}()
        GC.gc()
        Base.invokelatest(time_calls, () -> (value[] = call()), REPS)
        println(json_line((; kernel = c[1], row = c[2], threads, round, samples_ns = copy(LAST_SAMPLES), report(value[])...)))
        flush(stdout)
    end
    for c in cells
        println(json_line((; kernel = c[1], row = c[2], threads, memory_above_package_bytes = memory_above(calls[c][1]))))
    end
    return nothing
end

function measure_response(args)
    kernels = split(getopt(args, "kernels", "tddft,tddft_dense,polarizability,raman"), ',')
    case_filter = getopt(args, "case", "")
    env = copy(ENV)
    env["QUANTUMENGINE_COMMIT"] = qe_commit()
    lines = Dict{String, Any}[]
    for threads in (1, 4)
        append!(lines, json_lines(setenv(`$(julia_cmd(BENCH_DIR, threads)) $(@__FILE__) arm --kernels $(join(kernels, ',')) --case $case_filter`, env)))
    end
    # `response_runs` lists the rows in order, each at the thread counts of `RESPONSE_THREADS`.
    runs = response_runs(mktempdir())
    oracle = oracle_entries(runs)
    table, bad = [], String[]
    for (kernel, row) in response_cells(kernels, case_filter), threads in (1, 4)
        name = RESPONSE_ROWS[row][1]
        mine = [l for l in lines if l["kernel"] == kernel && l["row"] == row && l["threads"] == threads]
        timed = [l for l in mine if haskey(l, "samples_ns")]
        run = runs[(row - 1) * length(RESPONSE_THREADS) + findfirst(==(threads), RESPONSE_THREADS)]
        ref = Dict(b => only(l for l in oracle_part(run, oracle[(run, b)], name).entry["lines"] if get(l, "kernel", "") == name) for b in BUILDS)
        build = argmin(b -> pooled_median([ref[b]]), collect(BUILDS))
        t_qe, t_or = pooled_median(timed), pooled_median([ref[build]])
        r = (;
            kernel, row = row_name(row), threads, t_qe_ns = t_qe, t_oracle_ns = t_or, oracle_build = build, speedup = t_or / t_qe, check = first(timed)["check"],
            check_oracle = ref[build]["check"], count = first(timed)["count"],
            memory_qe_bytes = only(l["memory_above_package_bytes"] for l in mine if haskey(l, "memory_above_package_bytes")),
            maxrss_oracle_bytes = get(ref[build], "peak_rss_bytes", nothing),
        )
        push!(table, r)
        println(json_line(r))
        r.speedup > 1 || push!(bad, "$(kernel) $(r.row) at $threads threads: speed-up $(r.speedup)")
    end
    lock = getopt(args, "lock", "")
    if !isempty(lock)
        path = write_results(
            "response_gate", (;
                oracle_commit = needenv("QUANTUM_ENGINE_ORACLE_COMMIT"), julia = string(VERSION), cpu = Sys.cpu_info()[1].model, qe_commit = env["QUANTUMENGINE_COMMIT"],
                lock, rounds = ROUNDS_CORRELATION, reps = REPS, rows = table, failures = bad, qe_samples = lines,
            )
        )
        println(stderr, "wrote ", path)
    end
    foreach(b -> println("FAIL ", b), bad)
    return exit(isempty(bad) ? 0 : 1)
end

if abspath(PROGRAM_FILE) == (@__FILE__)
    ARGS[1] == "arm" ? response_arm(split(getopt(ARGS, "kernels", nothing), ','), getopt(ARGS, "case", "")) : measure_response(ARGS)
end
