# The speed gate of the post-Hartree–Fock kernels against the oracle's cached cells (`correlation_runs` of
# oracle_gate.jl). The oracle is never run.
#
#     julia --project=QuantumEngine/bench QuantumEngine/bench/correlation_gate.jl measure
#         [--kernels drpa,bws2] [--case water] [--lock "<result>"]
#
# One warm process per thread count (1 and 4) times every cell in `ROUNDS_CORRELATION` rounds of `REPS` calls (one call per round
# above 2 s). A cell's time is the median over all calls; its speed-up is the median of the faster oracle build over it.
# After the rounds one more call of every cell measures its memory: the peak resident set above that of the loaded and compiled package. On the benzene
# rows and `ccsd_t_total` it must stay below the oracle's peak. The optimization must end at most 1e-6 Ha above the oracle's energy.
# A cell at or below 1, or a check that differs from the oracle's where the two programs compute the same number, exits with 1.
# It needs QUANTUM_ENGINE_BASIS_DIR (the directory whose basis files are in the cache keys) and, with `--lock`,
# QUANTUM_ENGINE_ORACLE_COMMIT; `--lock` writes `bench/results/correlation_gate_<date>.json` with every sample.

include(joinpath(@__DIR__, "oracle_gate.jl"))
using QuantumEngine.Correlation: FrozenCore, drpa, bws2, ccsd, ccsd_t, MP2GradientWorkspace, mp2_relaxed_density!, MP2Evaluator, _correlation_gradient!, _response_kernel, _response_workers
using QuantumEngine.SCF: fock_builder
using QuantumEngine.DFT: resolve_functional, grid_level_spec, pt2

const ROUNDS_CORRELATION = 7

# One cell per row: the kernel of this program, the oracle's kernel it is compared with, whether its check is the oracle's to
# `TOL_CHECK`, and its cases. `drpa` runs on Hartree–Fock orbitals, as the oracle's cell does. `bws2` is the default variant, which
# solves other equations than the oracle; `bws2_pair` solves the oracle's. The synthetic singles of `ccsd_triples` have no phase of the orbitals in them, so its
# value depends on the signs of the orbitals, which differ between the programs ("triples: oracle kernel" compares them). `g_mp2` is the correlation part of the MP2 gradient, the
# relaxed density included and the Hartree–Fock gradient not, with the default frozen core, `g_mp2_all` with every orbital correlated, the oracle's setting; the oracle's gradient
# is no reference. `g_dh` is the PT2 part of the B2PLYP gradient on Kohn–Sham orbitals of grid level 1, the kernel of the functional and its potential's derivative
# included: the oracle calls the function of its `g_mp2` cell for it, which uses nothing of the functional. `opt_mp2` is the optimization of H2 from 1.40 bohr at the default criteria,
# `opt_dh` the same with B2PLYP on grid level 1.
const CORRELATION_CELLS = (
    (kernel = "ri_mo3", oracle = "ri_mo3", same = true, cases = ("water", "methane")),
    (kernel = "drpa", oracle = "drpa", same = true, cases = ("water", "benzene")),
    (kernel = "bws2", oracle = "bws2", same = false, cases = ("water", "benzene", "o2")),
    (kernel = "bws2_pair", oracle = "bws2", same = true, cases = ("water", "benzene", "o2")),
    (kernel = "ccsd_t_total", oracle = "ccsd_t_total", same = false, cases = ("water", "methane")),
    (kernel = "ccsd_triples", oracle = "ccsd_triples", same = false, cases = ("water", "methane")),
    (kernel = "mp2_density_all", oracle = "mp2_density", same = false, cases = ("h2_140", "water")),
    (kernel = "g_mp2_all", oracle = "g_mp2", same = false, cases = ("h2_140", "water")),
    (kernel = "g_mp2", oracle = "g_mp2", same = false, cases = ("h2_140", "water")),
    (kernel = "g_dh", oracle = "g_mp2", same = false, cases = ("h2_140", "water")),
    (kernel = "opt_mp2", oracle = "opt_total", same = false, cases = ("h2_140",)),
    (kernel = "opt_dh", oracle = "opt_total", same = false, cases = ("h2_140",)),
)

# The functional of the oracle's run that a cell is compared with, `nothing` for a run on Hartree–Fock orbitals.
cell_functional(kernel) = kernel == "opt_dh" ? "b2plyp" : nothing

# A cell that is shown and does not decide: the oracle's gradient has none of the grid terms of `g_dh`, which are nearly all of its time for H2. `opt_dh` and `g_dh` of water decide.
shown_only(kernel, case) = kernel == "g_dh" && case == "h2_140"

# The basis set of a cell: the oracle's gradient cell of water is in STO-3G.
cell_basis(kernel, case) = kernel in ("mp2_density_all", "g_mp2_all", "g_mp2", "g_dh") && case == "water" ? "sto-3g" : "6-31g"

# The O2 pair energies stand on the oracle's unconverged UHF orbitals (`o2_bws2_631g.defects`), 2.3e-6 Ha off.
check_tolerance(cell, case) = cell.kernel == "bws2_pair" && case == "o2" ? 5.0e-6 : TOL_CHECK

# The method of a cell's converged result.
cell_method(kernel) = kernel in ("g_dh", "opt_dh") ? KohnSham(resolve_functional(Val(:b2plyp)), PackedJK(); grid = grid_level_spec(1)) : HartreeFock(PackedJK())

function correlation_setup(case, basis, method)
    mol0, _ = arm_case(case)
    mult = get(MULTIPLICITY, case, 1)
    mol = Molecule(mol0.atoms; multiplicity = mult)
    bs = build_basis(mol, basis)
    ref = mult == 1 ? RestrictedReference() : UnrestrictedReference()
    r = run_scf(ref, mol, bs, method; options = SCFOptions(energy_tol = CORRELATION_CONVERGENCE, max_iterations = 200))
    n = bs.nao
    builder = fock_builder(method, ref, bs, mol, zeros(n, n), zeros(n, n); nworkers = 1, memory_limit_bytes = 2^30)
    return (; r, bs, mol, builder, aux = aux_basis(mol, CORRELATION_AUX), fc = frozen_core(mol))
end

# The metric, its inverse square root, the three-center integrals and the requested blocks of each spin.
function fitted_integrals(s, threads, blocks)
    ctx = RIContext(s.bs, s.aux; nworkers = threads, relative_cutoff = ORACLE_RELATIVE_CUTOFF)
    ns = length(s.r.mo_coefficients) == 1 ? (s.r.n_alpha,) : (s.r.n_alpha, s.r.n_beta)
    mos = map(k -> ri_mo_integrals(ctx, s.r.mo_coefficients[k], ns[k], s.bs.nao - ns[k]; blocks, frozen = s.fc), Tuple(eachindex(ns)))
    close(ctx)
    return length(mos) == 1 ? mos[1] : mos
end

# `f()` with BLAS on one thread, since its workers call BLAS themselves.
function with_worker_blas(f, threads)
    BLAS.set_num_threads(1)
    try
        return f()
    finally
        BLAS.set_num_threads(threads)
    end
end

"""
    correlation_call(kernel, s, threads) -> (call, report)

The timed call of `kernel` on the setup `s`, and the function that turns its value into `(; check, count, extra...)`.
"""
function correlation_call(kernel, s, threads)
    ovs, all3 = (:ov,), (:ov, :oo, :vv)
    if kernel == "ri_mo3"
        return () -> fitted_integrals(s, threads, all3), mo -> (; check = sum_squares(mo.ov) + sum_squares(mo.oo) + sum_squares(mo.vv), count = size(mo.ov, 3))
    elseif kernel == "drpa"
        return () -> (mo = fitted_integrals(s, threads, ovs); with_worker_blas(() -> drpa(s.r, mo; frozen = s.fc, nworkers = threads), threads)), e -> (; check = e, count = 0)
    elseif kernel in ("bws2", "bws2_pair")
        variant = kernel == "bws2" ? :bws2 : :pair
        return () -> (mo = fitted_integrals(s, threads, ovs); with_worker_blas(() -> bws2(s.r, mo; frozen = s.fc, variant, nworkers = threads), threads)),
            e -> (; check = e.E_corr, count = e.iterations)
    elseif kernel == "ccsd_t_total"
        function run()
            mo = fitted_integrals(s, threads, all3)
            return with_worker_blas(threads) do
                cc = ccsd(s.r, mo; frozen = s.fc, nworkers = threads)
                (cc, ccsd_t(cc, s.r, mo; frozen = s.fc, nworkers = threads))
            end
        end
        return run, x -> (; check = x[1].E_corr, count = x[1].iterations, e_triples = x[2])
    elseif kernel == "ccsd_triples"
        mo = fitted_integrals(s, threads, all3)
        nv, no, _ = size(mo.ov)
        ε, n = s.r.mo_energies[1], s.r.n_alpha
        f = s.fc.n_frozen
        t1 = [0.01 / (i + a - 1) for a in 1:nv, i in 1:no]
        B = reshape(mo.ov, nv * no, :)
        t2 = reshape(B * transpose(B), nv, no, nv, no) ./ [ε[f + i] + ε[f + j] - ε[n + a] - ε[n + b] for a in 1:nv, i in 1:no, b in 1:nv, j in 1:no]
        return () -> with_worker_blas(() -> ccsd_t(t1, t2, s.r, mo; frozen = s.fc, nworkers = threads), threads), e -> (; check = e, count = no)
    elseif kernel in ("mp2_density_all", "g_mp2_all", "g_mp2")
        fc = kernel == "g_mp2" ? s.fc : FrozenCore(0)
        natom = length(s.mol.atoms)
        function gradient_call()
            ctx = RIContext(s.bs, s.aux; nworkers = threads, relative_cutoff = ORACLE_RELATIVE_CUTOFF, deriv_order = 1)
            ws = MP2GradientWorkspace(s.r, s.builder, ctx, s.mol; frozen = fc, response_workers = threads)
            mp2_relaxed_density!(ws, s.r)
            close(ws)
            close(ctx)
            G = zeros(natom, 3)
            kernel == "mp2_density_all" && return (ws.v.density.E, G)
            gws = GradientWorkspace(s.mol, s.bs, s.builder; nworkers = threads)
            _correlation_gradient!(G, ws.v, gws, s.r)
            close(gws)
            return (ws.v.density.E, G)
        end
        return gradient_call, x -> (; check = kernel == "mp2_density_all" ? x[1] : sum_squares(x[2]), count = 0, gradient = vec(x[2]))
    elseif kernel == "g_dh"
        function dh_call()
            ctx = RIContext(s.bs, s.aux; nworkers = threads, relative_cutoff = ORACLE_RELATIVE_CUTOFF, deriv_order = 1)
            w_xc, response_workers = _response_workers(s.builder.xc, threads)
            xc, _ = _response_kernel(s.builder.xc, s.bs, s.mol, w_xc, 512_000_000, length(s.r.density), 0)
            ws = MP2GradientWorkspace(s.r, s.builder, ctx, s.mol; frozen = s.fc, response_workers, xc)
            mp2_relaxed_density!(ws, s.r; c = pt2(resolve_functional(Val(:b2plyp))))
            close(ws)
            close(xc)
            close(ctx)
            gws = GradientWorkspace(s.mol, s.bs, s.builder; nworkers = threads, pt2_elsewhere = true)
            G = zeros(length(s.mol.atoms), 3)
            _correlation_gradient!(G, ws.v, gws, s.r)
            close(gws)
            return (ws.v.density.E, G, ws.v.density.iterations)
        end
        return dh_call, x -> (; check = sum_squares(x[2]), count = x[3], gradient = vec(x[2]))
    elseif kernel in ("opt_mp2", "opt_dh")
        calls = Ref(0)
        function run_opt()
            nworkers = kernel == "opt_dh" ? threads : 1
            ev = MP2Evaluator(Evaluator(cell_method(kernel), "6-31g"; scf_options = SCFOptions(energy_tol = CORRELATION_CONVERGENCE), nworkers))
            calls[] = 0
            return optimize(m -> (calls[] += 1; ev(m)), s.mol)
        end
        return run_opt, r -> (; check = r.energy, count = calls[])
    end
    throw(ArgumentError("bench: unknown correlation kernel $kernel"))
end

# A memory field of this process in bytes, zero where the system has none.
function status_bytes(field)
    Sys.islinux() || return 0
    return 1024 * parse(Int, match(Regex(field * raw":\s+(\d+) kB"), read("/proc/self/status", String))[1])
end

# The peak resident set of `f()` above that of the process before it. The freed pages of earlier calls go back to the system first, else `f` reuses them unseen.
function memory_above(f)
    Sys.islinux() || return 0
    GC.gc()
    GC.gc()
    ccall(:malloc_trim, Cint, (Csize_t,), 0)
    base = status_bytes("VmRSS")
    reset_peak_rss!()
    f()
    return status_bytes("VmHWM") - base
end

function correlation_arm(kernels, case_filter)
    threads = Threads.nthreads()
    BLAS.set_num_threads(threads)
    cells = [(cell.kernel, case) for cell in CORRELATION_CELLS for case in cell.cases if cell.kernel in kernels && (isempty(case_filter) || case == case_filter)]
    places = unique((c[2], cell_basis(c...), cell_method(c[1])) for c in cells)
    setups = Dict(p => correlation_setup(p...) for p in places)
    calls = Dict(c => correlation_call(c[1], setups[(c[2], cell_basis(c...), cell_method(c[1]))], threads) for c in cells)
    for round in 1:ROUNDS_CORRELATION, c in cells
        call, report = calls[c]
        value = Ref{Any}()
        GC.gc()
        reset_peak_rss!()
        Base.invokelatest(time_calls, () -> (value[] = call()), REPS)
        println(json_line((; kernel = c[1], case = c[2], threads, round, samples_ns = copy(LAST_SAMPLES), maxrss_bytes = Int(Sys.maxrss()), report(value[])...)))
        flush(stdout)
    end
    # The meter sees an array of 16 MiB.
    probe = memory_above(() -> sum(ones(2^21)))
    !Sys.islinux() || probe >= 2^24 || error("bench: the memory meter reads $probe bytes for an array of $(2^24)")
    for c in cells
        println(json_line((; kernel = c[1], case = c[2], threads, memory_above_package_bytes = memory_above(calls[c][1]))))
    end
    return nothing
end

function measure_correlation(args)
    kernels = split(getopt(args, "kernels", join((c.kernel for c in CORRELATION_CELLS), ',')), ',')
    case_filter = getopt(args, "case", "")
    env = copy(ENV)
    env["QUANTUMENGINE_COMMIT"] = qe_commit()
    lines = Dict{String, Any}[]
    for threads in (1, 4)
        append!(lines, json_lines(setenv(`$(julia_cmd(BENCH_DIR, threads)) $(@__FILE__) arm --kernels $(join(kernels, ',')) --case $case_filter`, env)))
    end
    runs = correlation_runs()
    oracle = oracle_entries(runs)
    table, bad = [], String[]
    for cell in CORRELATION_CELLS, case in cell.cases, threads in (1, 4)
        cell_lines = [l for l in lines if l["kernel"] == cell.kernel && l["case"] == case && l["threads"] == threads]
        mine = [l for l in cell_lines if haskey(l, "samples_ns")]
        isempty(mine) && continue
        run = only(r for r in runs if r.case == case && r.threads == threads && cell.oracle in r.kernels && get(r.dft, :functional, nothing) == cell_functional(cell.kernel))
        ref = Dict(b => only(l for l in oracle_part(run, oracle[(run, b)], cell.oracle).entry["lines"] if get(l, "kernel", "") == cell.oracle) for b in BUILDS)
        build = argmin(b -> pooled_median([ref[b]]), collect(BUILDS))
        t_qe, t_or = pooled_median(mine), pooled_median([ref[build]])
        d = first(mine)["check"] - ref[build]["check"]
        row = (;
            cell.kernel, case, threads, t_qe_ns = t_qe, t_oracle_ns = t_or, oracle_build = build, speedup = t_or / t_qe, check = first(mine)["check"],
            check_minus_oracle = d, count = first(mine)["count"], count_oracle = ref[build]["count"], maxrss_qe_bytes = maximum(l["maxrss_bytes"] for l in mine),
            memory_qe_bytes = only(l["memory_above_package_bytes"] for l in cell_lines if haskey(l, "memory_above_package_bytes")),
            maxrss_oracle_bytes = get(ref[build], "peak_rss_bytes", nothing),
        )
        push!(table, row)
        println(json_line(row))
        row.speedup > 1 || shown_only(cell.kernel, case) || push!(bad, "$(cell.kernel) $case at $threads threads: speed-up $(row.speedup)")
        cell.same && abs(d) > check_tolerance(cell, case) * max(1, abs(row.check)) && push!(bad, "$(cell.kernel) $case at $threads threads: check differs by $d")
        cell.kernel in ("opt_mp2", "opt_dh") && d > 1.0e-6 && push!(bad, "$(cell.kernel) at $threads threads: the energy is $d above the oracle's")
        limit = row.maxrss_oracle_bytes
        (case == "benzene" || cell.kernel == "ccsd_t_total") && !isnothing(limit) && row.memory_qe_bytes > limit &&
            push!(bad, "$(cell.kernel) $case at $threads threads: $(row.memory_qe_bytes) bytes above the package, the oracle's peak is $limit")
    end
    # Time per CCSD iteration, both programs: the whole run less the tensors and the triples.
    for case in ("water", "methane"), threads in (1, 4)
        t(k) = [r for r in table if r.kernel == k && r.case == case && r.threads == threads]
        parts = t.(("ccsd_t_total", "ri_mo3", "ccsd_triples"))
        all(==(1), length.(parts)) || continue
        total, tensors, triples = only.(parts)
        qe = (total.t_qe_ns - tensors.t_qe_ns - triples.t_qe_ns) / total.count
        or = (total.t_oracle_ns - tensors.t_oracle_ns - triples.t_oracle_ns) / total.count_oracle
        println(json_line((; kernel = "ccsd_iteration", case, threads, t_qe_ns = qe, t_oracle_ns = or, speedup = or / qe)))
        or / qe > 1 || push!(bad, "ccsd_iteration $case at $threads threads: speed-up $(or / qe)")
    end
    # Time per energy-and-gradient evaluation of the optimization: the two gradients take different numbers of steps.
    for r in table
        r.kernel in ("opt_mp2", "opt_dh") || continue
        per = (r.t_oracle_ns / r.count_oracle) / (r.t_qe_ns / r.count)
        println(json_line((; kernel = r.kernel * "_evaluation", r.case, r.threads, t_qe_ns = r.t_qe_ns / r.count, t_oracle_ns = r.t_oracle_ns / r.count_oracle, speedup = per)))
        per > 1 || push!(bad, "$(r.kernel) per evaluation at $(r.threads) threads: speed-up $per")
    end
    lock = getopt(args, "lock", "")
    if !isempty(lock)
        path = write_results(
            "correlation_gate", (;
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
    ARGS[1] == "arm" ? correlation_arm(split(getopt(ARGS, "kernels", nothing), ','), getopt(ARGS, "case", "")) : measure_correlation(ARGS)
end
