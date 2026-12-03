# The QuantumEngine arm of the oracle speed gate, and the driver that interleaves it with the
# oracle's timing harness (`bench/oracle_harness`, two builds).
#
# `arm` times QuantumEngine's kernels on one case, as the harness times the oracle's: setup
# (geometry, basis sets, Schwarz bounds, the core-Hamiltonian guess density, the RI contexts,
# workspaces) untimed, then per kernel one warm-up call and `--reps` calls each timed alone. It
# prints a JSON header line and one JSON line per kernel, the fields the harness prints:
#
#     julia --project=QuantumEngine -t <threads>,0 --gcthreads=1,0 QuantumEngine/bench/oracle_gate.jl
#         arm --case water --kernels overlap,kinetic --threads 1 --nocc 5 --reps 7 [--aux <name>]
#
# `drive` runs the gate: 7 rounds; in each, every group runs the QuantumEngine arm and the
# oracle's `release` and `native` builds as separate processes, in an order rotated by the
# round. It needs QUANTUM_ENGINE_ORACLE_HARNESS_RELEASE, QUANTUM_ENGINE_ORACLE_HARNESS_NATIVE,
# QUANTUM_ENGINE_ORACLE_COMMIT and QUANTUM_ENGINE_BASIS_DIR, and records `--lock` (the clock-lock
# verification) verbatim:
#
#     julia --project=QuantumEngine QuantumEngine/bench/oracle_gate.jl drive --lock "<result>" [--mac]

include(joinpath(@__DIR__, "common.jl"))
using QuantumEngine.Integrals: MDEngine, JKWorkspace, ERIWorkspace, RIContext, eri_shell_quartet!,
    schwarz_bounds, jk!, coulomb!, exchange!, two_center, three_center!, ri_coulomb!, ri_exchange!

const KERNELS = (
    "overlap", "kinetic", "nuclear_sweep", "core_hamiltonian", "eri_sweep", "ri_2c", "ri_3c_sweep",
    "jk", "j", "k", "ri_j", "ri_j_direct", "ri_k", "ri_k_direct",
)
const RI_KERNELS = ("ri_2c", "ri_3c_sweep", "ri_j", "ri_j_direct", "ri_k", "ri_k_direct")

# Quartets with `Q_ab Q_cd` below this are skipped in `eri_sweep`, as in the harness.
const SCHWARZ_CUT = 1.0e-12

# The occupied counts of the guess densities: `Σ Z / 2` where the guess gap there is above
# `GAP_MIN` (water 3.84 Ha, benzene 1.79e-6 Ha, both measured with this arm).
const NOCC = Dict("water" => 5, "benzene" => 21)

# The cases and auxiliary sets of the gate. The label is the oracle's basis name; QuantumEngine
# reads def2-SVP-JKFIT from the vendored copy of the oracle's file.
const CASES = ("water", "benzene")
const AUX = ("def2-universal-jkfit", "def2-svp-jkfit")

# The relative agreement required of the arms' `check` values: 1e-8 plus twice the largest
# relative change of ½ tr(P J) and ½ tr(P K) between `boys!` and the oracle's Boys algorithm
# (1.28e-9, benzene K at each arm's own guess density; test item "oracle boys: effect on
# integrals").
const TOL_CHECK = 1.0e-8 + 2 * 1.28e-9
const TOL_NELEC = 1.0e-10

function aux_basis(mol, name::AbstractString)
    name == "def2-svp-jkfit" &&
        return build_basis(mol, "oracle-def2-svp-jkfit"; paths = [joinpath(PROJECT_DIR, "test", "oracle", "basis")])
    name == "def2-universal-jkfit" && return build_basis(mol, name)
    throw(ArgumentError("bench: unknown auxiliary set $name"))
end

sum_squares(X) = sum(abs2, X)
half_trace(P, X) = sum(P .* X) / 2

function arm(args)
    case = getopt(args, "case", nothing)
    kernels = split(getopt(args, "kernels", nothing), ',')
    threads = parse(Int, getopt(args, "threads", nothing))
    nocc = parse(Int, getopt(args, "nocc", nothing))
    reps = parse(Int, getopt(args, "reps", nothing))
    auxname = getopt(args, "aux", "")
    BLAS.set_num_threads(threads)
    for k in kernels
        k in KERNELS || throw(ArgumentError("bench: unknown kernel $k"))
        (k in RI_KERNELS) == !isempty(auxname) ||
            throw(ArgumentError("bench: kernel $k: the RI kernels need --aux and the others run without it"))
    end

    mol = case_molecule(case)
    bs = build_basis(mol, "6-31g")
    aux = isempty(auxname) ? nothing : aux_basis(mol, auxname)
    g = core_guess(bs, mol, nocc)
    P, Cocc = g.P, g.Cocc
    eng = MDEngine(bs)
    n = bs.nao
    println(
        json_line(
            (
                arm = "qe", build = "julia", commit = qe_commit(), case, basis = "6-31g",
                aux = isempty(auxname) ? nothing : auxname, threads, julia_threads = Threads.nthreads(),
                blas_threads = BLAS.get_num_threads(), nao = n, naux = aux === nothing ? 0 : aux.nao, nocc,
                nelec_check = sum(P .* g.S), gap = g.gap, julia = string(VERSION), cpu = Sys.cpu_info()[1].model,
                blas = blas_backend(), check_bounds = check_bounds_label(),
            )
        )
    )

    for kernel in kernels
        count = 0
        X = zeros(n, n)
        if kernel in ("overlap", "kinetic", "nuclear_sweep", "core_hamiltonian")
            ws = OneElectronWorkspace(bs; nworkers = threads)
            V = zeros(n, n)
            f = kernel == "overlap" ? () -> overlap!(X, bs, ws) :
                kernel == "kinetic" ? () -> kinetic!(X, bs, ws) :
                kernel == "nuclear_sweep" ? () -> nuclear_attraction!(X, bs, mol, ws) :
                () -> (kinetic!(X, bs, ws); nuclear_attraction!(V, bs, mol, ws); X .+= V)
            mn, md = time_calls(f, reps)
            close(ws)
            ns = length(bs.shells)
            kernel == "nuclear_sweep" && (count = ns * (ns + 1) ÷ 2)
            checks = (; check = kernel == "nuclear_sweep" ? 0.0 : sum_squares(X))
        elseif kernel == "eri_sweep"
            quartets, qbufs = eri_quartets(eng, SCHWARZ_CUT)
            ws = eng.workspaces[1]
            mn, md = time_calls(() -> eri_sweep!(qbufs, quartets, ws, eng), reps)
            count = length(quartets)
            checks = (; check = 0.0)
        elseif kernel in ("jk", "j", "k")
            ws = JKWorkspace(eng; nworkers = threads)
            K = zeros(n, n)
            f = kernel == "jk" ? () -> jk!((X,), (K,), ws, eng, (P,)) :
                kernel == "j" ? () -> coulomb!(X, ws, eng, P) : () -> exchange!(X, ws, eng, P)
            mn, md = time_calls(f, reps)
            close(ws)
            checks = kernel == "jk" ? (; check_j = half_trace(P, X), check_k = half_trace(P, K)) :
                (; check = half_trace(P, X))
        elseif kernel == "ri_2c"
            local V2
            mn, md = time_calls(() -> (V2 = two_center(aux)), reps)
            checks = (; check = sum_squares(V2))
        elseif kernel == "ri_3c_sweep"
            B = zeros(n * (n + 1) ÷ 2, aux.nao)
            ws = ERIWorkspace(eng, aux)
            mn, md = time_calls(() -> three_center!(B, ws, eng, aux), reps)
            count = length(aux.shells) * length(bs.shells) * (length(bs.shells) + 1) ÷ 2
            checks = (; check = 0.0)
        else
            direct = endswith(kernel, "_direct")
            ctx = direct ? RIContext(bs, aux; memory_limit_bytes = 0, nworkers = threads) :
                RIContext(bs, aux; nworkers = threads)
            ctx.in_core == !direct || error("bench: $kernel needs an $(direct ? "direct" : "in-core") RIContext")
            if startswith(kernel, "ri_j")
                mn, md = time_calls(() -> ri_coulomb!(X, ctx, P), reps)
            else
                # `ri_exchange!` returns K of `Cocc Coccᵀ`, without the factor 2 of `P`; the
                # oracle's `build_k_ri_mode` returns K in the same convention, so ½ tr(P K) agrees
                # between the arms (and is half of ½ tr(P K) with the exact K of `P`).
                mn, md = time_calls(() -> ri_exchange!(X, ctx, Cocc), reps)
            end
            close(ctx)
            checks = (; check = half_trace(P, X))
        end
        println(
            json_line(
                (;
                    arm = "qe", build = "julia", case, aux = isempty(auxname) ? nothing : auxname, kernel,
                    threads, reps, min_ns = mn, median_ns = md, count, checks...,
                )
            )
        )
    end
    return nothing
end

# The groups of the gate: (aux, threads, kernels). Every kernel runs at 1 thread; the threaded
# kernels of both programs (the one-electron builders, J/K and RI-J/RI-K) also at 4 threads.
const GROUPS = (
    (nothing, 1, ("overlap", "kinetic", "nuclear_sweep", "core_hamiltonian", "eri_sweep", "jk", "j", "k")),
    (:aux, 1, ("ri_2c", "ri_3c_sweep", "ri_j", "ri_j_direct", "ri_k", "ri_k_direct")),
    (nothing, 4, ("overlap", "kinetic", "core_hamiltonian", "jk", "j", "k")),
    (:aux, 4, ("ri_j", "ri_j_direct", "ri_k", "ri_k_direct")),
)

const ROUNDS = 7
const REPS = 7

function needenv(name)
    v = get(ENV, name, "")
    isempty(v) && error("bench: $name is not set")
    return v
end

# The oracle reads basis files from `basis_sets/`, `../basis_sets/` or `../../basis_sets/` before
# QUANTUM_ENGINE_BASIS_DIR; its arms run in an empty directory where none of them exists.
function oracle_workdir()
    dir = mktempdir()
    for rel in ("basis_sets", joinpath("..", "basis_sets"), joinpath("..", "..", "basis_sets"))
        ispath(joinpath(dir, rel)) && error("bench: $(normpath(joinpath(dir, rel))) exists; the oracle would read it")
    end
    return dir
end

relclose(a, b, tol) = abs(a - b) <= tol * max(abs(a), abs(b))

function guard_group(lines, nocc, threads)
    problems = String[]
    for l in lines
        if haskey(l, "nelec_check")
            relclose(l["nelec_check"], 2nocc, TOL_NELEC) ||
                push!(problems, "$(l["arm"])/$(l["build"]): nelec_check $(l["nelec_check"]), expected $(2nocc)")
            l["gap"] > GAP_MIN || push!(problems, "$(l["arm"])/$(l["build"]): gap $(l["gap"]) Ha at nocc $nocc")
            if l["arm"] == "qe"
                l["julia_threads"] == l["blas_threads"] == threads ||
                    push!(problems, "qe: julia_threads $(l["julia_threads"]), blas_threads $(l["blas_threads"]), threads $threads")
            else
                l["rayon_threads"] == threads ||
                    push!(problems, "oracle/$(l["build"]): rayon_threads $(l["rayon_threads"]), threads $threads")
            end
        end
    end
    rows = [l for l in lines if haskey(l, "kernel")]
    for kernel in unique(l["kernel"] for l in rows)
        ks = [l for l in rows if l["kernel"] == kernel]
        ref = first(ks)
        for l in ks[2:end]
            l["count"] == ref["count"] || push!(
                problems,
                "$kernel count: $(ref["arm"])/$(ref["build"]) $(ref["count"]), $(l["arm"])/$(l["build"]) $(l["count"]), difference $(l["count"] - ref["count"])",
            )
            for key in ("check", "check_j", "check_k")
                haskey(ref, key) || continue
                relclose(l[key], ref[key], TOL_CHECK) || push!(
                    problems,
                    "$kernel $key: $(ref["arm"])/$(ref["build"]) $(ref[key]), $(l["arm"])/$(l["build"]) $(l[key])",
                )
            end
        end
    end
    return problems
end

function drive(args)
    lock = getopt(args, "lock", nothing)
    mac = "--mac" in args
    harness = Dict(
        "release" => needenv("QUANTUM_ENGINE_ORACLE_HARNESS_RELEASE"),
        "native" => needenv("QUANTUM_ENGINE_ORACLE_HARNESS_NATIVE"),
    )
    oracle_commit = needenv("QUANTUM_ENGINE_ORACLE_COMMIT")
    needenv("QUANTUM_ENGINE_BASIS_DIR")
    rustc = readchomp(`rustc --version`)
    env = copy(ENV)
    env["QUANTUMENGINE_COMMIT"] = qe_commit()
    script = @__FILE__

    runs = Tuple{String, Union{Nothing, String}, Int, Tuple}[]
    for case in CASES, (auxkind, threads, kernels) in GROUPS
        auxes = auxkind === nothing ? (nothing,) : AUX
        for aux in auxes
            push!(runs, (case, aux, threads, kernels))
        end
    end
    arms = ("qe", "release", "native")
    collected = Dict{Any, Vector{Dict{String, Any}}}()
    for r in 1:ROUNDS, run in runs
        case, aux, threads, kernels = run
        auxargs = aux === nothing ? String[] : ["--aux", aux]
        nocc = NOCC[case]
        ks = join(kernels, ',')
        for a in circshift(collect(arms), r - 1)
            cmd = if a == "qe"
                setenv(
                    `$(julia_cmd(PROJECT_DIR, threads)) $script arm --case $case --kernels $ks --threads $threads --nocc $nocc --reps $REPS $auxargs`,
                    env,
                )
            else
                Cmd(
                    `$(harness[a]) --xyz $(case_path(case)) --basis 6-31g $auxargs --kernels $ks --threads $threads --nocc $nocc --reps $REPS --build $a`;
                    dir = oracle_workdir(), env,
                )
            end
            append!(get!(() -> Dict{String, Any}[], collected, (run, r)), json_lines(cmd))
        end
        println(stderr, "round $r: $case aux=$aux threads=$threads done")
    end

    table = []
    failed_guards = String[]
    for run in runs
        case, aux, threads, kernels = run
        allrounds = reduce(vcat, (collected[(run, r)] for r in 1:ROUNDS))
        problems = guard_group(allrounds, NOCC[case], threads)
        if !isempty(problems)
            msg = "guard failure, no verdict for $case aux=$aux threads=$threads:\n  " * join(problems, "\n  ")
            println(stderr, msg)
            push!(failed_guards, msg)
            continue
        end
        for kernel in kernels
            rows = [l for l in allrounds if get(l, "kernel", "") == kernel]
            qe = [l for l in rows if l["arm"] == "qe"]
            or = [l for l in rows if l["arm"] == "oracle"]
            t_qe = minimum(l["min_ns"] for l in qe)
            best = argmin(l -> l["min_ns"], or)
            t_or = best["min_ns"]
            push!(
                table, (
                    case, aux, kernel, threads, t_qe_ns = t_qe, t_oracle_ns = t_or, oracle_build = best["build"],
                    speedup = t_or / t_qe,
                    median_qe_ns = sorted_median(sort!([l["median_ns"]::Int for l in qe])),
                    median_oracle_release_ns = sorted_median(sort!([l["median_ns"]::Int for l in or if l["build"] == "release"])),
                    median_oracle_native_ns = sorted_median(sort!([l["median_ns"]::Int for l in or if l["build"] == "native"])),
                    count = first(qe)["count"],
                ),
            )
        end
    end
    qe_header = first(l for l in collected[(first(runs), 1)] if l["arm"] == "qe" && haskey(l, "nelec_check"))
    path = write_results(
        mac ? "oracle_gate_mac" : "oracle_gate", (
            oracle_commit, oracle_builds = ("release", "native"), rustc, julia = string(VERSION),
            cpu = Sys.cpu_info()[1].model, blas = qe_header["blas"], qe_commit = env["QUANTUMENGINE_COMMIT"],
            lock, rounds = ROUNDS, reps = REPS, nocc = NOCC, tol_check = TOL_CHECK,
            statistic = "min over rounds of each arm's min_ns; the oracle's faster build", rows = table,
            guard_failures = failed_guards,
        )
    )
    for row in table
        println(json_line(row))
    end
    println(stderr, "wrote ", path)
    slow = [row for row in table if !(row.speedup > 1)]
    for row in slow
        println(stderr, "STOP: $(row.case) aux=$(row.aux) $(row.kernel) threads=$(row.threads) speed-up $(row.speedup)")
    end
    (isempty(slow) && isempty(failed_guards)) || exit(1)
    return nothing
end

function main(args)
    isempty(args) && throw(ArgumentError("bench: oracle_gate.jl takes arm or drive"))
    args[1] == "arm" && return arm(args)
    args[1] == "drive" && return drive(args)
    throw(ArgumentError("bench: unknown mode $(args[1])"))
end

main(ARGS)
