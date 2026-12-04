# The QuantumEngine arm of the oracle speed gate, and the driver that compares it with the
# oracle's timing harness (`bench/oracle_harness`, two builds).
#
# `arm` times QuantumEngine's kernels on one case, as the harness times the oracle's: setup
# (geometry, basis sets, Schwarz bounds, the core-Hamiltonian guess density, the RI contexts,
# workspaces) untimed, then per kernel one warm-up call and `--reps` calls each timed alone. It
# prints a JSON header line and one JSON line per kernel, the fields the harness prints:
#
#     julia --project=QuantumEngine/bench -t <threads>,0 --gcthreads=1,0 QuantumEngine/bench/oracle_gate.jl
#         arm --case water --kernels overlap,kinetic --threads 1 --nocc 5 --reps 7 [--aux <name>]
#
# `drive` runs the gate: 7 rounds of the QuantumEngine arm for every group, each a separate
# process. The oracle's `release` and `native` builds run once per group and are cached in
# `bench/results/oracle_cache/` (see `ORACLE_CACHE_DIR`); a group whose oracle arms are not cached
# runs them in the first round, beside the QuantumEngine arm. It needs
# QUANTUM_ENGINE_ORACLE_HARNESS_RELEASE, QUANTUM_ENGINE_ORACLE_HARNESS_NATIVE,
# QUANTUM_ENGINE_ORACLE_COMMIT and QUANTUM_ENGINE_BASIS_DIR, and records `--lock` (the clock-lock
# verification) verbatim, in the results and in each oracle cache entry it writes:
#
#     julia --project=QuantumEngine/bench QuantumEngine/bench/oracle_gate.jl drive --lock "<result>" [--mac]

include(joinpath(@__DIR__, "common.jl"))
using LinearAlgebra: dot
using QuantumEngine.Integrals: MDEngine, JKWorkspace, ERIWorkspace, RIContext, eri_shell_quartet!,
    schwarz_bounds, jk!, coulomb!, exchange!, two_center, three_center!, ri_coulomb!, ri_exchange!,
    mo_eri_ovov, mo_eri_oovv, ri_mo_tensor, overlap_gradient!, kinetic_gradient!, nuclear_attraction_gradient!,
    ERIGradientWorkspace, eri_gradient_contract!, ri_three_center_gradient!, ri_two_center_gradient!, pair_index,
    HessianWorkspace, overlap_hessian!, kinetic_hessian!, nuclear_attraction_hessian!

const KERNELS = (
    "overlap", "kinetic", "nuclear_sweep", "core_hamiltonian", "eri_sweep", "ri_2c", "ri_3c_sweep",
    "jk", "j", "k", "ri_j", "ri_j_direct", "ri_k", "ri_k_direct", "mo_ovov", "mo_oovv", "ri_mo",
    "g_one", "g_pulay", "g_eri", "g_eri_uhf", "g_ri_j", "g_ri_k", "h_overlap", "h_kinetic", "h_nuclear",
)
const RI_KERNELS = ("ri_2c", "ri_3c_sweep", "ri_j", "ri_j_direct", "ri_k", "ri_k_direct", "ri_mo", "g_ri_j", "g_ri_k")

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

# (kernel, aux, case) triples whose oracle `check` is a known oracle defect (docs/src/parity.md,
# "Known oracle defects"): timed, `count` compared, `check` not compared. Each row there gives the
# BigFloat reference QE's value is checked against instead.
const ORACLE_DEFECT_CHECKS = (
    ("ri_mo", "def2-universal-jkfit", "water"), ("ri_mo", "def2-universal-jkfit", "benzene"),
    ("ri_k", "def2-universal-jkfit", "benzene"), ("ri_k_direct", "def2-universal-jkfit", "benzene"),
    ("g_ri_j", "def2-universal-jkfit", "water"), ("g_ri_j", "def2-universal-jkfit", "benzene"),
    ("g_ri_k", "def2-universal-jkfit", "water"), ("g_ri_k", "def2-universal-jkfit", "benzene"),
    ("g_ri_k", "def2-svp-jkfit", "benzene"),
)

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
    orbfile = getopt(args, "orbitals", "")
    C = isempty(orbfile) ? g.C : read_orbitals(orbfile, bs.nao)
    Cocc = C[:, 1:nocc]
    P = 2 .* (Cocc * Cocc')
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
        elseif kernel in ("mo_ovov", "mo_oovv")
            Cvir = C[:, (nocc + 1):end]
            local M
            mo = kernel == "mo_ovov" ? mo_eri_ovov : mo_eri_oovv
            mn, md = time_calls(() -> (M = mo(eng, Cocc, Cvir)), reps)
            checks = (; check = sum_squares(M))
        elseif kernel == "ri_mo"
            # All MOs, from a direct context: each call computes the 3-center integrals, as the
            # oracle's `build_ri_mo_tensors` does. The check is Σ x² of the occupied-virtual block.
            ctx = RIContext(bs, aux; memory_limit_bytes = 0, nworkers = threads)
            ctx.in_core && error("bench: ri_mo needs a direct RIContext")
            local Rmo
            mn, md = time_calls(() -> (Rmo = ri_mo_tensor(ctx, C, C)), reps)
            close(ctx)
            checks = (; check = sum_squares(view(Rmo, 1:nocc, (nocc + 1):n, :)))
        elseif kernel in ("g_one", "g_pulay")
            # The one-electron gradients, contracted with `P` per atom as the oracle's
            # `grad_one_electron` (T + V) and `grad_pulay_with_w` (S, with `P` as W) contract them.
            ws = OneElectronWorkspace(bs; nworkers = threads)
            na = length(mol.atoms)
            G = zeros(na, 3)
            dA = ntuple(_ -> zeros(n, n), 3)
            dB = ntuple(_ -> zeros(n, n), 3)
            f = kernel == "g_one" ? () -> one_electron_gradient!(G, dA, dB, P, bs, mol, ws) :
                () -> overlap_gradient_w!(G, dA, P, bs, ws)
            mn, md = time_calls(f, reps)
            close(ws)
            checks = (; check = sum_squares(G))
        elseif kernel in ("h_overlap", "h_kinetic", "h_nuclear")
            # Every block ∂²X/∂R_a∂R_b over all ordered atom pairs, as the oracle's per-shell-pair
            # functions return every block; check = Σ of the squares of every block entry.
            hw = HessianWorkspace(bs)
            na = length(mol.atoms)
            blocks = [ntuple(_ -> zeros(n, n), 9) for _ in 1:na, _ in 1:na]
            f = if kernel == "h_overlap"
                () -> foreach(I -> overlap_hessian!(blocks[I], bs, I[1], I[2], hw), CartesianIndices(blocks))
            elseif kernel == "h_kinetic"
                () -> foreach(I -> kinetic_hessian!(blocks[I], bs, I[1], I[2], hw), CartesianIndices(blocks))
            else
                () -> foreach(I -> nuclear_attraction_hessian!(blocks[I], bs, mol, I[1], I[2], hw), CartesianIndices(blocks))
            end
            mn, md = time_calls(f, reps)
            checks = (; check = sum(b -> sum(sum_squares, b), blocks))
        elseif kernel in ("g_eri", "g_eri_uhf")
            # The engine and its Schwarz bounds are built in each call, as the oracle's
            # `grad_two_electron_*` computes its Schwarz bounds in each call.
            G = zeros(length(mol.atoms), 3)
            Ph = P / 2
            dens = kernel == "g_eri" ? (P,) : (Ph, Ph)
            f = () -> begin
                e1 = MDEngine(bs; deriv_order = 1)
                fill!(G, 0.0)
                eri_gradient_contract!(G, ERIGradientWorkspace(e1), e1, dens; exx = 1.0)
            end
            mn, md = time_calls(f, reps)
            checks = (; check = sum_squares(G))
        elseif kernel in ("g_ri_j", "g_ri_k")
            # The context (metric, fit and in-core three-center integrals) is built in each call,
            # as the oracle's `grad_ri_j` and `grad_ri_k` build theirs.
            G = zeros(length(mol.atoms), 3)
            f = kernel == "g_ri_j" ? () -> ri_j_gradient!(G, bs, aux, P, threads) :
                () -> ri_k_gradient!(G, bs, aux, Cocc, threads)
            mn, md = time_calls(f, reps)
            checks = (; check = sum_squares(G))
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
                    threads, reps, min_ns = mn, median_ns = md, samples_ns = copy(LAST_SAMPLES), count, checks...,
                )
            )
        )
    end
    return nothing
end

# Σ_k P ⋅ ∂(T + V)/∂R_{a,k} into `G[a, k]`, for every atom `a`.
function one_electron_gradient!(G, dT, dV, P, bs, mol, ws)
    for a in axes(G, 1)
        kinetic_gradient!(dT, bs, a, ws)
        nuclear_attraction_gradient!(dV, bs, mol, a, ws)
        for k in 1:3
            G[a, k] = dot(P, dT[k]) + dot(P, dV[k])
        end
    end
    return G
end

# Σ_k W ⋅ ∂S/∂R_{a,k} into `G[a, k]`, for every atom `a`.
function overlap_gradient_w!(G, dS, W, bs, ws)
    for a in axes(G, 1)
        overlap_gradient!(dS, bs, a, ws)
        for k in 1:3
            G[a, k] = dot(W, dS[k])
        end
    end
    return G
end

# `M` packed as `three_center!` packs `B`: row `pair_index(μ, ν)` for `μ ≥ ν`, the off-diagonal
# entries summed over both orders.
function pack_pairs(M::AbstractMatrix)
    n = size(M, 1)
    p = zeros(n * (n + 1) ÷ 2)
    for μ in 1:n, ν in 1:μ
        p[pair_index(μ, ν)] = μ == ν ? M[μ, μ] : M[μ, ν] + M[ν, μ]
    end
    return p
end

# The symmetric matrix of the packed column `p` (rows `pair_index(μ, ν)`, `μ ≥ ν`) into `M`.
function unpack_pairs!(M::AbstractMatrix, p::AbstractVector)
    for μ in axes(M, 1), ν in 1:μ
        M[μ, ν] = M[ν, μ] = p[pair_index(μ, ν)]
    end
    return M
end

# `x ↦ V⁺ x` through the context's metric eigenvectors and pseudo-inverse eigenvalues.
metric_solve(ctx, X) = ctx.metric_vectors * (ctx.inv_metric .* (ctx.metric_vectors' * X))

# The gradient of E_J = ½ γᵀ V⁺ γ, γ_A = Σ P_μν (μν|A): Γ = P_packed dᵀ and Γ2 = -½ d dᵀ, d = V⁺ γ.
function ri_j_gradient!(G, bs, aux, P, threads)
    ctx = RIContext(bs, aux; deriv_order = 1, nworkers = threads)
    ctx.in_core || error("bench: g_ri_j needs an in-core RIContext")
    try
        pp = pack_pairs(P)
        d = metric_solve(ctx, ctx.B' * pp)
        fill!(G, 0.0)
        ri_three_center_gradient!(G, ctx, pp * d')
        ri_two_center_gradient!(G, ctx, -0.5 * (d * d'))
    finally
        close(ctx)
    end
    return G
end

# The gradient of E_K = -½ Σ_ij r_ijᵀ V⁺ r_ij, r_ij[A] = (ij|A) from the in-core `B` over the occupied orbitals `C`:
# Γ[:, A] = -C D_A Cᵀ (packed) and Γ2 = ½ Σ_ij D_ij D_ijᵀ, D = V⁺ r. The ½ is the convention of
# `ri_exchange!` and of the oracle's RI-K (K of `C Cᵀ`, without the factor 2 of `P`), which the
# oracle's `grad_ri_k` differentiates.
function ri_k_gradient!(G, bs, aux, C, threads)
    ctx = RIContext(bs, aux; deriv_order = 1, nworkers = threads)
    ctx.in_core || error("bench: g_ri_k needs an in-core RIContext")
    try
        no, naux = size(C, 2), aux.nao
        R = zeros(no * no, naux)
        M = zeros(size(C, 1), size(C, 1))
        for A in 1:naux
            unpack_pairs!(M, view(ctx.B, :, A))
            R[:, A] = vec(C' * M * C)
        end
        D = metric_solve(ctx, R')'
        Γ = zeros(length(ctx.B[:, 1]), naux)
        for A in 1:naux
            Γ[:, A] = pack_pairs(-(C * reshape(view(D, :, A), no, no) * C'))
        end
        fill!(G, 0.0)
        ri_three_center_gradient!(G, ctx, Γ)
        ri_two_center_gradient!(G, ctx, 0.5 * (D' * D))
    finally
        close(ctx)
    end
    return G
end

# The orbitals file of `--orbitals`: `n` lines of `n` numbers, row `μ` of the MO coefficients, in
# the AO order both arms share; each number prints so that it parses back to the same Float64.
function write_orbitals(path, C::AbstractMatrix{Float64})
    open(path, "w") do io
        for μ in axes(C, 1)
            println(io, join((repr(x) for x in view(C, μ, :)), ' '))
        end
    end
    return path
end

function read_orbitals(path, n::Int)
    v = parse.(Float64, split(read(path, String)))
    length(v) == n * n || error("bench: $path has $(length(v)) numbers, expected $(n * n)")
    return permutedims(reshape(v, n, n))
end

# The groups of the gate: (aux, threads, kernels). Every kernel runs at 1 thread; the threaded
# kernels of the oracle (the one-electron builders, J/K, RI-J/RI-K, the MO transforms and the
# gradients) also at 4 threads. The second-derivative blocks run at 1 thread only: the oracle's
# per-shell-pair functions and QE's hessian workspace forms are both serial.
const GRADIENTS = ("g_one", "g_pulay")
const ERI_GRADIENTS = ("g_eri", "g_eri_uhf")
const RI_GRADIENTS = ("g_ri_j", "g_ri_k")
const GROUPS = (
    (nothing, 1, ("overlap", "kinetic", "nuclear_sweep", "core_hamiltonian", "eri_sweep", "jk", "j", "k")),
    (:aux, 1, ("ri_2c", "ri_3c_sweep", "ri_j", "ri_j_direct", "ri_k", "ri_k_direct", "ri_mo")),
    (nothing, 4, ("overlap", "kinetic", "core_hamiltonian", "jk", "j", "k")),
    (:aux, 4, ("ri_j", "ri_j_direct", "ri_k", "ri_k_direct", "ri_mo")),
    (nothing, 1, ("h_overlap", "h_kinetic")),
)

# The gradient groups: (cases, aux, threads, kernels). Both arms read the MO coefficients of QE's
# core guess from one file: at benzene's guess gap (1.8e-6 Ha) Σ g² changes by up to 2.5e-9 relative
# for a 1e-13 relative change of the core Hamiltonian, so two arms forming their own guesses do not
# agree to TOL_CHECK. The two-electron and RI gradients run on water only: on benzene/6-31G the
# oracle takes about 635 s per call of `grad_two_electron_with_fraction` and 37–159 s per call of
# `grad_ri_j`/`grad_ri_k` (1 thread), so seven rounds of them do not fit one timing window.
const GRAD_GROUPS = (
    (CASES, nothing, 1, GRADIENTS), (("water",), nothing, 1, ERI_GRADIENTS), (("water",), :aux, 1, RI_GRADIENTS),
    (CASES, nothing, 4, GRADIENTS), (("water",), nothing, 4, ERI_GRADIENTS), (("water",), :aux, 4, RI_GRADIENTS),
)

# The four-index MO transforms run on water only: the oracle's `transform_eri_mo` loops over every
# AO quartet times every (i, a, j, b), a cost of order nao⁴ nocc² nvir² per call.
const MO_GROUPS = (("water", 1, ("mo_ovov", "mo_oovv")), ("water", 4, ("mo_ovov", "mo_oovv")))

# The nuclear-attraction second derivatives run on water only: the oracle differentiates the analytic
# gradient by finite differences, about 362 s per call on benzene/6-31G (1 thread).
const NUCLEAR_HESSIAN_GROUPS = (("water", 1, ("h_nuclear",)),)

const ROUNDS = 7
# Criterion, which times the oracle, takes at least 10 samples; both arms use 10.
const REPS = 10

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

function guard_group(lines, case, nocc, threads)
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
            (kernel, l["aux"], case) in ORACLE_DEFECT_CHECKS && continue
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

# The oracle's timings depend only on its harness binary, the machine and the inputs, so each oracle
# arm runs once per key and its JSON lines are kept in `ORACLE_CACHE_DIR`; later drives reuse them
# and rerun only the QuantumEngine arm. The key holds the git object hash of the harness binary
# (which fixes the oracle commit, rustc and build flags), the CPU model, the arguments, and the git
# object hashes of every input file the harness reads.
const ORACLE_CACHE_DIR = joinpath(RESULTS_DIR, "oracle_cache")

git_hash(path) = readchomp(`git hash-object --no-filters $path`)

function oracle_cache_key(binary, build, case, aux, threads, kernels, orb)
    basis = needenv("QUANTUM_ENGINE_BASIS_DIR")
    files = aux === nothing ? ["6-31g.gbs"] : ["6-31g.gbs", "$aux.gbs"]
    return (
        harness = git_hash(binary), build, cpu = Sys.cpu_info()[1].model, case, aux, threads,
        kernels = collect(kernels), nocc = NOCC[case], reps = REPS, xyz = git_hash(case_path(case)),
        basis = [git_hash(joinpath(basis, f)) for f in files], orbitals = isempty(orb) ? "" : git_hash(orb),
    )
end

function oracle_cache_path(key)
    id = readchomp(pipeline(`git hash-object --stdin`; stdin = IOBuffer(json_line(key))))
    return joinpath(ORACLE_CACHE_DIR, "$id.json")
end

# The cached entry at `path`, or `nothing`; throws if the file's key differs from `key`.
function read_oracle_cache(path, key)
    isfile(path) || return nothing
    entry = to_julia(parse_json_value(read(path, String)))
    entry["key"] == to_julia(parse_json_value(json_line(key))) ||
        error("bench: $path holds another key")
    return entry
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

    runs = Tuple{String, Union{Nothing, String}, Int, Tuple, String}[]
    for case in CASES, (auxkind, threads, kernels) in GROUPS
        auxes = auxkind === nothing ? (nothing,) : AUX
        for aux in auxes
            push!(runs, (case, aux, threads, kernels, ""))
        end
    end
    for (case, threads, kernels) in (MO_GROUPS..., NUCLEAR_HESSIAN_GROUPS...)
        push!(runs, (case, nothing, threads, kernels, ""))
    end
    orbdir = mktempdir()
    for case in CASES
        mol = case_molecule(case)
        orb = write_orbitals(joinpath(orbdir, "$case.txt"), core_guess(build_basis(mol, "6-31g"), mol, NOCC[case]).C)
        for (cases, auxkind, threads, kernels) in GRAD_GROUPS
            case in cases || continue
            for aux in (auxkind === nothing ? (nothing,) : AUX)
                push!(runs, (case, aux, threads, kernels, orb))
            end
        end
    end
    builds = ("release", "native")
    oracle = Dict{Any, Any}()
    misses = 0
    for run in runs, b in builds
        key = oracle_cache_key(harness[b], b, run...)
        path = oracle_cache_path(key)
        entry = read_oracle_cache(path, key)
        entry === nothing && (misses += 1)
        oracle[(run, b)] = (; key, path, entry)
    end
    println(stderr, "oracle arms cached: $(2 * length(runs) - misses) of $(2 * length(runs))")
    mkpath(ORACLE_CACHE_DIR)
    collected = Dict{Any, Vector{Dict{String, Any}}}()
    for r in 1:ROUNDS, run in runs
        case, aux, threads, kernels, orb = run
        auxargs = aux === nothing ? String[] : ["--aux", aux]
        isempty(orb) || append!(auxargs, ["--orbitals", orb])
        nocc = NOCC[case]
        ks = join(kernels, ',')
        arms = ["qe"; [b for b in builds if oracle[(run, b)].entry === nothing]]
        for a in circshift(arms, r - 1)
            if a == "qe"
                cmd = setenv(
                    `$(julia_cmd(BENCH_DIR, threads)) $script arm --case $case --kernels $ks --threads $threads --nocc $nocc --reps $REPS $auxargs`,
                    env,
                )
                append!(get!(() -> Dict{String, Any}[], collected, (run, r)), json_lines(cmd))
            else
                cmd = Cmd(
                    `$(harness[a]) --xyz $(case_path(case)) --basis 6-31g $auxargs --kernels $ks --threads $threads --nocc $nocc --reps $REPS --build $a`;
                    dir = oracle_workdir(), env,
                )
                c = oracle[(run, a)]
                started = Libc.strftime("%Y-%m-%dT%H:%M:%S%z", time())
                lines = json_lines(cmd)
                git_hash(harness[a]) == c.key.harness || error("bench: $(harness[a]) changed during the drive")
                entry = Dict{String, Any}(
                    "key" => c.key, "measured" => started, "toolchain" => rustc, "oracle_commit" => oracle_commit,
                    "lock" => lock, "lines" => lines,
                )
                open(io -> (write_json(io, entry); println(io)), c.path, "w")
                oracle[(run, a)] = (; c.key, c.path, entry = read_oracle_cache(c.path, c.key))
            end
        end
        println(stderr, "round $r: $case aux=$aux threads=$threads $(isempty(orb) ? "" : "shared orbitals ")done")
    end

    table = []
    failed_guards = String[]
    for run in runs
        case, aux, threads, kernels, orb = run
        allrounds = reduce(vcat, (collected[(run, r)] for r in 1:ROUNDS))
        for b in builds
            append!(allrounds, oracle[(run, b)].entry["lines"])
        end
        problems = guard_group(allrounds, case, NOCC[case], threads)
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
            # Medians of the per-call times: QuantumEngine's pooled over every round, the oracle's
            # per build from its cached process; the oracle's build is the one with the lower median.
            pooled(ls) = sorted_median(sort!(reduce(vcat, (Int.(l["samples_ns"]) for l in ls))))
            t_qe = pooled(qe)
            t_build = Dict(b => pooled([l for l in or if l["build"] == b]) for b in builds)
            build = argmin(b -> t_build[b], collect(builds))
            t_or = t_build[build]
            measured = oracle[(run, build)].entry
            push!(
                table, (
                    case, aux, kernel, threads, shared_orbitals = !isempty(orb), t_qe_ns = t_qe, t_oracle_ns = t_or, oracle_build = build,
                    oracle_measured = measured["measured"], oracle_lock = measured["lock"],
                    oracle_cache = basename(oracle[(run, build)].path),
                    speedup = t_or / t_qe,
                    t_oracle_release_ns = t_build["release"], t_oracle_native_ns = t_build["native"],
                    min_qe_ns = minimum(l["min_ns"] for l in qe), min_oracle_ns = minimum(l["min_ns"] for l in or),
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
            statistic = "median of per-call times: t_QE pooled over $ROUNDS rounds of $REPS calls; t_oracle over the $REPS calls of the cached process of the build with the lower median (each after a warm-up call); speed-up = t_oracle / t_QE",
            rows = table,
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
