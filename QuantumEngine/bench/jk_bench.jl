# Wall time per `jk!` call on water/6-31G and benzene/6-31G. Benzene: geometry from
# `bench/oracle_cases/benzene.xyz` and the core-Hamiltonian guess `2 C_occ C_occᵀ` with
# `n_occ = Σ Z / 2`. Water: the PBE density captured in
# `test/oracle/captured/water_pbe_631g.molden` (`P = Σ_i n_i c_i c_iᵀ` of its orbitals), on that
# file's own geometry (its `[Atoms]` block), the geometry the oracle computed the density at; the
# water of `bench/oracle_cases` is rotated with respect to it. With `--density scf` both cases
# take the geometry of `bench/oracle_cases` and the converged QuantumEngine RHF density
# (`DirectJK`, `energy_tol = 1e-10`). Each arm (case, nworkers, --check-bounds) is a child process
# started with `-t <nworkers>,0 --gcthreads=1,0` that
# builds the engine and workspace untimed, makes one warm-up call and times `--reps` calls;
# the driver runs every arm once per round for 7 rounds, the arm order rotated by one each round,
# and reports the median (the figure to use) and the minimum over all timed calls (Chairmarks). Writes
# `bench/results/<name>_<date>.json`.
#
#     julia --project=QuantumEngine/bench QuantumEngine/bench/jk_bench.jl drive
#         [--cases water,benzene] [--nworkers 1,4] [--check-bounds default] [--name jk]
#         [--density guess|scf]
#     julia --project=QuantumEngine/bench QuantumEngine/bench/jk_bench.jl drive --cases benzene
#         --check-bounds default,no --name jk_bounds

include(joinpath(@__DIR__, "common.jl"))
using QuantumEngine.Integrals: MDEngine, JKWorkspace, jk!
using QuantumEngine.IO: read_molden
using QuantumEngine.SCF: run_scf, RestrictedReference, HartreeFock, DirectJK, SCFOptions, total_density

const ROUNDS = 7
const MOLDEN = joinpath(PROJECT_DIR, "test", "oracle", "captured", "water_pbe_631g.molden")

read_water_molden() = open(io -> read_molden(io; source = MOLDEN), MOLDEN)

# The molecule of `case`: with the guess density water from the molden file's `[Atoms]`, else
# `case_molecule`.
bench_molecule(case::AbstractString, mode) = case == "water" && mode == "guess" ? Molecule(read_water_molden().atoms) : case_molecule(case)
geometry_source(case::AbstractString, mode) = case == "water" && mode == "guess" ? "test/oracle/captured/water_pbe_631g.molden [Atoms]" : "bench/oracle_cases/$(case).xyz"

function density(case::AbstractString, bs, mol, mode)
    if mode == "scf"
        r = run_scf(RestrictedReference(), mol, bs, HartreeFock(DirectJK()); options = SCFOptions{Float64}(energy_tol = 1.0e-10))
        return total_density(r), "converged QuantumEngine RHF density (DirectJK, energy_tol 1e-10, $(r.iterations) iterations), E = $(r.energy) Ha"
    elseif mode != "guess"
        throw(ArgumentError("bench: --density takes guess or scf, got $mode"))
    elseif case == "water"
        d = read_water_molden()
        C = d.alpha.coefficients
        size(C, 1) == bs.nao || error("bench: the molden density has $(size(C, 1)) AOs, the basis $(bs.nao)")
        n = d.alpha.occupations
        P = zeros(bs.nao, bs.nao)
        for i in eachindex(n), b in axes(C, 1), a in axes(C, 1)
            P[a, b] += n[i] * C[a, i] * C[b, i]
        end
        return P, "captured PBE density of water_pbe_631g.molden, on that file's [Atoms] geometry"
    else
        nocc = sum(a.Z for a in mol.atoms) ÷ 2
        g = core_guess(bs, mol, nocc)
        return g.P, "core-Hamiltonian guess 2 C_occ C_occᵀ, n_occ = $nocc, gap = $(g.gap) Ha"
    end
end

function child(args)
    case = getopt(args, "case", nothing)
    nworkers = parse(Int, getopt(args, "nworkers", nothing))
    mode = getopt(args, "density", "guess")
    reps = parse(Int, getopt(args, "reps", "1"))
    BLAS.set_num_threads(nworkers)
    mol = bench_molecule(case, mode)
    bs = build_basis(mol, "6-31g")
    P, label = density(case, bs, mol, mode)
    eng = MDEngine(bs)
    ws = JKWorkspace(eng; nworkers)
    J = zeros(bs.nao, bs.nao)
    K = zeros(bs.nao, bs.nao)
    mn, md = time_calls(() -> jk!((J,), (K,), ws, eng, (P,)), reps)
    close(ws)
    S = core_guess(bs, mol, 1).S
    return println(
        json_line(
            (
                case, nworkers, check_bounds = check_bounds_label(), reps, min_ns = mn, median_ns = md, samples_ns = copy(LAST_SAMPLES),
                nao = bs.nao, geometry = geometry_source(case, mode), density = label, nelec_check = sum(P .* S),
                check_j = sum(P .* J) / 2, check_k = sum(P .* K) / 2, meta = run_meta(),
            )
        )
    )
end

function drive(args)
    cases = split(getopt(args, "cases", "water,benzene"), ',')
    nws = parse.(Int, split(getopt(args, "nworkers", "1,4"), ','))
    cbs = split(getopt(args, "check-bounds", "default"), ',')
    name = getopt(args, "name", "jk")
    mode = getopt(args, "density", "guess")
    reps = getopt(args, "reps", "1")
    arms = [(c, w, b) for c in cases for w in nws for b in cbs]
    lines = Dict{Any, Vector{Dict{String, Any}}}(a => Dict{String, Any}[] for a in arms)
    env = copy(ENV)
    env["QUANTUMENGINE_COMMIT"] = qe_commit()
    for r in 1:ROUNDS, a in circshift(arms, r - 1)
        (c, w, b) = a
        cmd = `$(julia_cmd(BENCH_DIR, w; check_bounds = b)) $(@__FILE__) child --case $c --nworkers $w --reps $reps --density $mode`
        l = only(json_lines(setenv(cmd, env)))
        push!(lines[a], l)
        println(stderr, "round $r: $c nworkers=$w check-bounds=$b ", l["min_ns"] / 1.0e6, " ms")
    end
    rows = map(arms) do a
        ls = lines[a]
        mins = sort!([l["min_ns"]::Int for l in ls])
        median = pooled_median(ls)
        first_line = first(ls)
        (
            case = a[1], nworkers = a[2], check_bounds = a[3], min_ns = first(mins),
            median_ns = median, rounds = ROUNDS, reps_per_round = parse(Int, reps),
            nao = first_line["nao"], geometry = first_line["geometry"], density = first_line["density"],
            nelec_check = first_line["nelec_check"],
            check_j = first_line["check_j"], check_k = first_line["check_k"],
            julia_threads = first_line["meta"]["julia_threads"], blas_threads = first_line["meta"]["blas_threads"],
            blas = first_line["meta"]["blas"],
        )
    end
    for row in rows
        println(json_line(row))
    end
    meta = first(lines[first(arms)])["meta"]
    path = write_results(
        name, (
            julia = meta["julia"], cpu = meta["cpu"], commit = meta["commit"], basis = "6-31g",
            statistic = "median_ns: median of the per-call times pooled over rounds (Chairmarks); min_ns: the fastest call", rows,
        )
    )
    return println(stderr, "wrote ", path)
end

function main(args)
    isempty(args) && throw(ArgumentError("bench: jk_bench.jl takes drive or child"))
    mode = args[1]
    mode == "child" && return child(args)
    mode == "drive" && return drive(args)
    throw(ArgumentError("bench: unknown mode $mode"))
end

main(ARGS)
