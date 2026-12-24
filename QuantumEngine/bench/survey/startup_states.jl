# Restricted runs from the GWH guess with and without the start-up iterations of the mixing schedule, and from superposed atomic
# densities without them, over random geometries of small closed-shell molecules: failures, iterations and the state reached.
#
#     julia -t 1 --project=QuantumEngine/bench QuantumEngine/bench/survey/startup_states.jl [COUNT]
#
# COUNT random geometries (400) per set and method, 6-31G, `energy_tol = 1e-8`, at most 50 iterations. In the set "near" every
# coordinate is moved by up to 0.4 bohr; in the set "stretched" the molecule is also scaled by 1 to 2. An energy counts as different
# above 1e-6 Ha. PBE takes the grid of level 0 and a tenth of the geometries.
using QuantumEngine
using Random: Xoshiro
using QuantumEngine: SCF
using QuantumEngine.System: Atom, Molecule
using QuantumEngine.DFT: grid_level_spec, resolve_functional
using QuantumEngine.SCF: SCFOptions, run_scf, HartreeFock, KohnSham, PackedJK, RestrictedReference, GWHGuess, SADGuess, GuessKind, SAD_GUESS
using QuantumEngine.Errors: SCFNotConverged

const COUNT = isempty(ARGS) ? 400 : parse(Int, ARGS[1])
const STARTUP = Ref(false)
@eval SCF _takes_startup(::RestrictedReference, k::GuessKind) = k !== SAD_GUESS && $STARTUP[]

const MOLECULES = (
    (["O", "H", "H"], [[0.0, 0, 0], [0.0, 1.43, 1.11], [0.0, -1.43, 1.11]]), (["N", "N"], [[0.0, 0, 0], [0.0, 0, 2.07]]),
    (["C", "O"], [[0.0, 0, 0], [0.0, 0, 2.13]]), (["Li", "H"], [[0.0, 0, 0], [0.0, 0, 3.02]]), (["Li", "F"], [[0.0, 0, 0], [0.0, 0, 2.96]]),
    (["C", "O", "H", "H"], [[0.0, 0, 0], [0.0, 0, 2.28], [0.0, 1.77, -1.1], [0.0, -1.77, -1.1]]), (["Mg", "O"], [[0.0, 0, 0], [0.0, 0, 3.3]]),
    (["Na", "Cl"], [[0.0, 0, 0], [0.0, 0, 4.46]]), (["O", "O", "O"], [[0.0, 0, 0], [0.0, 2.04, 1.27], [0.0, -2.04, 1.27]]),
    (["C", "C", "H", "H", "H", "H"], [[0.0, 0, 1.26], [0.0, 0, -1.26], [0.0, 1.75, 2.33], [0.0, -1.75, 2.33], [0.0, 1.75, -2.33], [0.0, -1.75, -2.33]]),
    (["H", "C", "N"], [[0.0, 0, -2.01], [0.0, 0, 0], [0.0, 0, 2.18]]), (["S", "O", "O"], [[0.0, 0, 0], [0.0, 2.33, 1.36], [0.0, -2.33, 1.36]]),
)

function run(mol, bs, method, guess, startup)
    STARTUP[] = startup
    try
        r = run_scf(RestrictedReference(), mol, bs, method; guess, options = SCFOptions(; energy_tol = 1.0e-8))
        return r.energy, r.iterations
    catch e
        e isa SCFNotConverged || rethrow()
        return nothing, 50
    end
end

for (set, stretch) in (("near", 0.0), ("stretched", 1.0)), name in ("hf", "pbe")
    rng = Xoshiro(20261224)
    n = name == "hf" ? COUNT : COUNT ÷ 10
    method = name == "hf" ? HartreeFock(PackedJK()) : KohnSham(resolve_functional(Val(:pbe), Float64), PackedJK(); grid = grid_level_spec(0))
    rows = map(1:n) do _
        names, x = rand(rng, MOLECULES)
        f = 1 + stretch * rand(rng)
        mol = Molecule([Atom(a, f .* p .+ 0.4 .* (2 .* rand(rng, 3) .- 1)) for (a, p) in zip(names, x)])
        bs = build_basis(mol, "6-31g")
        return run(mol, bs, method, GWHGuess(), true), run(mol, bs, method, GWHGuess(), false), run(mol, bs, method, SADGuess(), false)
    end
    base = first.(rows)
    for (k, label) in ((2, "GWH without start-up"), (3, "SAD without start-up"))
        new = getindex.(rows, k)
        both = [i for i in 1:n if !isnothing(base[i][1]) && !isnothing(new[i][1])]
        Δ = [new[i][1] - base[i][1] for i in both]
        println(
            "ROW $set $name $n geometries, $label against GWH with it: not converged ", count(r -> isnothing(r[1]), new), " against ", count(r -> isnothing(r[1]), base),
            "; of ", length(both), " converged in both, lower ", count(<(-1.0e-6), Δ), ", higher ", count(>(1.0e-6), Δ), "; mean iterations ",
            round(sum(i -> new[i][2], both) / length(both); digits = 1), " against ", round(sum(i -> base[i][2], both) / length(both); digits = 1),
            "; more iterations in ", count(i -> new[i][2] > base[i][2], both),
        )
        flush(stdout)
    end
end
