# Superposition-of-atomic-densities starts and the stability analysis on a survey case.
#
#     julia --project=bench bench/survey/open_shell_sad.jl <case> <variant> [<variant> ...]
#
# Variants: `neutral` (neutral atoms, spin 1 on Cu), `ion` (charge +2 and spin 1 on the metal, neutral ligand
# atoms: the configuration table holds no anions), `ion_smear_<w>` (`ion` with Fermi-Dirac smearing of width w), `ion_loose` (`ion` converged to 1e-4 in the commutator and density, then analyzed for stability), `ion_shift` (`ion` with level_shift 0.3), `ion_until_<x>` (`ion_shift` with `level_shift_until = x`), `ion_check`
# (`ion`, then the stability analysis of the result), `ion_follow` (`ion` with `stability = :follow`),
# `ion_packed` (`ion` on the in-core integral store, each iteration logged) and `ion_newton_<x>` (`ion_packed` with
# `newton_below = x`, then the stability analysis).
# The convergence threshold is 1e-8, the commutator floor of the 112-AO cases. Prints one TOML table per run.
using QuantumEngine
using QuantumEngine: SCF, Basis, Integrals, Input
using QuantumEngine.SCF: SCFOptions, run_scf, UnrestrictedReference, RestrictedReference, HartreeFock, DirectJK,
    PackedJK, SADGuess, spin_contamination, stability
using QuantumEngine.IO: Logger, Normal, Silent
using QuantumEngine.Errors: SCFNotConverged
using Printf

const INPUTS = joinpath(@__DIR__, "inputs")

function shell_population(P, S, bs, a, l)
    n = 0.0
    for sh in bs.shells
        (sh.atom == a && sh.l == l) || continue
        for i in Basis.ao_range(sh)
            n += sum(P[i, j] * S[i, j] for j in axes(P, 2))
        end
    end
    return n
end

function run_variant(name, variant)
    variant in ("neutral", "ion", "ion_loose", "ion_check", "ion_follow", "ion_shift", "ion_packed") || startswith(variant, "ion_until_") ||
        startswith(variant, "ion_newton_") ||
        startswith(variant, "ion_smear_") || error("open_shell_sad: unknown variant '$variant'")
    inp = Input.parse_inp(read(joinpath(INPUTS, name * ".inp"), String); source = name * ".inp").input
    mol = Input.molecule(inp)
    bs = Basis.build_basis(mol, inp.basis)
    S = Integrals.overlap(bs)
    restricted = inp.method.reference === Input.Restricted
    ref = restricted ? RestrictedReference() : UnrestrictedReference()
    metals = [i for (i, at) in enumerate(mol.atoms) if at.symbol in ("Cu", "Zn")]
    charges = [at.symbol == "Cu" ? 2 : at.symbol == "Zn" ? 2 : 0 for at in mol.atoms]
    spins = [at.symbol == "Cu" ? 1 : 0 for at in mol.atoms]
    guess = variant == "neutral" ? SADGuess(; spins) : SADGuess(; charges, spins)
    extra = variant == "ion_shift" ? (; level_shift = 0.3) :
        startswith(variant, "ion_until_") ? (; level_shift = 0.3, level_shift_until = parse(Float64, variant[11:end])) :
        startswith(variant, "ion_smear_") ? (; smearing = :fermi_dirac, smearing_width = parse(Float64, variant[11:end])) : (;)
    follow = variant == "ion_follow"
    tols = variant == "ion_loose" ? (; commutator_tol = 1.0e-4, density_tol = 1.0e-4) : (;)
    newton = startswith(variant, "ion_newton_") ? (; newton_below = parse(Float64, variant[12:end])) : (;)
    # `ion_packed` and `ion_newton_<x>` run on the in-core integral store and log every iteration.
    packed = variant == "ion_packed" || startswith(variant, "ion_newton_")
    logger = packed ? Logger(stdout, devnull; verbosity = Normal) : Logger(devnull, devnull; verbosity = Silent)
    method = HartreeFock(packed ? PackedJK() : DirectJK())
    options = SCFOptions{Float64}(; energy_tol = 1.0e-8, max_iterations = 200, tols..., extra..., newton...)
    t0 = time()
    println("[[run]]")
    @printf("case = %s\nvariant = %s\nnao = %d\n", name, variant, bs.nao)
    try
        res = run_scf(ref, mol, bs, method; options, guess, S, logger, stability = follow ? :follow : :none)
        @printf("converged = true\niterations = %d\nenergy = %.10f\n", res.iterations, res.energy)
        restricted || @printf("s2_excess = %.6f\n", spin_contamination(res, S))
        P = sum(res.density)
        for a in metals
            @printf("d_population_atom%d = %.4f\n", a, shell_population(P, S, bs, a, 2))
        end
        if variant in ("ion_check", "ion_loose") || follow || startswith(variant, "ion_newton_")
            rep = stability(res, mol, bs, method)
            @printf("stable = %s\nlowest_eigenvalue = %.6e\nproducts = %d\n", rep.stable, minimum(rep.eigenvalues), rep.products)
        end
    catch e
        e isa SCFNotConverged || rethrow()
        @printf("converged = false\nmessage = %s\n", replace(repr(sprint(showerror, e)), "\\\$" => "\$"))
    end
    @printf("wall_seconds = %.1f\n\n", time() - t0)
    return flush(stdout)
end

for v in ARGS[2:end]
    run_variant(ARGS[1], v)
end
