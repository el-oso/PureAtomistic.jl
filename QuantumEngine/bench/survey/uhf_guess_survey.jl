# UHF/6-31G on small open-shell molecules from the core, GWH and SAD guesses: energy, iterations and
# the two lowest UHF stability eigenvalues of each converged state (docs/src/scf.md, "Unrestricted
# runs").
#
#     julia --project=bench bench/survey/uhf_guess_survey.jl
using QuantumEngine, Printf
using QuantumEngine.System: Atom, Molecule
using QuantumEngine.Units: ANGSTROM_TO_BOHR
using QuantumEngine.SCF: SCFState, SCFOptions, resume_scf, HartreeFock, UnrestrictedReference, DirectJK,
    stability, SADGuess, GWHGuess, CoreGuess
using QuantumEngine.Errors: SCFNotConverged

const A = ANGSTROM_TO_BOHR
mols = [
    ("OH", Molecule([Atom("O", [0.0, 0.0, 0.0]), Atom("H", [0.0, 0.0, 0.9697A])]; multiplicity = 2)),
    ("O2", Molecule([Atom("O", [0.0, 0.0, 0.0]), Atom("O", [0.0, 0.0, 1.208A])]; multiplicity = 3)),
    ("NH2", Molecule([Atom("N", [0.0, 0.0, 0.0]), Atom("H", [0.0, 0.806A, 0.6A]), Atom("H", [0.0, -0.806A, 0.6A])]; multiplicity = 2)),
    ("CH3", Molecule([Atom("C", [0.0, 0.0, 0.0]), Atom("H", [1.08A, 0.0, 0.0]), Atom("H", [-0.54A, 0.935A, 0.0]), Atom("H", [-0.54A, -0.935A, 0.0])]; multiplicity = 2)),
    ("CN", Molecule([Atom("C", [0.0, 0.0, 0.0]), Atom("N", [0.0, 0.0, 1.172A])]; multiplicity = 2)),
    ("H2O+", Molecule([Atom("O", [0.0, 0.0, 0.0]), Atom("H", [0.0, 0.78A, 0.59A]), Atom("H", [0.0, -0.78A, 0.59A])]; charge = 1, multiplicity = 2)),
    ("NO", Molecule([Atom("N", [0.0, 0.0, 0.0]), Atom("O", [0.0, 0.0, 1.151A])]; multiplicity = 2)),
    ("CH2", Molecule([Atom("C", [0.0, 0.0, 0.0]), Atom("H", [0.0, 0.995A, 0.425A]), Atom("H", [0.0, -0.995A, 0.425A])]; multiplicity = 3)),
    ("HF+", Molecule([Atom("F", [0.0, 0.0, 0.0]), Atom("H", [0.0, 0.0, 1.0A])]; charge = 1, multiplicity = 2)),
    ("H3", Molecule([Atom("H", [0.0, 0.0, z]) for z in (0.0, 1.4, 5.4)]; multiplicity = 2)),
]
opts = SCFOptions(; max_iterations = 400, energy_tol = 1.0e-10, commutator_tol = 1.0e-8, density_tol = 1.0e-10)
for (name, mol) in mols
    bs = build_basis(mol, "6-31g")
    for (gname, guess) in (("core", CoreGuess()), ("gwh", GWHGuess()), ("sad", SADGuess()))
        st = SCFState(UnrestrictedReference(), mol, bs, HartreeFock(DirectJK()); options = opts, guess)
        r = try
            resume_scf(st)
        catch e
            e isa SCFNotConverged || rethrow()
            nothing
        finally
            close(st)
        end
        if isnothing(r)
            @printf("%-5s %-4s not converged in 400\n", name, gname)
        else
            rep = stability(r, mol, bs, HartreeFock(DirectJK()); nroots = 2)
            @printf("%-5s %-4s E=%.10f iters=%4d stab=%s\n", name, gname, r.energy, r.iterations, string(round.(rep.eigenvalues; sigdigits = 4)))
        end
        flush(stdout)
    end
end
