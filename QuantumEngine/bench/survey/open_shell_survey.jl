# Survey of the Zn and Cu target class: one SCF per (starting guess, stabilizer option) on a case of
# `bench/survey/inputs/`. Prints one TOML table per run.
#
#     julia --project=bench bench/survey/open_shell_survey.jl <case> [<case> ...]
#
# A case is the name of an input file (oracle input format) in `bench/survey/inputs/`; its basis,
# charge, multiplicity, method (`rhf` runs the restricted reference, anything else the unrestricted
# one) and `scf_convergence` (the energy threshold) are the file's. Every run takes at most 200
# iterations, `SCFOptions` otherwise at their defaults except where the option column says so.
using QuantumEngine
using QuantumEngine: SCF, Basis, Integrals, Input
using QuantumEngine.SCF: SCFOptions, run_scf, RestrictedReference, UnrestrictedReference, HartreeFock, DirectJK,
    DefaultGuess, GWHGuess, CoreGuess, spin_contamination
using QuantumEngine.Errors: SCFNotConverged
using Printf

const INPUTS = joinpath(@__DIR__, "inputs")
const GUESSES = (("default", DefaultGuess()), ("gwh", GWHGuess()), ("core", CoreGuess()))
# `SURVEY_GUESS` (a comma-separated list of guess names) restricts the guesses, to split a case over processes.
const WANTED = split(get(ENV, "SURVEY_GUESS", "default,gwh,core"), ",")
all(in.(WANTED, Ref(first.(GUESSES)))) || error("open_shell_survey: SURVEY_GUESS names an unknown guess: $(join(WANTED, ','))")
const OPTIONS = (("default", (;)), ("level_shift_0.3", (; level_shift = 0.3)), ("damping_0.5", (; damping = 0.5)))

# Gross Mulliken population of the shells of angular momentum `l` on atom `a`.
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

function survey(name)
    inp = Input.parse_inp(read(joinpath(INPUTS, name * ".inp"), String); source = name * ".inp").input
    mol = Input.molecule(inp)
    bs = Basis.build_basis(mol, inp.basis)
    S = Integrals.overlap(bs)
    restricted = inp.method.reference === Input.Restricted
    ref = restricted ? RestrictedReference() : UnrestrictedReference()
    metals = [i for (i, at) in enumerate(mol.atoms) if at.symbol in ("Cu", "Zn")]
    for (gname, guess) in GUESSES, (oname, extra) in OPTIONS
        gname in WANTED || continue
        t0 = time()
        converged = true
        res = nothing
        msg = ""
        etol = inp.scf_convergence
        for attempt in 1:2
            options = SCFOptions{Float64}(; energy_tol = etol, max_iterations = 200, extra...)
            try
                res = run_scf(ref, mol, bs, HartreeFock(DirectJK()); options, guess, S)
            catch e
                if attempt == 1 && e isa ArgumentError && occursin("resolvable floor", e.msg)
                    # The requested threshold is below the commutator floor of this system: rerun at 1e-8.
                    etol = 1.0e-8
                    continue
                end
                e isa SCFNotConverged || rethrow()
                converged = false
                msg = sprint(showerror, e)
            end
            break
        end
        wall = time() - t0
        println("[[run]]")
        @printf("case = %s\nguess = %s\noption = %s\nconverged = %s\nenergy_tol = %.0e\nwall_seconds = %.1f\nnao = %d\n", name, gname, oname, converged, etol, wall, bs.nao)
        if converged
            P = sum(res.density)
            @printf("iterations = %d\nenergy = %.10f\n", res.iterations, res.energy)
            restricted || @printf("s2_excess = %.6f\n", spin_contamination(res, S))
            for a in metals
                @printf("d_population_atom%d = %.4f\n", a, shell_population(P, S, bs, a, 2))
            end
        else
            println("message = ", replace(repr(msg), "\\\$" => "\$"))
        end
        println()
        flush(stdout)
    end
    return nothing
end

foreach(survey, ARGS)
