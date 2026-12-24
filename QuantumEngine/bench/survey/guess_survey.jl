# One SCF per case, method and arm (a starting guess with or without a convergence aid): the energy, the iterations and, with
# `trace`, for every iteration the energy, the commutator norm, the gap of the orbital energies and the Mulliken charges of the
# input density.
#
#     julia -t 4 --project=QuantumEngine/bench QuantumEngine/bench/survey/guess_survey.jl CASES METHODS ARMS [MAX_ITERATIONS] [trace]
#
# The three lists are separated by commas. A case is a name of `survey_molecule` or an alkane `C<n>H<2n+2>`, with
# `_cation` for the doublet of charge 1; a method is hf or pbe; an arm is a guess (gwh, core, sad, default) or one with options, such as `gwh+damping=0.5`. `sad+restart` runs the atomic densities
# with the mixing schedule of a restart. The run uses 4 workers and one BLAS thread (or `SURVEY_BLAS`), 6-31G (def2-SVP for the chlorides), the grid
# of level 1, `energy_tol = 1e-8`, and fitted J and K above 130 functions. `it(1e-6)` is the iteration at which the thresholds of
# the default options hold for the first time.
include(joinpath(@__DIR__, "..", "common.jl"))

using Printf
using LinearAlgebra: BLAS
using QuantumEngine.System: Atom, Molecule
using QuantumEngine.Units: ANGSTROM_TO_BOHR
using QuantumEngine.SCF: SCF, SCFState, SCFOptions, resume_scf, HartreeFock, KohnSham, PackedJK, RIJ, RIJK, RestrictedReference, UnrestrictedReference,
    GWHGuess, CoreGuess, SADGuess, scf_step!
using QuantumEngine.DFT: grid_level_spec, resolve_functional
using QuantumEngine.Input: parse_inp, molecule
using QuantumEngine.Errors: SCFNotConverged, NumericalError
using QuantumEngine.Basis: ao_range

const Å = ANGSTROM_TO_BOHR
chloride(name) = molecule(parse_inp(read(joinpath(@__DIR__, "inputs", name * ".inp"), String); source = name * ".inp").input)

function survey_molecule(case)
    u = UnrestrictedReference()
    case == "oh" && return Molecule([Atom("O", [0.0, 0.0, 0.0]), Atom("H", [0.0, 0.0, 0.9697Å])]; multiplicity = 2), u
    case == "o2" && return Molecule([Atom("O", [0.0, 0.0, 0.0]), Atom("O", [0.0, 0.0, 1.208Å])]; multiplicity = 3), u
    case == "nh2" && return Molecule([Atom("N", [0.0, 0.0, 0.0]), Atom("H", [0.0, 0.806Å, 0.6Å]), Atom("H", [0.0, -0.806Å, 0.6Å])]; multiplicity = 2), u
    case == "cucl4" && return chloride(case), u
    case == "zncl4" && return chloride(case), RestrictedReference()
    if endswith(case, "_cation")
        return Molecule(first(survey_molecule(chopsuffix(case, "_cation"))).atoms; charge = 1, multiplicity = 2), u
    end
    m = match(r"^C(\d+)H\d+$", case)
    return isnothing(m) ? case_molecule(case) : alkane(parse(Int, m[1])), RestrictedReference()
end

const GUESSES = Dict("gwh" => GWHGuess(), "core" => CoreGuess(), "sad" => SADGuess(), "default" => SCF.DefaultGuess())
option_value(v) = v == "none" ? :none : v == "true" ? true : parse(Float64, v)
function parse_arm(arm)
    guess, rest... = split(arm, '+')
    pairs = [Symbol(first(kv)) => option_value(last(kv)) for kv in split.(filter(!=("restart"), rest), '=')]
    return GUESSES[guess], "restart" in rest, (; pairs...)
end

function charges(st, mol, bs)
    q = [Float64(a.Z) for a in mol.atoms]
    for P in st.P, s in bs.shells, i in ao_range(s)
        q[s.atom] -= sum(P[j, i] * st.S[j, i] for j in axes(P, 1))
    end
    return q
end

function gap(st)
    return minimum(eachindex(st.ε)) do σ
        n = st.reference isa RestrictedReference ? st.nelec[σ] ÷ 2 : st.nelec[σ]
        n < length(st.ε[σ]) ? st.ε[σ][n + 1] - st.ε[σ][n] : Inf
    end
end

# The first iteration of a run would withdraw a restart whose commutator norm is not below `SCF.RESTART_MAX_ERROR`; no other arm is one.
@eval SCF _judge_restart!(st::SCFState{T}, err::T) where {T} = nothing

below(r, e, c, d) = r.iter >= 2 && abs(r.dE) < e && r.commutator < c && r.dP < d

function trace_scf(st, mol, bs, maxit)
    for _ in 1:maxit
        q, g = charges(st, mol, bs), gap(st)
        r = scf_step!(st)
        push!(st.history, r)
        @printf(
            "   %3d E=%16.8f comm=%.2e dP=%.2e %s gap=%7.4f q=[%.2f,%.2f] sum|q|=%.2f damping=%.2f shift=%.2f\n",
            r.iter, r.energy, r.commutator, r.dP, r.diis_used ? "D" : "-", g, extrema(q)..., sum(abs, q), st.stabilizer.damping, st.stabilizer.shift,
        )
        flush(stdout)
        below(r, 1.0e-8, 1.0e-6, 1.0e-7) && return "converged"
    end
    return "NOT CONVERGED"
end

function survey(case, method, arm, maxit, trace)
    mol, ref = survey_molecule(case)
    bs = build_basis(mol, case in ("cucl4", "zncl4") ? "def2-svp" : "6-31g")
    guess, restart, extra = parse_arm(arm)
    fitted = bs.nao > 130
    aux = fitted ? build_basis(mol, "def2-universal-jkfit") : nothing
    m = method == "hf" ? HartreeFock(fitted ? RIJK(aux) : PackedJK()) :
        KohnSham(resolve_functional(Val(Symbol(method)), Float64), fitted ? RIJ(aux) : PackedJK(); grid = grid_level_spec(1))
    options = SCFOptions(; energy_tol = 1.0e-8, max_iterations = maxit, memory_limit_bytes = 8 * 10^9, nworkers = 4, extra...)
    t = time()
    st = SCFState(ref, mol, bs, m; options, guess)
    t_start = time() - t
    # `restart` leaves out the start-up iterations of the mixing schedule.
    restart && (st.restart = true)
    outcome = "converged"
    try
        trace ? (outcome = trace_scf(st, mol, bs, maxit)) : resume_scf(st)
    catch e
        e isa Union{SCFNotConverged, NumericalError} || rethrow()
        outcome = e isa NumericalError ? "NUMERICAL ERROR" : "NOT CONVERGED"
    finally
        close(st)
    end
    h = st.history
    loose = findfirst(r -> below(r, 1.0e-6, 1.0e-5, 1.0e-5), h)
    E = [r.energy for r in h]
    @printf(
        "ROW %-13s %-4s %-24s nao=%3d %-14s it=%3d it(1e-6)=%-7s E=%.9f comm=%.1e E1=%.4f comm1=%.2e Emin=%.4f Emax=%.4f restart=%s state=%.2fs total=%.1fs\n",
        case, method, arm, bs.nao, outcome, length(h), string(loose), last(E), last(h).commutator, first(E), first(h).commutator, extrema(E)..., st.restart, t_start, time() - t,
    )
    return flush(stdout)
end

BLAS.set_num_threads(parse(Int, get(ENV, "SURVEY_BLAS", "1")))
const LISTS = split.(ARGS[1:3], ',')
for case in LISTS[1], method in LISTS[2], arm in LISTS[3]
    survey(String(case), String(method), String(arm), length(ARGS) > 3 ? parse(Int, ARGS[4]) : 100, "trace" in ARGS)
end
