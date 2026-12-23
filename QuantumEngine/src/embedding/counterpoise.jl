# The interaction energy of a complex of fragments and its counterpoise correction.

"""
    Fragment(atoms::Vector{Int}, charge::Int, multiplicity::Int)

A fragment of a complex: the 1-based indices of its `atoms`, its total `charge` and its spin `multiplicity`.
"""
struct Fragment
    atoms::Vector{Int}
    charge::Int
    multiplicity::Int
end

"""
    CounterpoiseResult{T}

The energies of [`counterpoise`](@ref), in Ha: the energy `complex` of the whole system, the energy of each fragment in the
basis set of the whole system (`ghosted`) and in its own (`isolated`), the interaction energy without a correction
(`raw`) and with it (`corrected`), and the `correction`, `corrected − raw`.
"""
struct CounterpoiseResult{T <: AbstractFloat}
    complex::T
    ghosted::Vector{T}
    isolated::Vector{T}
    raw::T
    correction::T
    corrected::T
end

"""
    counterpoise(inp::InputFile, fragments::AbstractVector{Fragment}; logger = <silent>, nworkers = 1,
                 memory_limit_bytes = 512_000_000) -> CounterpoiseResult
    counterpoise(inp::InputFile, atoms::AbstractVector{<:AbstractVector{<:Integer}}; kw...) -> CounterpoiseResult

The interaction energy of the `fragments` of the molecule of `inp`, with the counterpoise correction of its basis-set
superposition error, by the method, basis set and settings of `inp` ([`scf_from_input`](@ref
QuantumEngine.SCF.scf_from_input), the correlation energy of a correlated method and the dispersion of the input included). With `E_X(Y)` the energy of the system
`X` in the basis set of `Y`, `AB` the whole system and `i` its fragments,

- `raw = E_AB(AB) − Σ_i E_i(i)`,
- `corrected = E_AB(AB) − Σ_i E_i(AB)`,
- `correction = Σ_i [E_i(i) − E_i(AB)]`, which is not negative for Hartree–Fock with exact integrals and no Hubbard U

(C. D. Sherrill, "Counterpoise Correction and Basis Set Superposition Error" (2018), eqs. (1) and (3); its eq. (2) has the
opposite sign). `E_i(AB)` has the atoms of the other fragments as ghosts. The fragments keep their geometry in the
complex: the energy to deform the free fragments to it is not included. For more than two fragments each one takes the basis set of
the whole system. In a solvent every run has the cavity of its own atoms, without the ghosts, so the energies hold the change of the solvation
energy too.

Every run holds the external point charges of `inp`, and with them the constant repulsion `V_qq` of the charges among
themselves, so the sums over `n` fragments hold `V_qq` `n − 1` times too often; `raw` and `corrected` do not.

`atoms` gives neutral singlets, which only a neutral singlet consists of without a further statement. Each atom belongs to one fragment.
`inp` is not changed. An `ArgumentError` is thrown before any run for fewer than two fragments, an empty one, an atom
that is missing, given twice or out of range, charges that do not sum to that of `inp`, a charge and multiplicity that do not fit
the electrons of a fragment, multiplicities whose spins cannot couple to that of `inp`, `load_checkpoint`, and plain `atoms` of a
system that is not a neutral singlet; and `NotImplemented` for an input with an ONIOM block. What the method refuses for a fragment is
thrown by the run of the isolated fragment, which comes first: a correlated method, for one, needs an occupied orbital
outside the frozen core, which Li⁺ and Na⁺ do not have.
"""
function counterpoise(
        inp::InputFile, fragments::AbstractVector{Fragment}; logger::Logger = Logger(devnull, devnull; verbosity = Silent),
        nworkers::Integer = 1, memory_limit_bytes::Integer = 512_000_000,
    )
    _check_fragments(inp, fragments)
    energy(run::InputFile) = _run_energy(run, logger, Int(nworkers), Int(memory_limit_bytes))
    # The cheapest runs come first: a fragment the method refuses ends the calculation before the long ones.
    ghosted, isolated = Float64[], Float64[]
    for (k, f) in enumerate(fragments)
        log_print(logger, Normal, @msg("embedding: counterpoise, fragment $(k) in its own basis set"))
        push!(isolated, energy(_isolated_input(inp, f)))
    end
    for (k, f) in enumerate(fragments)
        log_print(logger, Normal, @msg("embedding: counterpoise, fragment $(k) in the basis set of the whole system"))
        push!(ghosted, energy(_ghosted_input(inp, f)))
    end
    log_print(logger, Normal, "embedding: counterpoise, the whole system")
    complex = energy(inp)
    # The repulsion of the charges among themselves, which every run holds.
    V_qq = nuclear_repulsion(Molecule(Atom{Float64}[]; point_charges = inp.point_charges))
    extra = (length(fragments) - 1) * V_qq
    return CounterpoiseResult{Float64}(
        complex, ghosted, isolated, complex - sum(isolated) + extra, sum(isolated) - sum(ghosted), complex - sum(ghosted) + extra,
    )
end

counterpoise(inp::InputFile, atoms::AbstractVector{<:AbstractVector{<:Integer}}; kw...) = counterpoise(inp, _neutral_fragments(inp, atoms); kw...)

function _neutral_fragments(inp::InputFile, atoms::AbstractVector)
    iszero(inp.charge) && inp.multiplicity == 1 || throw(
        ArgumentError(@msg("embedding: a system of charge $(inp.charge) and multiplicity $(inp.multiplicity) needs the charge and multiplicity of each fragment"))
    )
    return [Fragment(Vector{Int}(a), 0, 1) for a in atoms]
end

# The energy of the run `inp`, with its correlation energy.
function _run_energy(inp::InputFile, logger::Logger, nworkers::Int, memory_limit_bytes::Int)
    mol = Input.molecule(inp)
    return scf_from_input(_ignore, inp, mol, build_basis(mol, inp.basis), logger; nworkers, memory_limit_bytes).energy
end

# One callback for all runs, so that `scf_from_input` is compiled once.
_ignore(result) = nothing

# The run of the fragment `f` with the other atoms as ghosts. An atom that is a ghost already stays as it is: a second
# `@` names no element.
function _ghosted_input(inp::InputFile, f::Fragment)
    return Input.modified(inp) do d
        d.atoms = [k in f.atoms || a.ghost ? a : Atom(a.symbol * "@", a.position) for (k, a) in enumerate(inp.atoms)]
        d.guess_charges = [k in f.atoms ? q : 0 for (k, q) in enumerate(inp.guess_charges)]
        d.guess_spins = [k in f.atoms ? s : 0 for (k, s) in enumerate(inp.guess_spins)]
        d.charge = f.charge
        d.multiplicity = f.multiplicity
        return nothing
    end
end

# The run of the fragment `f` alone.
function _isolated_input(inp::InputFile, f::Fragment)
    return Input.modified(inp) do d
        d.atoms = inp.atoms[f.atoms]
        isempty(inp.guess_charges) || (d.guess_charges = inp.guess_charges[f.atoms])
        isempty(inp.guess_spins) || (d.guess_spins = inp.guess_spins[f.atoms])
        d.charge = f.charge
        d.multiplicity = f.multiplicity
        return nothing
    end
end

# Throws what the run `inp` would throw before its first iteration for a method, a reference or a basis set it cannot have; `what`
# names the run. The parser compares the reference with the multiplicity of the whole system only, and of the `method` line only.
function _check_run(inp::InputFile, what::String)
    _check_input_built(inp)
    _check_no_export(inp)
    inp.method.reference === Input.Restricted && inp.multiplicity != 1 &&
        throw(ArgumentError(@msg("embedding: $(what) has multiplicity $(inp.multiplicity), and its method asks for a restricted reference")))
    mol = Input.molecule(inp)
    build_basis(mol, inp.basis)
    isnothing(inp.aux_basis) || build_basis(mol, inp.aux_basis)
    _is_correlated(inp) && frozen_core(mol)
    return nothing
end

function _check_fragments(inp::InputFile, fragments::AbstractVector{Fragment})
    n = length(inp.atoms)
    isnothing(inp.oniom) || throw(NotImplemented("14-embedding §ONIOM", "the counterpoise correction of an ONIOM energy is requested"))
    inp.load_checkpoint && throw(ArgumentError("embedding: a counterpoise run takes no checkpoint: its runs have different atoms and basis sets"))
    length(fragments) >= 2 || throw(ArgumentError(@msg("embedding: counterpoise needs at least 2 fragments, got $(length(fragments))")))
    owner = zeros(Int, n)
    charge = 0
    unpaired, most = 0, 0
    for (k, f) in enumerate(fragments)
        isempty(f.atoms) && throw(ArgumentError(@msg("embedding: fragment $(k) has no atoms")))
        for a in f.atoms
            1 <= a <= n || throw(ArgumentError(@msg("embedding: fragment $(k) names atom $(a) (counted from 1), the system has $(n) atoms")))
            iszero(owner[a]) || throw(ArgumentError(@msg("embedding: atom $(a) (counted from 1) is in fragments $(owner[a]) and $(k)")))
            owner[a] = k
        end
        charge += f.charge
        unpaired += f.multiplicity - 1
        most = max(most, f.multiplicity - 1)
        _check_electrons(@msg("fragment $(k)"), sum(a -> inp.atoms[a].Z, f.atoms) - f.charge, f.multiplicity)
    end
    missing_atom = findfirst(iszero, owner)
    isnothing(missing_atom) || throw(ArgumentError(@msg("embedding: atom $(missing_atom) (counted from 1) is in no fragment")))
    charge == inp.charge ||
        throw(ArgumentError(@msg("embedding: the charges of the fragments sum to $(charge), the system has charge $(inp.charge)")))
    # The spins S_i = u_i/2 of the fragments couple to every S from 2 max S_i − Σ S_i, or 0, to Σ S_i.
    max(0, 2 * most - unpaired) <= inp.multiplicity - 1 <= unpaired ||
        throw(ArgumentError(@msg("embedding: the multiplicities of the fragments cannot couple to the multiplicity $(inp.multiplicity) of the system")))
    _check_run(inp, "the whole system")
    for (k, f) in enumerate(fragments)
        _check_run(_isolated_input(inp, f), @msg("fragment $(k)"))
    end
    return nothing
end

# Throws when `n` electrons cannot have the multiplicity `m`; `what` names the system.
function _check_electrons(what::String, n::Int, m::Int)
    unpaired = m - 1
    n >= 1 && 0 <= unpaired <= n && iseven(n - unpaired) ||
        throw(ArgumentError(@msg("embedding: $(what) has $(n) electrons, which cannot have multiplicity $(m)")))
    return nothing
end
