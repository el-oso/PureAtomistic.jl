# The two-layer ONIOM energy and gradient over three evaluators, with hydrogen link atoms.

"""
    LinkAtom{T}(host, model, real, g)

The hydrogen that closes a bond cut between the atom `model` of the model system and the atom `real` outside it, both
indices of the whole molecule. `host` is the position of `model` in the list of model atoms, and `g` the ratio of the
link's distance from the model atom to that of the atom it replaces.
"""
struct LinkAtom{T <: AbstractFloat}
    host::Int
    model::Int
    real::Int
    g::T
end

"""
    ONIOMPartition{T}
    ONIOMPartition(mol::Molecule{T}, model_atoms; charge = mol.charge, multiplicity = mol.multiplicity, logger = <silent>)

The model system of a two-layer ONIOM calculation on `mol`: the atoms `model_atoms` (1-based indices, in any order), the `charge`
and `multiplicity` of the model system, and its `links`.

A bond is cut when a model atom and an atom outside, neither a ghost, are closer than 1.2 times the sum of their covalent radii
(Cordero et al., [`covalent_radius`](@ref QuantumEngine.Units.covalent_radius)) in `mol`. Each cut bond gives one [`LinkAtom`](@ref),
with `g = (r_M + r_H)/(r_M + r_R)`, `r_M` and `r_R` the radii of its two atoms and `r_H` that of hydrogen. The links and
their `g` are found once and hold for every later geometry, so that the energy is a continuous function of the
positions. Two cut bonds on one model atom are logged as a warning: L. W. Chung et al., Chem. Rev. 115, 5678 (2015),
section 2.1.5, advise against them. The rule reads distances and no bond orders.

Throws an `ArgumentError` for an empty model, an index out of range or given twice, and a model system whose
electrons, those of the links included, do not fit its charge and multiplicity.
"""
struct ONIOMPartition{T <: AbstractFloat}
    symbols::Vector{String}
    model::Vector{Int}
    charge::Int
    multiplicity::Int
    links::Vector{LinkAtom{T}}
end

const BOND_FACTOR = 1.2

function ONIOMPartition(
        mol::Molecule{T}, model_atoms::AbstractVector{<:Integer}; charge::Integer = mol.charge, multiplicity::Integer = mol.multiplicity,
        logger::Logger = Logger(devnull, devnull; verbosity = Silent),
    ) where {T <: AbstractFloat}
    atoms = mol.atoms
    Base.require_one_based_indexing(atoms)
    n = length(atoms)
    model = Int[]
    for a in model_atoms
        1 <= a <= n || throw(ArgumentError(@msg("embedding: the ONIOM model names atom $(Int(a)) (counted from 1), the molecule has $(n) atoms")))
        a in model && throw(ArgumentError(@msg("embedding: the ONIOM model names atom $(Int(a)) (counted from 1) twice")))
        push!(model, a)
    end
    isempty(model) && throw(ArgumentError("embedding: the ONIOM model has no atoms"))
    links = LinkAtom{T}[]
    electrons = -Int(charge)
    r_H = covalent_radius(element(1))
    for (host, m) in enumerate(model)
        M = atoms[m]
        electrons += M.Z
        M.ghost && continue
        r_M = covalent_radius(element(M.Z))
        cut = Int[]
        for r in eachindex(atoms)
            R = atoms[r]
            (R.ghost || r in model) && continue
            r_R = covalent_radius(element(R.Z))
            norm(M.position - R.position) < BOND_FACTOR * (r_M + r_R) * ANGSTROM_TO_BOHR || continue
            push!(links, LinkAtom{T}(host, m, r, (r_M + r_H) / (r_M + r_R)))
            push!(cut, r)
        end
        electrons += length(cut)
        length(cut) > 1 && log_warning(
            logger, @msg("embedding: the ONIOM model cuts $(length(cut)) bonds of atom $(m) ($(M.symbol)), to atoms $(_index_list(cut)) (counted from 1); at most one cut bond per atom is advised")
        )
    end
    _check_electrons("the ONIOM model system", electrons, Int(multiplicity))
    return ONIOMPartition{T}([a.symbol for a in atoms], model, Int(charge), Int(multiplicity), links)
end

function _index_list(v::Vector{Int})
    s = string(first(v))
    for k in 2:lastindex(v)
        s = s * ", " * string(v[k])
    end
    return s
end

"""
    model_molecule(p::ONIOMPartition, mol::Molecule) -> Molecule

The model system at the geometry of `mol`: the model atoms in the order of the partition, then one hydrogen per link at
`R_M + g (R_R − R_M)` (Chung et al., Chem. Rev. 115, 5678 (2015), eq. (19)), with the point charges of `mol`. The atoms are a new vector.
The atoms of `mol` have 1-based indices, as the partition does; others throw an `ArgumentError`.
"""
function model_molecule(p::ONIOMPartition, mol::Molecule{T}) where {T}
    Base.require_one_based_indexing(mol.atoms)
    atoms = Atom{T}[mol.atoms[i] for i in p.model]
    for l in p.links
        R_M, R_R = mol.atoms[l.model].position, mol.atoms[l.real].position
        push!(atoms, Atom("H", R_M + T(l.g) * (R_R - R_M)))
    end
    return Molecule(atoms; p.charge, p.multiplicity, mol.point_charges)
end

"""
    oniom_gradient!(G, p::ONIOMPartition, Gh, Gl) -> G

Add the gradient of `E_high,model − E_low,model` with respect to the atoms of the whole molecule to `G` (`3 × natom`), from the gradients
`Gh` and `Gl` of the two energies with respect to the atoms of [`model_molecule`](@ref) (`3 × (nmodel + nlinks)`). A model atom takes its own
column of `Gh − Gl`; the column of a link goes to the model atom with the weight `1 − g` and to the atom it replaces with the
weight `g`, the derivative of the link's position (Chung et al., Chem. Rev. 115, 5678 (2015), eqs. (22) and (23)). The arrays may have any
axes. Allocates nothing. Throws a `DimensionMismatch` for arrays of other sizes.
"""
function oniom_gradient!(G::AbstractMatrix, p::ONIOMPartition, Gh::AbstractMatrix, Gl::AbstractMatrix)
    n, m = length(p.symbols), length(p.model) + length(p.links)
    size(G) == (3, n) || throw(DimensionMismatch(@msg("embedding: G is $(size(G, 1)) × $(size(G, 2)), the molecule needs 3 × $(n)")))
    size(Gh) == (3, m) && size(Gl) == (3, m) ||
        throw(DimensionMismatch(@msg("embedding: the model gradients are $(size(Gh, 1)) × $(size(Gh, 2)) and $(size(Gl, 1)) × $(size(Gl, 2)), the model system needs 3 × $(m)")))
    o1, o2 = first(axes(G, 1)) - 1, first(axes(G, 2)) - 1
    h1, h2 = first(axes(Gh, 1)) - 1, first(axes(Gh, 2)) - 1
    l1, l2 = first(axes(Gl, 1)) - 1, first(axes(Gl, 2)) - 1
    for (k, i) in enumerate(p.model), c in 1:3
        G[o1 + c, o2 + i] += Gh[h1 + c, h2 + k] - Gl[l1 + c, l2 + k]
    end
    for (q, l) in enumerate(p.links), c in 1:3
        k = length(p.model) + q
        d = Gh[h1 + c, h2 + k] - Gl[l1 + c, l2 + k]
        G[o1 + c, o2 + l.model] += (1 - l.g) * d
        G[o1 + c, o2 + l.real] += l.g * d
    end
    return G
end

"""
    ONIOMEvaluator(high, low_model, low_real, p::ONIOMPartition)

The two-layer ONIOM energy and gradient of the partition `p` over three evaluators `(mol) -> (E, G)`: `high` and `low_model` for the
model system at the two levels, and `low_real` for the whole molecule at the low one. `ev(mol)` returns `(E, G)` with

`E = E_high,model + E_low,real − E_low,model`

(Chung et al., Chem. Rev. 115, 5678 (2015), eq. (20)) and its gradient, a new `3 × natom` matrix, so the evaluator works wherever a
[`Gradients.Evaluator`](@ref QuantumEngine.Gradients.Evaluator) does. The two low-level evaluators are separate objects because
each keeps the density of its own last run as the next starting guess. `ev.energies` holds the three parts of the last call,
`(; high_model, low_real, low_model)`.

Throws `NotImplemented` for an [`Evaluator`](@ref QuantumEngine.Gradients.Evaluator) in a solvent: a cavity of its own for each layer, link atoms
included, has no published basis. A call throws an `ArgumentError` when `mol` does not have the element symbols of the molecule the partition was made of. An `SCFNotConverged` error
names the layer that did not converge.
"""
mutable struct ONIOMEvaluator{T <: AbstractFloat, H, L, R}
    const high::H
    const low_model::L
    const low_real::R
    const partition::ONIOMPartition{T}
    energies::@NamedTuple{high_model::T, low_real::T, low_model::T}
    ONIOMEvaluator{T, H, L, R}(high, low_model, low_real, p) where {T, H, L, R} =
        new{T, H, L, R}(high, low_model, low_real, p, (; high_model = T(NaN), low_real = T(NaN), low_model = T(NaN)))
end

function ONIOMEvaluator(high, low_model, low_real, p::ONIOMPartition{T}) where {T}
    _check_layer(high)
    _check_layer(low_model)
    _check_layer(low_real)
    return ONIOMEvaluator{T, typeof(high), typeof(low_model), typeof(low_real)}(high, low_model, low_real, p)
end

_in_solvent(method) = false
_in_solvent(method::WithSolvation) = method.options.model !== :none

_check_layer(evaluator) = nothing
_check_layer(ev::Evaluator) = _in_solvent(ev.method) ?
    throw(NotImplemented("14-embedding §ONIOM", "an ONIOM calculation in a solvent is requested")) : nothing

function (ev::ONIOMEvaluator{T})(mol::Molecule) where {T}
    p = ev.partition
    _same_symbols(p, mol) || throw(ArgumentError("embedding: the ONIOM partition was made of a molecule with other atoms"))
    model = model_molecule(p, mol)
    E_real, G_real = _layer(ev.low_real, mol, "the low level of the whole molecule")
    E_high, G_high = _layer(ev.high, model, "the high level of the model system")
    E_low, G_low = _layer(ev.low_model, model, "the low level of the model system")
    G = Matrix{T}(G_real)
    oniom_gradient!(G, p, G_high, G_low)
    ev.energies = (; high_model = T(E_high), low_real = T(E_real), low_model = T(E_low))
    return T(E_high) + T(E_real) - T(E_low), G
end

function _same_symbols(p::ONIOMPartition, mol::Molecule)
    length(p.symbols) == length(mol.atoms) || return false
    for (s, a) in zip(p.symbols, mol.atoms)
        s == a.symbol || return false
    end
    return true
end

function _layer(evaluator::F, mol::Molecule, name::String) where {F}
    return try
        evaluator(mol)
    catch err
        err isa SCFNotConverged || rethrow()
        throw(SCFNotConverged(@msg("$(name) in ONIOM: $(err.msg)")))
    end
end
