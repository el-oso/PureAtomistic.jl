"""
    QuantumEngine.System

Atoms, point charges and molecules, with the electron counts and the nuclear repulsion energy.
Positions are in bohr and masses in amu.
"""
module System

using LinearAlgebra: norm
using StaticArrays: SVector
using StrictMode: @strict_policy
using ..Errors: @msg
using ..Units: Units

"""
    Atom{T<:Real}

An atom: its atomic number `Z` (0 for a ghost), the `symbol` as written, its `position` in bohr,
whether it is a `ghost` (it carries basis functions but no nucleus and no electrons) and its
`mass` in amu (0 for a ghost).

    Atom(symbol::AbstractString, position::AbstractVector; mass = nothing)

builds an atom with `T = float(eltype(position))` from a `position` of length 3. The `symbol` is
matched without regard to case: `El` is an atom of element `El`, and `El@`, `BqEl` and `Bq-El` are
ghosts of `El`. The default `mass` is the element's `mass_most_abundant` (see
[`Element`](@ref QuantumEngine.Units.Element)). Throws an `ArgumentError` for a position whose
length is not 3, a bare `Bq`, a symbol that names no element, a `mass` given for a ghost, and a
`mass` that is not finite and positive.
"""
struct Atom{T <: Real}
    Z::Int
    symbol::String
    position::SVector{3, T}
    ghost::Bool
    mass::T
    Atom{T}(Z, symbol, position, ghost, mass) where {T} = new{T}(Z, symbol, position, ghost, mass)
end

function Atom(symbol::AbstractString, position::AbstractVector; mass = nothing)
    T = float(eltype(position))
    n = length(position)
    n == 3 || throw(ArgumentError(@msg("system: an atom position has 3 coordinates, got $(n)")))
    i = firstindex(position)
    p = SVector{3, T}(position[i], position[i + 1], position[i + 2])
    z, ghost = _parse_symbol(symbol)
    if ghost
        isnothing(mass) || throw(ArgumentError(@msg("system: a ghost atom has no mass, got $(string(mass))")))
        return Atom{T}(0, String(symbol), p, true, zero(T))
    end
    isnothing(mass) || (isfinite(mass) && mass > 0) ||
        throw(ArgumentError(@msg("system: an atom mass must be finite and positive, got $(string(mass))")))
    m = isnothing(mass) ? Units.element(z).mass_most_abundant : mass
    return Atom{T}(z, String(symbol), p, false, m)
end

"""
    element_number(symbol::AbstractString) -> Int

The atomic number of the element that `symbol` names under the spelling `Atom` reads (`El`, or
the ghosts `El@`, `BqEl` and `Bq-El`, in any case), or 0 when it names no element. Throws an
`ArgumentError` for a bare `Bq`, which is malformed rather than unknown, with the message `Atom`
throws for it.
"""
function element_number(symbol::AbstractString)
    lo, hi, ghost = _symbol_body(symbol)
    ghost && lo > hi && _is_bq_prefix(symbol) &&
        throw(ArgumentError("system: a Bq atom needs an element (BqO, O@); a point charge is `Bq x y z q`"))
    return Units.symbol_number(symbol, lo, hi)
end

# The element number named by `symbol` and whether it names a ghost; throws for a bare `Bq` and
# for a symbol that names no element.
function _parse_symbol(symbol::AbstractString)
    z = element_number(symbol)
    z == 0 && throw(ArgumentError(@msg("system: unknown element symbol $(repr(symbol))")))
    return z, _symbol_body(symbol)[3]
end

# The code units `lo:hi` of `symbol` that spell its element, and whether the symbol marks a
# ghost: `El@`, `BqEl` and `Bq-El` are ghosts of `El` (the prefix in any case). The range is
# returned instead of a `SubString`, which the allocation scan counts as an allocation.
function _symbol_body(symbol::AbstractString)
    n = ncodeunits(symbol)
    if n >= 1 && codeunit(symbol, n) == UInt8('@')
        return 1, n - 1, true
    elseif _is_bq_prefix(symbol)
        return (n >= 3 && codeunit(symbol, 3) == UInt8('-') ? 4 : 3), n, true
    end
    return 1, n, false
end

_is_bq_prefix(s::AbstractString) =
    ncodeunits(s) >= 2 && Units.ascii_lowercase(codeunit(s, 1)) == UInt8('b') &&
    Units.ascii_lowercase(codeunit(s, 2)) == UInt8('q')

"""
    PointCharge{T<:Real}(charge::T, position::SVector{3,T})

A point charge `charge` (in units of the elementary charge) at `position` (bohr).
"""
struct PointCharge{T <: Real}
    charge::T
    position::SVector{3, T}
end

"""
    Molecule{T<:Real, V<:AbstractVector{Atom{T}}}

The `atoms`, the total `charge`, the spin `multiplicity` (2S + 1) and the external
`point_charges` of a molecule.

    Molecule(atoms::AbstractVector{Atom{T}}; charge = 0, multiplicity = 1, point_charges = PointCharge{T}[])

Throws an `ArgumentError` for a multiplicity below 1.
"""
struct Molecule{T <: Real, V <: AbstractVector{Atom{T}}}
    atoms::V
    charge::Int
    multiplicity::Int
    point_charges::Vector{PointCharge{T}}
    function Molecule{T, V}(atoms, charge, multiplicity, point_charges) where {T, V}
        multiplicity >= 1 ||
            throw(ArgumentError(@msg("system: multiplicity must be at least 1, got $(string(multiplicity))")))
        return new{T, V}(atoms, charge, multiplicity, point_charges)
    end
end

Molecule(atoms::AbstractVector{Atom{T}}; charge = 0, multiplicity = 1, point_charges = PointCharge{T}[]) where {T} =
    Molecule{T, typeof(atoms)}(atoms, charge, multiplicity, point_charges)

"""
    basis_element(a::Atom) -> Int

The atomic number of the element whose basis functions `a` carries: its own for a real atom, and
the element a ghost stands for, read from its symbol. Throws an `ArgumentError` for a ghost whose
symbol names no element.
"""
function basis_element(a::Atom)
    a.ghost || return a.Z
    lo, hi, _ = _symbol_body(a.symbol)
    z = Units.symbol_number(a.symbol, lo, hi)
    z == 0 && throw(ArgumentError(@msg("system: ghost atom $(repr(a.symbol)) stands for no element")))
    return z
end

"""
    nelectrons(mol::Molecule) -> Int

The number of electrons: the sum of the atomic numbers minus the charge. Throws an
`ArgumentError` when the charge exceeds the nuclear charge.
"""
function nelectrons(mol::Molecule)
    atoms = mol.atoms
    z = 0
    for i in eachindex(atoms)
        z += atoms[i].Z
    end
    n = z - mol.charge
    n >= 0 || throw(ArgumentError(@msg("system: charge $(mol.charge) exceeds the nuclear charge $(z)")))
    return n
end

_electrons(n::Integer) = n == 1 ? "electron" : "electrons"

# The electron count and the number of unpaired electrons, mult − 1; throws when the electrons
# cannot be split into that many unpaired ones and pairs.
function _spin_split(mol::Molecule)
    n = nelectrons(mol)
    u = mol.multiplicity - 1
    d = n - u
    (d < 0 || isodd(d)) &&
        throw(ArgumentError(@msg("system: $(n) $(_electrons(n)) cannot have multiplicity $(mol.multiplicity)")))
    return n, u
end

"""
    nalpha(mol::Molecule) -> Int

The number of α electrons, (n + mult − 1) / 2. Throws an `ArgumentError` when n − (mult − 1) is
odd or negative.
"""
function nalpha(mol::Molecule)
    n, u = _spin_split(mol)
    return Int((n + u) / 2)
end

"""
    nbeta(mol::Molecule) -> Int

The number of β electrons, (n − mult + 1) / 2. Throws an `ArgumentError` when n − (mult − 1) is
odd or negative.
"""
function nbeta(mol::Molecule)
    n, u = _spin_split(mol)
    return Int((n - u) / 2)
end

"""
    nuclear_repulsion(mol::Molecule{T}) -> T

The electrostatic energy (hartree) of the nuclei and the point charges of `mol`: the repulsion
Σ_{i<j} Z_i Z_j / r_ij of the atoms with Z > 0 (ghosts carry no nucleus), the interaction
Σ_{i,c} Z_i q_c / |R_i − r_c| of those nuclei with the point charges, and the interaction
Σ_{c<d} q_c q_d / |r_c − r_d| of the point charges with each other. Throws an `ArgumentError` when
two such atoms coincide, naming their indices in `eachindex(mol.atoms)`, when a nucleus sits on a
point charge, or when two point charges coincide, naming their indices in
`eachindex(mol.point_charges)`. Its gradient, `Gradients.nuclear_repulsion_gradient!`, does not throw
for two coinciding point charges, whose pair term does not depend on the nuclei.
"""
function nuclear_repulsion(mol::Molecule{T}) where {T}
    atoms = mol.atoms
    e = zero(T)
    for i in eachindex(atoms), j in eachindex(atoms)
        i < j || continue
        Z_i = atoms[i].Z
        Z_j = atoms[j].Z
        (Z_i > 0 && Z_j > 0) || continue
        # `norm` rescales when the plain sum of squares overflows or underflows, so a distance of a
        # few hundred bohr stays finite in Float16.
        r = norm(atoms[i].position - atoms[j].position)
        iszero(r) && throw(ArgumentError(@msg("system: atoms $(i) and $(j) coincide")))
        e += Z_i * Z_j / r
    end
    charges = mol.point_charges
    for i in eachindex(atoms)
        Z_i = atoms[i].Z
        Z_i > 0 || continue
        for c in eachindex(charges)
            r = norm(atoms[i].position - charges[c].position)
            iszero(r) && throw(ArgumentError(@msg("system: atom $(i) sits on point charge $(c)")))
            e += Z_i * charges[c].charge / r
        end
    end
    for c in eachindex(charges), d in eachindex(charges)
        c < d || continue
        r = norm(charges[c].position - charges[d].position)
        iszero(r) && throw(ArgumentError(@msg("system: point charges $(c) and $(d) coincide")))
        e += charges[c].charge * charges[d].charge / r
    end
    return e
end

export Atom, PointCharge, Molecule, basis_element, nelectrons, nalpha, nbeta, nuclear_repulsion
public element_number

# Last statements: the policy checks the methods defined above it, and :noalloc only on names ending in !.
@strict_policy (:typestable, :noboxing)
@strict_policy :noalloc only = r"!$"

end
