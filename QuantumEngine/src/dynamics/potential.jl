"""
    EvaluatorPotential(evaluator, mol)

The energy and forces of `evaluator` as a PureAtomistic potential of the atoms of `mol`. The
`evaluator` is any callable `(mol) -> (E, G)` with the energy in Ha and the `3 × natom` gradient in
Ha/bohr, such as a [`Gradients.Evaluator`](@ref QuantumEngine.Gradients.Evaluator); `p.result` holds
the energy in eV and the forces `−G` in eV/Å.

The potential works on its own copy of `mol`, `p.mol`, whose atoms move with the positions it is
evaluated at; the molecule passed in does not change. It has no neighbor list, so
`PureAtomistic.prepare!` does nothing and the cutoff is zero, and it is a molecule in vacuum: the cell
is not used. Throws an `ArgumentError` for a ghost atom, which has no mass to move.

When the evaluator throws, the error passes through `PureAtomistic.energy_forces!`: `p.mol` is then at the
new positions, and `p.result` still holds the energy and forces of the evaluation before.
"""
struct EvaluatorPotential{T <: AbstractFloat, F} <: AbstractPotential
    evaluator::F
    mol::Molecule{T, Vector{Atom{T}}}
    result::PotentialResult{T}
end

function EvaluatorPotential(evaluator::F, mol::Molecule{T}) where {F, T <: AbstractFloat}
    for (c, a) in enumerate(mol.atoms)
        a.ghost && throw(ArgumentError(@msg("dynamics: atom $(c) is a ghost and cannot move")))
    end
    # `append!` gives a one-based `Vector` whatever the axes of `mol.atoms`.
    atoms = append!(Atom{T}[], mol.atoms)
    own = Molecule(atoms; charge = mol.charge, multiplicity = mol.multiplicity, point_charges = copy(mol.point_charges))
    return EvaluatorPotential{T, F}(evaluator, own, PotentialResult{T}(length(atoms)))
end

PureAtomistic.n_atoms(p::EvaluatorPotential)::Int = length(p.mol.atoms)
PureAtomistic.cutoff(::EvaluatorPotential)::Float64 = 0.0
PureAtomistic.prepare!(::EvaluatorPotential, ::AbstractMatrix, ::AbstractMatrix)::Nothing = nothing

function PureAtomistic.energy_forces!(p::EvaluatorPotential{T}, positions::AbstractMatrix, ::AbstractMatrix)::Nothing where {T}
    atoms = p.mol.atoms
    n = length(atoms)
    size(positions) == (3, n) ||
        throw(DimensionMismatch(@msg("dynamics: positions have size ($(size(positions, 1)), $(size(positions, 2))), expected (3, $(n))")))
    r = firstindex(positions, 1)
    for (i, k) in zip(eachindex(atoms), axes(positions, 2))
        a = atoms[i]
        x = SVector{3, T}(positions[r, k], positions[r + 1, k], positions[r + 2, k]) * T(ANGSTROM_TO_BOHR)
        atoms[i] = Atom{T}(a.Z, a.symbol, x, a.ghost, a.mass)
    end
    E, G = p.evaluator(p.mol)
    F = p.result.forces
    size(G) == size(F) ||
        throw(DimensionMismatch(@msg("dynamics: the evaluator returned a gradient of size ($(size(G, 1)), $(size(G, 2))), expected (3, $(n))")))
    p.result.energy = T(E) * T(HARTREE_TO_EV)
    c = T(HARTREE_TO_EV / BOHR_TO_ANGSTROM)
    for (g, f) in zip(eachindex(IndexCartesian(), G), eachindex(IndexCartesian(), F))
        F[f] = -T(G[g]) * c
    end
    return nothing
end

"""
    molecule_system(mol; masses = Vibrations.masses(mol)) -> PureAtomistic.Systems.System

The PureAtomistic system of `mol`: its positions in Å, zero velocities, the atomic `masses` in amu
(one per atom, in the order of `mol.atoms`), its atomic numbers and a zero cell, which marks a molecule
in vacuum: velocity Verlet and the thermostats do not read the cell, and PureAtomistic's periodic
functions (`wrap!`, `pressure`) throw for it. Throws an `ArgumentError` for a ghost atom.
"""
function molecule_system(mol::Molecule{T}; masses::AbstractVector = masses(mol)) where {T <: AbstractFloat}
    atoms = mol.atoms
    n = length(atoms)
    length(masses) == n || throw(DimensionMismatch(@msg("dynamics: $(length(masses)) masses for $(n) atoms")))
    X = Matrix{T}(undef, 3, n)
    Z = Vector{Int}(undef, n)
    for (c, a) in enumerate(atoms)
        a.ghost && throw(ArgumentError(@msg("dynamics: atom $(c) is a ghost and cannot move")))
        Z[c] = a.Z
        for k in 1:3
            X[k, c] = a.position[k] * T(BOHR_TO_ANGSTROM)
        end
    end
    m = Vector{T}(undef, n)
    copyto!(m, masses)
    return PureAtomistic.Systems.System{T}(X, zeros(T, 3, n), m, Z, zeros(T, 3, 3))
end
