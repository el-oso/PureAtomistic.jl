# The orbitals of a single point as a Molden file.

"""
    molden_data(scf::SCFResult, bs::BasisSet, mol::Molecule; title = "") -> MoldenData

The orbitals of `scf` on `mol` in `bs` for [`write_molden`](@ref QuantumEngine.IO.write_molden), with their energies and occupations, those of β
for an unrestricted and a restricted open-shell result. The coefficients are those of `scf` as they are: both Molden files and `bs` list the Cartesian
components in the order of [`cartesian_component`](@ref QuantumEngine.Basis.cartesian_component), each a function of norm 1. The contraction
coefficients are those of `bs`, for primitives of norm 1. Throws an `ArgumentError` for a shell above g, for which the format has no letter.
"""
function molden_data(scf::SCFResult{R, N, T}, bs::BasisSet{T}, mol::Molecule{T}; title::AbstractString = "") where {R, N, T}
    _check_molden(bs)
    shells = [MoldenShell(s.atom, s.l, s.exponents, s.coefficients) for s in bs.shells]
    return MoldenData(title, collect(mol.atoms), shells, _molden_orbitals(scf, 1), N == 1 ? nothing : _molden_orbitals(scf, 2))
end

_molden_orbitals(scf::SCFResult, σ::Int) = MoldenOrbitals(scf.mo_energies[σ], scf.occupations[σ], scf.mo_coefficients[σ])

_check_molden(bs::BasisSet) = all(s -> s.l <= 4, bs.shells) ||
    throw(ArgumentError("analysis: a Molden file holds no shell above g, but the basis set has one"))
