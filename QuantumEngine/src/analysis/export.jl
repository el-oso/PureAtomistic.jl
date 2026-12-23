# What a single point writes beside its reports: the orbitals as a Molden file and the tables of the oracle's final results.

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

"""
    write_results(io, scf::SCFResult, bs::BasisSet, mol::Molecule; population = [Input.Mulliken, Input.Lowdin])

Write the oracle's tables of the final results of the run `scf` on `mol` in `bs`: the coordinates, the orbital energies (Ha and eV) with their
occupations, the atomic charges that `population` names, for two spin densities the Mulliken spin populations, and the dipole moment about the
origin. The orbitals of β have a table of their own. An occupation is written with one decimal and `(HOMO)` marks the last of the occupied orbitals without
smearing; [`molden_data`](@ref) has the occupations of a smeared run in full.
"""
function write_results(
        io::Base.IO, scf::SCFResult{R, N, T}, bs::BasisSet{T}, mol::Molecule{T}; population::AbstractVector{Input.PopulationKind} = [Input.Mulliken, Input.Lowdin],
    ) where {R, N, T}
    lg = Logger(devnull, io)
    log_section(lg, "Final Coordinates (Bohr/Angstrom)")
    print_atom_table(lg, mol.atoms)
    _write_orbital_energies(lg, "ORBITAL ENERGIES", scf.mo_energies[1], scf.occupations[1], scf.n_alpha)
    N == 2 && _write_orbital_energies(lg, "BETA ORBITAL ENERGIES", scf.mo_energies[2], scf.occupations[2], scf.n_beta)
    S = overlap(bs)
    _write_charges(lg, scf, S, bs, mol, Input.Mulliken in population, Input.Lowdin in population)
    if N == 2
        _table_head(lg, "ATOMIC SPIN POPULATION (UHF Mulliken)", "  Atom         Spin Density", 35)
        for (i, (a, s)) in enumerate(zip(mol.atoms, _spin_populations(scf, S, bs, mol)))
            log_print(lg, Normal, _atom_cell(i, a) * fmt_fixed(s, 12, 6))
        end
        log_print(lg, Normal, "")
    end
    μ = SCF.dipole_moment(scf, dipole(bs), mol)
    log_section(lg, "DIPOLE MOMENT")
    for (axis, x) in zip(("X", "Y", "Z"), μ)
        log_print(lg, Normal, "  " * axis * ": " * fmt_fixed(x, 12, 6) * " au")
    end
    m = norm(μ)
    log_print(lg, Normal, "  Total: " * fmt_fixed(m, 12, 6) * " au    (" * fmt_fixed(m * AU_TO_DEBYE, 0, 4) * " Debye)\n")
    return nothing
end

function _table_head(lg::Logger, title::String, columns::String, width::Int)
    log_section(lg, title)
    log_print(lg, Normal, columns)
    log_print(lg, Normal, "  " * "─"^width)
    return nothing
end

_atom_cell(i::Int, a::Atom) = "  " * fmt_int(i, 2) * " " * fmt_str(a.symbol, 4) * "       "

# The orbitals of one spin, the first `nocc` of them occupied.
function _write_orbital_energies(lg::Logger, title::String, energies::Vector, occupations::Vector, nocc::Int)
    _table_head(lg, title, "  Orbital      Energy [Eh]      Energy [eV]      Occupancy", 55)
    for (i, (e, occ)) in enumerate(zip(energies, occupations))
        label = i == nocc ? " (HOMO)" : i == nocc + 1 ? " (LUMO)" : ""
        log_print(
            lg, Normal,
            "  " * fmt_int(i, 4) * "       " * fmt_fixed(e, 12, 6) * "     " * fmt_fixed(Float64(e) * HARTREE_TO_EV, 12, 4) * "       " * fmt_fixed(occ, 4, 1) * " " * label,
        )
    end
    log_print(lg, Normal, "")
    return nothing
end

function _write_charges(lg::Logger, scf::SCFResult{R, N, T}, S::Matrix{T}, bs::BasisSet{T}, mol::Molecule{T}, mulliken::Bool, lowdin::Bool) where {R, N, T}
    (mulliken || lowdin) || return nothing
    columns = "  Atom" * (mulliken ? "         Mulliken Charge" : "") * (lowdin ? "       Löwdin Charge" : "")
    _table_head(lg, "POPULATION ANALYSIS (Atomic Charges)", columns, mulliken && lowdin ? 50 : 35)
    q = Vector{T}[]
    mulliken && push!(q, SCF.population(SCF.Mulliken(), scf, S, bs, mol))
    if lowdin
        n = bs.nao
        Shalf = Matrix{T}(undef, n, n)
        lowdin_orthogonalizer!(Matrix{T}(undef, n, n), Shalf, S, EigenWorkspace{T}(n); lenient = true)
        push!(q, SCF.population(SCF.Lowdin(), scf, Shalf, bs, mol))
    end
    for (i, a) in enumerate(mol.atoms)
        row = _atom_cell(i, a) * fmt_fixed(q[1][i], 12, 6)
        log_print(lg, Normal, length(q) == 2 ? row * "          " * fmt_fixed(q[2][i], 12, 6) : row)
    end
    log_print(lg, Normal, "")
    return nothing
end

# Σ_{μ on A} ((P_α − P_β) S)_μμ for every atom A.
function _spin_populations(scf::SCFResult{R, 2, T}, S::Matrix{T}, bs::BasisSet{T}, mol::Molecule{T}) where {R, T}
    s = zeros(T, length(mol.atoms))
    for shell in bs.shells, μ in ao_range(shell), ν in axes(S, 1)
        s[shell.atom] += (scf.density[1][ν, μ] - scf.density[2][ν, μ]) * S[ν, μ]
    end
    return s
end
