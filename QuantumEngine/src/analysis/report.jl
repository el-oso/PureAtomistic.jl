# The analysis of a density in one call, the four report files of the oracle's programs, and the same content as
# tables in Markdown, CSV and JSON.

# More electrons than this above those of the molecule give a warning in the reports. The limit for missing ones is
# `MISSING_ELECTRONS`, that of the log.
const EXCESS_ELECTRONS = 0.1

"""
    DensityAnalysis{T}

The analysis of the density of a molecule by the quantum theory of atoms in molecules, from [`analyze_density`](@ref).

- `name`, the title of the reports; `mol`, the molecule; `energy`, that of the self-consistent field (hartree).
- `points` and `complete`: the critical points, and whether they satisfy the Poincaré–Hopf relation ([`critical_points`](@ref)).
- `paths`: the bond path of every bond critical point, in their order ([`bond_paths`](@ref)).
- `partition`: the [`BasinPartition`](@ref) that all of the following belong to.
- `atoms`, `total` and `electrons`: the integrals over the basins, the electrons on the grid and those of the molecule
  ([`basin_properties`](@ref)).
- `lambda` and `delta`: the localization and delocalization indices ([`delocalization_indices`](@ref)). The diagonal of `delta` is
  twice the raw `λ`, which is no result of its own, so the reports leave it out.
- `lagrangian`: `-¼ ∫∇²ρ` over every basin ([`basin_lagrangian`](@ref)).
"""
struct DensityAnalysis{T <: AbstractFloat, G <: AbstractFloat, M <: Molecule}
    name::String
    mol::M
    energy::T
    points::Vector{CriticalPoint{T}}
    complete::Bool
    paths::Vector{BondPath{T}}
    partition::BasinPartition{G}
    atoms::Vector{BasinProperties{T}}
    total::T
    electrons::Int
    lambda::Vector{T}
    delta::Matrix{T}
    lagrangian::Vector{T}
end

"""
    analyze_density(scf::SCFResult, bs, mol; name = "molecule", resolution = 0.15, margin = 4.5, partition = :near_grid,
                    nworkers = 1, memory_limit_bytes = 2^31, logger = <standard error>) -> DensityAnalysis

The critical points of the density of `scf`, its bond paths, and one partition into the basins of the atoms with everything
integrated over it: populations, charges, volumes, multipoles, energies, localization and delocalization indices and the
Lagrangian. The grid is `cube_grid(mol; resolution, margin)`, and `partition` is a method of [`basins`](@ref). The populations
of `:near_grid` are corrected for the error of the grid next to a nucleus, and those of `:grid_bader` are the sums over the grid.
[`write_reports`](@ref) and [`report`](@ref) print the result.

`memory_limit_bytes` is the limit of each step, and `logger` gets the warning of [`basin_properties`](@ref) about
missing electrons.

Throws an `ArgumentError` when `scf` has another number of electrons than `mol`, as with an effective core potential: the density
lacks the core electrons, so the atomic number minus the population is no charge. Throws also the errors of the steps:
[`cube_grid`](@ref), [`evaluate_density`](@ref), [`basins`](@ref), [`basin_properties`](@ref), [`delocalization_indices`](@ref) (for
`:near_grid`, orbitals that are neither empty nor full), [`critical_points`](@ref) and [`bond_paths`](@ref).
"""
function analyze_density(
        scf::SCFResult, bs::BasisSet{T}, mol::Molecule; name::AbstractString = "molecule", resolution::Real = 0.15, margin::Real = 4.5,
        partition::Symbol = :near_grid, nworkers::Integer = 1, memory_limit_bytes::Integer = 2^31, logger::Logger = Logger(Core.stderr, devnull),
    ) where {T <: AbstractFloat}
    n = scf.n_alpha + scf.n_beta
    n == nelectrons(mol) ||
        throw(ArgumentError(@msg("analysis: the density has $n electrons, but the molecule has $(nelectrons(mol)): without all electrons in the density an atom has no Bader charge")))
    grid = cube_grid(mol; resolution, margin)
    fields = evaluate_density(scf, bs, grid; tau = true, nworkers, memory_limit_bytes)
    p = basins(reduce(+, fields.rho), grid, mol; method = partition, nworkers)
    atoms, _, total, electrons = basin_properties(fields, p, mol, bs; nworkers, logger)
    populations = partition === :near_grid ? T[a.population for a in atoms] : nothing
    lambda, delta = delocalization_indices(scf, bs, p, populations; nworkers, memory_limit_bytes)
    lagrangian = basin_lagrangian(scf, bs, p; nworkers, memory_limit_bytes)
    points, complete = critical_points(scf, bs, mol; resolution, nworkers, memory_limit_bytes)
    paths = bond_paths(points, DensityAt(scf, bs), mol)
    return DensityAnalysis(String(name), mol, T(scf.energy), points, complete, paths, p, atoms, total, electrons, lambda, delta, lagrangian)
end

# What the reports say in words.

_partition_name(p::BasinPartition) = "grid-based Bader partition (" * (p.method === :near_grid ? "near-grid" : "oracle's grid ascent") * ")"

_spacing(a::DensityAnalysis) = fmt_fixed(a.partition.grid.step[1], 0, 3) * " bohr"

# The line on the electrons that the grid misses or has too many, empty when there is nothing to say.
function _electron_warning(a::DensityAnalysis)
    lost = a.electrons - Float64(a.total)
    lost > MISSING_ELECTRONS && return "WARNING: " * fmt_fixed(lost, 0, 3) * " electrons are missing: they are outside the grid" *
        (a.partition.method === :near_grid ? "" : ", or lost next to the nuclei by its spacing") * ". Widen the margin of the grid; the populations are too small."
    -lost > EXCESS_ELECTRONS && return "WARNING: " * fmt_fixed(-lost, 0, 3) *
        " electrons too many: the grid does not resolve the density next to the nuclei. The populations there are too large."
    return ""
end

_electron_line(a::DensityAnalysis) = "Electrons on the grid: " * fmt_fixed(a.total, 0, 5) * " of " * string(a.electrons)

const _INCOMPLETE = "The search for critical points is incomplete: the Poincaré-Hopf relation is not satisfied."

# The character of an interaction as the oracle names it (`src/analysis/qtaim.rs:142-152` at commit 8871d5f1), here with the exact H.
function _interaction(p::CriticalPoint)
    lap = sum(p.eigenvalues)
    p.H < 0 && lap < 0 && return "Shared (Covalent / Polar-Covalent)"
    p.H < 0 && lap > 0 && return "Partially Covalent / Strong Hydrogen Bond"
    return "Closed-Shell (Ionic / Weak Hydrogen Bond / vdW)"
end

# |V|/G; infinite where G vanishes up to rounding, as at the bond point of H2.
_virial_ratio(p::CriticalPoint{T}) where {T} = p.G > 1.0e-12 ? abs(p.V) / p.G : T(Inf)

_hydrogen_bond_kcal(p::CriticalPoint) = Float64(hydrogen_bond_energy(p)) * HARTREE_TO_KCAL

_label(mol::Molecule, i::Int) = mol.atoms[i].symbol * string(i)
_bond_label(mol::Molecule, b::BondPath) = _label(mol, b.bonded_atoms[1]) * " - " * _label(mol, b.bonded_atoms[2])
_debye(b::BasinProperties) = SVector{3, Float64}(b.dipole) * AU_TO_DEBYE
_bond_points(a::DensityAnalysis) = filter(p -> p.kind === :bcp, a.points)
_count(a::DensityAnalysis, kind::Symbol) = count(p -> p.kind === kind, a.points)
_charge_sum(a::DensityAnalysis) = sum(b -> b.charge, a.atoms)
_population_sum(a::DensityAnalysis) = sum(b -> b.population, a.atoms)

# The layout of the report files: the lines and column formats of the oracle (`src/analysis/aim.rs:208-330`, `:402-501` and
# `:552-662` at commit 8871d5f1).

# Every line of a report file.
function _line(io::Base.IO, parts::Vararg{String, N}) where {N}
    for s in parts
        write(io, s)
    end
    write(io, '\n')
    return nothing
end

function _title(io::Base.IO, rule::Char, lines::Vararg{String, N}) where {N}
    _line(io, rule^80)
    for l in lines
        _line(io, l)
    end
    return _line(io, rule^80)
end

# Numbers of one format, each after the text `before`.
function _fixed(xs, width::Int, prec::Int, before::String = " ")
    s = ""
    for x in xs
        s *= before * fmt_fixed(x, width, prec)
    end
    return s
end

"""
    write_ext(io, a::DensityAnalysis)

Write the critical points of `a` as the oracle's `.ext` report: the geometry, the number of points of each kind with the
Poincaré–Hopf sum, the bond critical points with their bond paths and energy densities, and every point. `G`, `V` and `H` are those of
the orbitals; `E_HB` is [`hydrogen_bond_energy`](@ref) in kcal/mol, negative for an attraction. The ratio `|V|/G` is `inf` where `G`
vanishes. A search that is not `complete` and a bond path that did not reach two nuclei are named.
"""
function write_ext(io::Base.IO, a::DensityAnalysis)
    mol = a.mol
    _title(io, '=', "               QUANTUM ENGINE - AIMEXT (CRITICAL POINT ANALYSIS)", "        Ab Initio Quantum Theory of Atoms in Molecules")
    _line(io, "System: ", a.name)
    _line(io, "Number of Nuclei: ", string(count(x -> !x.ghost, mol.atoms)))
    _line(io, "Total Nuclear Charge (Z_tot): ", fmt_fixed(Float64(sum(x -> x.Z, mol.atoms)), 0, 1), "\n")
    _title(io, '-', "1. MOLECULAR GEOMETRY")
    _line(io, " Atom   Z        X (bohr)       Y (bohr)       Z (bohr)        X (Å)          Y (Å)          Z (Å)")
    _line(io, "-"^80)
    for (i, x) in pairs(mol.atoms)
        _line(io, " ", fmt_str(_label(mol, i), 4), " ", fmt_int(x.Z, 2), "  ", _fixed(x.position, 14, 8), "  ", _fixed(x.position .* BOHR_TO_ANGSTROM, 14, 8))
    end
    _line(io)
    _title(io, '-', "2. CRITICAL POINTS SUMMARY & POINCARÉ-HOPF VALIDATION")
    for (kind, text) in (
            (:nacp, "Nuclear Attractors (3,-3) [NACP]"), (:bcp, "Bond Critical Points (3,-1) [BCP]"),
            (:rcp, "Ring Critical Points (3,+1) [RCP]"), (:ccp, "Cage Critical Points (3,+3) [CCP]"),
        )
        _line(io, " Number of ", text, ":   ", fmt_int(_count(a, kind), 4))
    end
    _line(
        io, " Poincaré-Hopf Characteristic: N_NACP - N_BCP + N_RCP - N_CCP = ", string(poincare_hopf(a.points)),
        a.complete ? " [SATISFIED (= 1)]" : " [INCOMPLETE / NON-CONVERGED]",
    )
    a.complete || _line(io, " ", _INCOMPLETE)
    _line(io)
    _title(io, '-', "3. DETECTED BOND CRITICAL POINTS (3,-1) & LOCAL PROPERTIES")
    _line(io, " BCP   Bond           R_e (bohr)   R_b (bohr)   Delta_R      rho (a.u.)   nabla^2_rho  Ellipticity")
    _line(io, "-"^80)
    bonds = _bond_points(a)
    for (k, (p, b)) in enumerate(zip(bonds, a.paths))
        _line(
            io, " ", fmt_str(string(k), 4), "  ", fmt_str(_bond_label(mol, b), 14), " ", fmt_fixed(b.distance, 10, 5),
            _fixed((b.path_length, max(b.path_length - b.distance, 0)), 10, 5, "   "), "   ", fmt_fixed(p.rho, 11, 6),
            "  ", fmt_fixed(sum(p.eigenvalues), 11, 6), "  ", fmt_fixed(p.ellipticity, 10, 5),
        )
    end
    for (k, b) in enumerate(a.paths)
        b.complete || _line(io, " The path of BCP ", string(k), " does not reach two nuclei: the atoms named are the nearest to its ends.")
    end
    _line(io)
    _line(io, " Local Energy Densities & Interaction Character at BCPs:")
    _line(io, " BCP   Bond           G(r) (a.u.)  V(r) (a.u.)  H(r) (a.u.)   |V|/G     H/rho      E_HB(kcal)  Character")
    _line(io, "-"^80)
    for (k, (p, b)) in enumerate(zip(bonds, a.paths))
        _line(
            io, " ", fmt_str(string(k), 4), "  ", fmt_str(_bond_label(mol, b), 14), " ", fmt_fixed(p.G, 11, 6), _fixed((p.V, p.H), 11, 6, "  "),
            "   ", fmt_fixed(_virial_ratio(p), 7, 4), "   ", fmt_fixed(p.H / p.rho, 9, 4), "  ", fmt_fixed(_hydrogen_bond_kcal(p), 9, 3), "   ", _interaction(p),
        )
    end
    _line(io, " G, V and H from the orbitals. E_HB = V/2 with V from Abramov's approximation of G.\n")
    _title(io, '-', "4. COMPLETE CRITICAL POINTS LISTING & HESSIAN EIGENVALUES")
    k = 0
    for (i, p) in pairs(a.points)
        _write_point(io, i, p)
        if p.kind === :bcp
            k += 1
            _write_bond(io, mol, p, a.paths[k])
        end
        _line(io)
    end
    return _line(io, "="^80)
end

_kind_name(kind::Symbol) = kind === :nacp ? "NACP" : kind === :bcp ? "BCP" : kind === :rcp ? "RCP" : "CCP"
_kind_text(kind::Symbol) = kind === :nacp ? "(3,-3) Nuclear Attractor" : kind === :bcp ? "(3,-1) Bond Critical Point" :
    kind === :rcp ? "(3,+1) Ring Critical Point" : "(3,+3) Cage Critical Point"

_triple(xs, prec::Int) = "[" * fmt_fixed(xs[1], 12, prec) * ", " * fmt_fixed(xs[2], 12, prec) * ", " * fmt_fixed(xs[3], 12, prec) * "]"

# The entry of the point `p`, number `i`, in the complete list.
function _write_point(io::Base.IO, i::Int, p::CriticalPoint)
    _line(io, "CP #", fmt_str(string(i), 3), " Type: ", _kind_name(p.kind), " ", _kind_text(p.kind))
    _line(io, "  Position (bohr): ", _triple(p.position, 7))
    _line(io, "  Position (Å):    ", _triple(p.position .* BOHR_TO_ANGSTROM, 7))
    _line(io, "  Electron Density rho(r):    ", fmt_fixed(p.rho, 14, 8), " a.u.")
    _line(io, "  Laplacian of Density:       ", fmt_fixed(sum(p.eigenvalues), 14, 8), " a.u.")
    _line(io, "  Hessian Eigenvalues (lambda): ", _triple(p.eigenvalues, 6))
    _line(io, "  Kinetic Energy Density G(r):", fmt_fixed(p.G, 14, 8), " a.u.")
    _line(io, "  Potential Energy Density V: ", fmt_fixed(p.V, 14, 8), " a.u.")
    _line(io, "  Total Energy Density H(r):  ", fmt_fixed(p.H, 14, 8), " a.u.")
    return _line(io, "  Virial Ratio |V|/G:         ", fmt_fixed(_virial_ratio(p), 14, 8))
end

# What only a bond critical point has.
function _write_bond(io::Base.IO, mol::Molecule, p::CriticalPoint, b::BondPath)
    i, j = b.bonded_atoms
    _line(io, "  Ellipticity:                ", fmt_fixed(p.ellipticity, 14, 8))
    _line(io, "  G(r) by Abramov:            ", fmt_fixed(p.G_abramov, 14, 8), " a.u.")
    _line(io, "  E_HB (Espinosa):            ", fmt_fixed(_hydrogen_bond_kcal(p), 12, 4), " kcal/mol")
    _line(io, "  Connected Attractors:       Atom ", string(i), " (", mol.atoms[i].symbol, ") <---> Atom ", string(j), " (", mol.atoms[j].symbol, ")")
    for (text, d) in (("Bond Path Length (R_b):  ", b.path_length), ("Geometric Distance (R_e):", b.distance))
        _line(io, "  ", text, "   ", fmt_fixed(d, 12, 6), " bohr (", fmt_fixed(d * BOHR_TO_ANGSTROM, 0, 5), " Å)")
    end
    return nothing
end

# The numbers of a row on the basins in the `.int` report.
_int_row(N, q, V, V001, E, λ, L) = fmt_fixed(N, 10, 5) * "  " * fmt_fixed(q, 10, 5) * _fixed((V, V001), 11, 4, "   ") * "   " *
    fmt_fixed(E, 14, 8) * "  " * fmt_fixed(λ, 9, 5) * "  " * fmt_exp(L, 6; width = 12)

_atom_columns(mol::Molecule, i::Int) = " " * fmt_str(string(i), 4) * "  " * fmt_str(mol.atoms[i].symbol, 3)

"""
    write_int(io, a::DensityAnalysis)

Write the basins of `a` as the oracle's `.int` report: populations, charges, volumes, energies `E(Ω) = -∫G`, localization indices and
Lagrangians with their sums, the multipoles, and the delocalization indices between different atoms. The header names the method of the
partition. The electrons on the grid are printed beside those of the molecule, with a warning when more than
$(MISSING_ELECTRONS) are missing or more than $(EXCESS_ELECTRONS) are too many.
"""
function write_int(io::Base.IO, a::DensityAnalysis)
    mol = a.mol
    energy = sum(b -> b.energy, a.atoms)
    _title(io, '=', "             QUANTUM ENGINE - AIMINT (ATOMIC BASIN INTEGRATION)", "       " * _partition_name(a.partition))
    _line(io, "System: ", a.name)
    _line(io, "Grid Resolution: ", _spacing(a))
    _line(io, "Number of Atomic Basins: ", string(length(a.atoms)), "\n")
    _title(io, '-', "1. ATOMIC POPULATIONS, CHARGES, VOLUMES & ENERGIES")
    _line(io, " Atom  Sym  Z    N(Omega)    q(Bader)    V_tot (b^3)  V_0.001 (b^3)  E(Omega) (Ha)    LI(A)       L(Omega)")
    _line(io, "-"^80)
    for (i, b) in pairs(a.atoms)
        _line(
            io, _atom_columns(mol, i), " ", fmt_int(mol.atoms[i].Z, 2), "   ",
            _int_row(b.population, b.charge, b.volume, b.volume_001, b.energy, a.lambda[i], a.lagrangian[i]),
        )
    end
    _line(io, "-"^80)
    N, q = _population_sum(a), _charge_sum(a)
    _line(
        io, " Total Sum:      ",
        _int_row(N, q, sum(b -> b.volume, a.atoms), sum(b -> b.volume_001, a.atoms), energy, sum(a.lambda), sum(a.lagrangian)),
    )
    _line(io, " Expected Total: ", fmt_fixed(Float64(a.electrons), 10, 5), "  ", fmt_fixed(Float64(mol.charge), 10, 5))
    _line(io, " Absolute Diff:  ", fmt_fixed(abs(N - a.electrons), 10, 5), "  ", fmt_fixed(abs(q - mol.charge), 10, 5))
    _write_electrons(io, a)
    _line(io, " E(Omega) = -int_Omega G dtau, the energy by the virial theorem, not scaled by the virial ratio.\n")
    _title(io, '-', "2. ATOMIC MULTIPOLE MOMENTS (DIPOLES & QUADRUPOLES)")
    _line(io, " Atomic Dipole Moments (relative to nucleus):")
    _line(io, " Atom  Sym   mu_x (a.u.)  mu_y (a.u.)  mu_z (a.u.)    mu_x (D)     mu_y (D)     mu_z (D)    |mu| (Debye)")
    _line(io, "-"^80)
    for (i, b) in pairs(a.atoms)
        d = _debye(b)
        _line(io, _atom_columns(mol, i), _fixed(b.dipole, 12, 6), "  ", _fixed(d, 12, 6), "    ", fmt_fixed(norm(d), 10, 5))
    end
    _line(io, "\n Atomic Traceless Quadrupole Tensors (a.u.):")
    _line(io, " Atom  Sym   Q_xx         Q_yy         Q_zz         Q_xy         Q_xz         Q_yz")
    _line(io, "-"^80)
    for (i, b) in pairs(a.atoms)
        Q = b.quadrupole
        _line(io, _atom_columns(mol, i), _fixed((Q[1, 1], Q[2, 2], Q[3, 3], Q[1, 2], Q[1, 3], Q[2, 3]), 12, 6))
    end
    _line(io)
    _title(io, '-', "3. INTERATOMIC DELOCALIZATION MATRIX delta(A, B) & LOCALIZATION")
    _write_delta(io, a)
    _title(io, '-', "4. SURFACE LAGRANGIAN ERROR L(Omega) & INTEGRATION ACCURACY")
    _line(io, " L(Omega) = -1/4 int_Omega nabla^2 rho dtau is 0 for a basin with no flux of nabla rho through its surface.")
    _line(io, " The surface of a basin on a grid is a staircase, so L(Omega) is not 0; compare it between spacings.")
    _line(io, " Maximum |L(Omega)|: ", fmt_exp(maximum(abs, a.lagrangian), 6; width = 12), " a.u.")
    _line(io, " Sum L(Omega):     ", fmt_exp(sum(a.lagrangian), 6; width = 12), " a.u.")
    _line(io, " Molecular SCF Energy: ", fmt_fixed(a.energy, 16, 8), " Ha")
    _line(io, " Sum E_atom(Omega):    ", fmt_fixed(energy, 16, 8), " Ha (Diff: ", fmt_exp(abs(energy - a.energy), 4; width = 10), " Ha)")
    return _line(io, "="^80)
end

function _write_electrons(io::Base.IO, a::DensityAnalysis)
    _line(io, " ", _electron_line(a))
    warning = _electron_warning(a)
    isempty(warning) || _line(io, " ", warning)
    return nothing
end

# The delocalization indices between different atoms.
function _write_delta(io::Base.IO, a::DensityAnalysis)
    names = [_label(a.mol, i) for i in eachindex(a.atoms)]
    header = " Atom        "
    for s in names
        header *= "   " * fmt_str(s, 8)
    end
    _line(io, header)
    _line(io, "-"^80)
    for (i, s) in pairs(names)
        row = " " * fmt_str(s, 11) * " "
        for j in eachindex(names)
            row *= (i == j ? "         -" : fmt_fixed(a.delta[i, j], 10, 5)) * " "
        end
        _line(io, row)
    end
    return _line(io, " The localization index of an atom is LI(A) in the table of the populations.\n")
end

"""
    write_sum(io, a::DensityAnalysis)

Write the summary of `a` as the oracle's `.sum` report: the basins, the bond critical points, the delocalization indices between
different atoms, and the sums of the populations, charges and Lagrangians with the Poincaré–Hopf sum. The column `delta` of a bond is
`δ(A, B)` of its two atoms.
"""
function write_sum(io::Base.IO, a::DensityAnalysis)
    mol = a.mol
    N, q, L = _population_sum(a), _charge_sum(a), sum(a.lagrangian)
    _title(io, '=', "                 QUANTUM ENGINE - AIMQB EXECUTIVE SUMMARY", "        " * _partition_name(a.partition))
    _line(io, "File: ", a.name)
    _line(io, "Number of Atoms: ", string(length(mol.atoms)))
    _line(io, "Molecular Total Energy: ", fmt_fixed(a.energy, 18, 10), " Hartree")
    _line(io, "Total Molecular Electrons: ", fmt_fixed(Float64(a.electrons), 0, 1), "\n")
    _title(io, '=', "I. ATOMIC BASIN SUMMARY (POPULATION, CHARGE, VOLUME, MULTIPOLES)")
    _line(io, " Atom  Sym  Z    N(Omega)    q(Bader)   |mu| (D)    E(Omega) (Ha)   V_0.001 (b^3)   V_tot (b^3)    LI(A)       L(Omega)")
    _line(io, "-"^80)
    for (i, b) in pairs(a.atoms)
        _line(
            io, _atom_columns(mol, i), " ", fmt_int(mol.atoms[i].Z, 2), "   ", fmt_fixed(b.population, 10, 5), "  ", fmt_fixed(b.charge, 10, 5),
            "  ", fmt_fixed(norm(_debye(b)), 9, 4), "   ", fmt_fixed(b.energy, 14, 8), _fixed((b.volume_001, b.volume), 12, 4, "   "),
            "   ", fmt_fixed(a.lambda[i], 9, 5), "  ", fmt_exp(a.lagrangian[i], 6; width = 12),
        )
    end
    _line(io, "-"^80)
    _line(
        io, " Total Sum:      ", fmt_fixed(N, 10, 5), "  ", fmt_fixed(q, 10, 5), " "^14, fmt_fixed(sum(b -> b.energy, a.atoms), 14, 8),
        _fixed((sum(b -> b.volume_001, a.atoms), sum(b -> b.volume, a.atoms)), 12, 4, "   "), " "^15, fmt_exp(L, 6; width = 12), "\n",
    )
    _title(io, '=', "II. BOND CRITICAL POINTS (3,-1) & TOPOLOGICAL INTERACTIONS")
    _line(io, " BCP  Bond          R_e (b)  R_b (b)   rho_b    nabla^2_b   eps_b   H_b (a.u.)  V_b (a.u.)  |V|/G   E_HB(kcal)  delta   Character")
    _line(io, "-"^80)
    for (k, (p, b)) in enumerate(zip(_bond_points(a), a.paths))
        _line(
            io, " ", fmt_str(string(k), 3), "  ", fmt_str(_bond_label(mol, b), 12), _fixed((b.distance, b.path_length), 8, 4), "  ", fmt_fixed(p.rho, 8, 5),
            "  ", fmt_fixed(sum(p.eigenvalues), 9, 5), "  ", fmt_fixed(p.ellipticity, 7, 4), _fixed((p.H, p.V), 9, 5, "  "),
            "  ", fmt_fixed(_virial_ratio(p), 6, 3), "  ", fmt_fixed(_hydrogen_bond_kcal(p), 10, 3), "  ", fmt_fixed(_bond_delta(a, b), 6, 3), "  ", _interaction(p),
        )
    end
    _line(io)
    _title(io, '=', "III. DELOCALIZATION INDICES delta(A, B) (INTERATOMIC ELECTRON SHARING)")
    _write_delta(io, a)
    _title(io, '=', "IV. GLOBAL CONSERVATION & INTEGRITY VERIFICATION")
    _line(
        io, " 1. Electron Conservation:      Sum N(Omega) = ", fmt_fixed(N, 10, 5), " (Expected: ", fmt_fixed(Float64(a.electrons), 0, 1),
        ", Delta = ", fmt_fixed(abs(N - a.electrons), 10, 5), ")",
    )
    _line(io, " 2. Net Charge Conservation:    Sum q(Bader) = ", fmt_fixed(q, 10, 5), " (Target: ", fmt_fixed(Float64(mol.charge), 0, 5), ")")
    _line(io, " 3. Lagrangian:                 Sum L(Omega) = ", fmt_exp(L, 6; width = 12), " a.u.")
    _line(
        io, " 4. Poincaré-Hopf Euler Rule:   NACP(", string(_count(a, :nacp)), ") - BCP(", string(_count(a, :bcp)), ") + RCP(", string(_count(a, :rcp)),
        ") - CCP(", string(_count(a, :ccp)), ") = ", string(poincare_hopf(a.points)), a.complete ? " [PASSED]" : " [INCOMPLETE SET]",
    )
    _write_electrons(io, a)
    a.complete || _line(io, " ", _INCOMPLETE)
    return _line(io, "="^80)
end

# δ between the two atoms of a bond path; NaN for a path that ends twice at the same atom.
_bond_delta(a::DensityAnalysis{T}, b::BondPath) where {T} = b.bonded_atoms[1] == b.bonded_atoms[2] ? T(NaN) : a.delta[b.bonded_atoms...]

# JSON: a tree of `JSONValue` and its text.

_json(s::String) = JSONValue(JSONString, 0, 0.0, s, String[], JSONValue[])
_json(b::Bool) = JSONValue(JSONBool, Int(b), 0.0, "", String[], JSONValue[])
_json(n::Int) = JSONValue(JSONInt, n, Float64(n), "", String[], JSONValue[])
# A number that is not finite has no JSON text and becomes null.
_json(x::AbstractFloat) = JSONValue(isfinite(x) ? JSONFloat : JSONNull, 0, Float64(x), "", String[], JSONValue[])
_json(items::Vector{JSONValue}) = JSONValue(JSONArray, 0, 0.0, "", String[], items)
_json(x::SVector) = _json(JSONValue[_json(v) for v in Tuple(x)])
_json(members::Vector{Pair{String, JSONValue}}) = JSONValue(JSONObject, 0, 0.0, "", String[first(m) for m in members], JSONValue[last(m) for m in members])
const _JSON_NULL = JSONValue(JSONNull, 0, 0.0, "", String[], JSONValue[])

function _write_json(io::Base.IO, v::JSONValue)
    k = v.kind
    if k == JSONNull
        write(io, "null")
    elseif k == JSONBool
        write(io, v.int == 1 ? "true" : "false")
    elseif k == JSONInt
        write(io, string(v.int))
    elseif k == JSONFloat
        write(io, string(v.num))
    elseif k == JSONString
        _write_json_string(io, v.str)
    else
        write(io, k == JSONArray ? '[' : '{')
        for i in eachindex(v.items)
            i > 1 && write(io, ", ")
            if k == JSONObject
                _write_json_string(io, v.keys[i])
                write(io, ": ")
            end
            _write_json(io, v.items[i])
        end
        write(io, k == JSONArray ? ']' : '}')
    end
    return nothing
end

function _write_json_string(io::Base.IO, s::String)
    write(io, '"')
    for c in s
        if c == '"' || c == '\\'
            write(io, '\\', c)
        elseif c < ' '
            write(io, "\\u", string(UInt16(c); base = 16, pad = 4))
        else
            write(io, c)
        end
    end
    write(io, '"')
    return nothing
end

"""
    write_sumviz(io, a::DensityAnalysis)

Write the atoms, critical points and bond paths of `a` with the sums of the partition as the JSON text of the oracle's `.sumviz` file, for a
viewer. The keys are the oracle's, atoms are counted from 0 and lengths are in bohr unless the key says otherwise. Two keys are added:
`partition`, the method, and `grid_electrons`, the electrons on the grid.
"""
function write_sumviz(io::Base.IO, a::DensityAnalysis)
    P = Pair{String, JSONValue}
    atoms = JSONValue[
        _json(
            P[
                "index" => _json(i - 1), "symbol" => _json(x.symbol), "atomic_number" => _json(x.Z), "position_bohr" => _json(x.position),
                "position_angstrom" => _json(x.position .* BOHR_TO_ANGSTROM), "bader_charge" => _json(a.atoms[i].charge),
                "basin_volume" => _json(a.atoms[i].volume),
            ],
        ) for (i, x) in pairs(a.mol.atoms)
    ]
    points = JSONValue[]
    k = 0
    for p in a.points
        members = P[
            "position" => _json(p.position), "rho" => _json(p.rho), "signature" => _json(_signature(p)), "hessian_eigenvalues" => _json(p.eigenvalues),
            "bonded_atoms" => _JSON_NULL, "bond_path" => _JSON_NULL, "bond_path_length" => _JSON_NULL, "geometric_distance" => _JSON_NULL,
        ]
        if p.kind === :bcp
            k += 1
            b = a.paths[k]
            members[5] = "bonded_atoms" => _json(SVector(b.bonded_atoms .- 1))
            members[6] = "bond_path" => _json(JSONValue[_json(x) for x in b.points])
            members[7] = "bond_path_length" => _json(b.path_length)
            members[8] = "geometric_distance" => _json(b.distance)
        end
        push!(points, _json(members))
    end
    conservation = P[
        "total_electrons" => _json(_population_sum(a)), "expected_electrons" => _json(Float64(a.electrons)), "grid_electrons" => _json(a.total),
        "total_charge" => _json(_charge_sum(a)), "total_lagrangian" => _json(sum(a.lagrangian)),
        "poincare_hopf_sum" => _json(poincare_hopf(a.points)), "poincare_hopf_satisfied" => _json(a.complete),
    ]
    _write_json(
        io, _json(
            P[
                "system" => _json(a.name), "partition" => _json(_partition_name(a.partition)), "atoms" => _json(atoms),
                "critical_points" => _json(points), "conservation" => _json(conservation),
            ],
        ),
    )
    return _line(io)
end

# The number of positive minus that of negative eigenvalues.
_signature(p::CriticalPoint) = 2 * count(>(0), p.eigenvalues) - 3

# The strings of `xs` with `delim` between them.
function _joined(xs::Vector{String}, delim::String)
    s = ""
    for (i, x) in pairs(xs)
        s *= i == 1 ? x : delim * x
    end
    return s
end

const REPORT_FILES = (:ext, :int, :sum, :sumviz)

function _check_what(what::Tuple{Vararg{Symbol}}, accepted::Tuple{Vararg{Symbol}})
    for w in what
        w in accepted || throw(ArgumentError(@msg("analysis: unknown report :$(String(w)); the reports are $(_joined([String(x) for x in accepted], ", "))")))
    end
    return nothing
end

"""
    write_reports(base::AbstractString, a::DensityAnalysis; what = (:ext, :int, :sum, :sumviz)) -> Vector{String}

Write the report files of `a` that `what` names, `<base>.ext` ([`write_ext`](@ref)), `<base>.int` ([`write_int`](@ref)), `<base>.sum`
([`write_sum`](@ref)) and `<base>.sumviz` ([`write_sumviz`](@ref)), and return their names. All come from the one analysis `a`. Throws an
`ArgumentError` for another name in `what` before anything is written.
"""
function write_reports(base::AbstractString, a::DensityAnalysis; what::Tuple{Vararg{Symbol}} = REPORT_FILES)
    _check_what(what, REPORT_FILES)
    files = String[]
    for w in REPORT_FILES
        w in what || continue
        file = String(base) * "." * String(w)
        open(file, "w") do io
            w === :ext ? write_ext(io, a) : w === :int ? write_int(io, a) : w === :sum ? write_sum(io, a) : write_sumviz(io, a)
        end
        push!(files, file)
    end
    return files
end

# A table of `report`: its name in JSON, its title, the names of the columns with the decimals of their numbers, and the rows.
struct _Table
    key::String
    title::String
    columns::Vector{Pair{String, Int}}
    rows::Vector{Vector{JSONValue}}
end

function _tables(a::DensityAnalysis)
    mol = a.mol
    place(x) = JSONValue[_json(v * BOHR_TO_ANGSTROM) for v in Tuple(x)]
    xyz = ["X_ang" => 5, "Y_ang" => 5, "Z_ang" => 5]
    structure = [vcat(JSONValue[_json(i), _json(x.symbol), _json(x.Z)], place(x.position)) for (i, x) in pairs(mol.atoms)]
    points = Vector{JSONValue}[]
    k = 0
    for p in a.points
        of_bond = fill(_JSON_NULL, 4)
        if p.kind === :bcp
            k += 1
            b = a.paths[k]
            of_bond = JSONValue[_json(_hydrogen_bond_kcal(p)), _json(_bond_label(mol, b)), _json(_bond_delta(a, b)), _json(_interaction(p))]
        end
        push!(
            points, vcat(
                JSONValue[_json(_kind_name(p.kind)), _json(_signature(p))], place(p.position), JSONValue[_json(p.rho), _json(sum(p.eigenvalues))],
                JSONValue[_json(λ) for λ in Tuple(p.eigenvalues)],
                JSONValue[_json(p.ellipticity), _json(p.G), _json(p.V), _json(p.H), _json(_virial_ratio(p)), _json(p.H / p.rho)], of_bond,
            ),
        )
    end
    basins = [
        vcat(
            JSONValue[_json(i), _json(mol.atoms[i].symbol)], place(mol.atoms[i].position),
            JSONValue[
                _json(b.population), _json(b.charge), _json(norm(_debye(b))), _json(b.energy), _json(a.lambda[i]), _json(b.volume_001), _json(b.volume),
            ],
        ) for (i, b) in pairs(a.atoms)
    ]
    names = [_label(mol, i) for i in eachindex(a.atoms)]
    delta = [vcat(JSONValue[_json(names[i])], JSONValue[i == j ? _JSON_NULL : _json(a.delta[i, j]) for j in eachindex(names)]) for i in eachindex(names)]
    return [
        _Table("atoms", "1. Molecular Structure", vcat(["Atom_Index" => 0, "Symbol" => 0, "Atomic_Number" => 0], xyz), structure),
        _Table(
            "critical_points", "2. QTAIM Topological Critical Points & Energies", vcat(
                ["Type" => 0, "Signature" => 0], xyz, [
                    "Rho" => 6, "Laplacian" => 6, "Lambda1" => 6, "Lambda2" => 6, "Lambda3" => 6, "Ellipticity" => 6, "G_r" => 6, "V_r" => 6, "H_r" => 6,
                    "V_over_G" => 4, "H_over_Rho" => 4, "E_HB_kcal" => 2, "Bond" => 0, "Delta" => 3, "Interaction" => 0,
                ],
            ), points,
        ),
        _Table(
            "bader_basins", "3. Bader Atomic Basins (Charges, Multipoles, Energies)", vcat(
                ["Atom_Index" => 0, "Symbol" => 0], xyz, [
                    "N_electrons" => 6, "Bader_Charge" => 6, "Dipole_Debye" => 4, "E_atom_Ha" => 6, "LI_A" => 4, "V_001_bohr3" => 3, "V_tot_bohr3" => 3,
                ],
            ), basins,
        ),
        _Table("delocalization_indices", "Delocalization Indices δ(A, B)", vcat(["Atom" => 0], [s => 4 for s in names]), delta),
    ]
end

# The text of a cell with `prec` decimals; empty for null.
_cell_text(v::JSONValue, prec::Int) = v.kind == JSONString ? v.str : v.kind == JSONInt ? string(v.int) : v.kind == JSONNull ? "" : fmt_fixed(v.num, 0, prec)

# What the tables do not hold.
function _notes(a::DensityAnalysis)
    notes = [
        "Partition: " * _partition_name(a.partition) * ", spacing " * _spacing(a),
        "Poincaré-Hopf sum: " * string(poincare_hopf(a.points)) * (a.complete ? " (satisfied)" : ". " * _INCOMPLETE),
        _electron_line(a),
    ]
    warning = _electron_warning(a)
    isempty(warning) || push!(notes, warning)
    return notes
end

"""
    report(a::DensityAnalysis; format = :markdown) -> String

The analysis `a` as one text: the structure, the critical points, the basins and the delocalization indices between different atoms as tables,
and notes that name the partition, the Poincaré–Hopf sum, the electrons on the grid, and the warnings of [`write_int`](@ref) and
[`write_ext`](@ref). The three formats have the same tables with the same columns:

- `:markdown`: with rounded numbers, for reading.
- `:csv`: every table after a line `=== <title> ===`, with the rounded numbers of `:markdown`.
- `:json`: one object with the array `notes` and an array for each table, `atoms`, `critical_points`, `bader_basins` and
  `delocalization_indices`, whose rows are objects with the columns as keys and numbers in full precision.

A value that is not defined, such as the ellipticity of an attractor or `|V|/G` where `G` vanishes, is an empty cell, in JSON `null`. Throws an
`ArgumentError` for another `format`.
"""
function report(a::DensityAnalysis; format::Symbol = :markdown)
    format in (:markdown, :csv, :json) ||
        throw(ArgumentError(@msg("analysis: the format of a report is :markdown, :csv or :json, got :$(String(format))")))
    tables, notes = _tables(a), _notes(a)
    io = IOBuffer()
    if format === :json
        members = Pair{String, JSONValue}["generator" => _json("QuantumEngine"), "system" => _json(a.name), "notes" => _json(JSONValue[_json(s) for s in notes])]
        for t in tables
            rows = JSONValue[_json(Pair{String, JSONValue}[first(c) => v for (c, v) in zip(t.columns, row)]) for row in t.rows]
            push!(members, t.key => _json(rows))
        end
        _write_json(io, _json(members))
        _line(io)
        return String(take!(io))
    end
    markdown = format === :markdown
    _line(io, markdown ? "# Quantum Topology & Bader Analysis Report\n\nSystem: " : "=== SYSTEM ===\n", a.name)
    for s in notes
        _line(io, markdown ? "\n" : "", s)
    end
    for t in tables
        _line(io, markdown ? "\n## " * t.title * "\n" : "\n=== " * t.title * " ===")
        _table_row(io, String[first(c) for c in t.columns], markdown)
        markdown && _table_row(io, fill(":---:", length(t.columns)), true)
        for row in t.rows
            _table_row(io, String[_cell_text(v, last(c)) for (c, v) in zip(t.columns, row)], markdown)
        end
    end
    return String(take!(io))
end

_table_row(io::Base.IO, cells::Vector{String}, markdown::Bool) =
    markdown ? _line(io, "| ", _joined(cells, " | "), " |") : _line(io, _joined(cells, ","))
