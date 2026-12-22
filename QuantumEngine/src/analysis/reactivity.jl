# Reactivity and aromaticity: the Fukui functions of the frontier orbitals with their difference, the dual descriptor, and
# the harmonic oscillator model of aromaticity (HOMA) of the rings of a molecule.

"""
    RingHOMA{T}

The aromaticity of one ring: its atoms `ring` (indices into the molecule, smallest first, in bonding
order), the index `homa = 1 - en - geo`, its energetic part `en` and geometric part `geo`, and whether
every bond of the ring has parameters (`parameterized`). A ring with a bond type outside the table has
`NaN` for the three values.
"""
struct RingHOMA{T <: AbstractFloat}
    ring::Vector{Int}
    homa::T
    en::T
    geo::T
    parameterized::Bool
end

# The optimal length (Å) and normalization constant α of a bond between elements `a` and `b`
# (T. M. Krygowski and H. Szatylowicz, ChemTexts 1, 12 (2015), doi:10.1007/s40828-015-0012-2,
# Table 3); α is zero for a bond type outside the table.
function _homa_parameters(a::Int, b::Int)
    lo, hi = minmax(a, b)
    lo == 6 && hi == 6 && return (1.388, 257.7)
    lo == 6 && hi == 7 && return (1.334, 93.52)
    lo == 6 && hi == 8 && return (1.265, 157.38)
    lo == 6 && hi == 16 && return (1.677, 94.09)
    lo == 7 && hi == 7 && return (1.309, 130.33)
    lo == 7 && hi == 8 && return (1.248, 57.21)
    return (0.0, 0.0)
end

# Pairs of non-ghost atoms closer than 1.3 times the sum of their covalent radii.
function _default_bonds(atoms)
    bonds = Tuple{Int, Int}[]
    for i in eachindex(atoms), j in (i + 1):lastindex(atoms)
        a = atoms[i]
        b = atoms[j]
        (a.ghost || b.ghost) && continue
        r = (covalent_radius(element(a.Z)) + covalent_radius(element(b.Z))) * ANGSTROM_TO_BOHR
        norm(a.position - b.position) < 1.3 * r && push!(bonds, (i, j))
    end
    return bonds
end

# The sorted vector `v` without repeated entries, in the memory of `v`.
function _drop_repeats(v)
    n = 0
    for x in v
        (iszero(n) || v[n] != x) && (n += 1; v[n] = x)
    end
    return resize!(v, n)
end

# The bonds as sorted, distinct pairs, after checking each is two different atoms of the molecule.
function _checked_bonds(bonds, atoms)
    out = Tuple{Int, Int}[]
    for b in bonds
        length(b) == 2 || throw(ArgumentError(@msg("analysis: a bond is a pair of atom indices, got $(length(b)) entries")))
        i, j = Int(first(b)), Int(last(b))
        (i in eachindex(atoms) && j in eachindex(atoms)) ||
            throw(ArgumentError(@msg("analysis: bond ($i, $j) names an atom outside 1:$(length(atoms))")))
        i == j && throw(ArgumentError(@msg("analysis: bond ($i, $j) joins an atom to itself")))
        (atoms[i].ghost || atoms[j].ghost) && throw(ArgumentError(@msg("analysis: bond ($i, $j) has a ghost atom")))
        push!(out, minmax(i, j))
    end
    return _drop_repeats(sort!(out))
end

# The neighbors of each of `n` atoms: those of atom `x` are `nbr[k]` for `k` in `start[x]:(start[x + 1] - 1)`.
function _neighbors(bonds, n::Int)
    start = zeros(Int, n + 2)
    for (i, j) in bonds
        start[i + 2] += 1
        start[j + 2] += 1
    end
    start[2] = 1
    for x in 3:(n + 2)
        start[x] += start[x - 1]
    end
    nbr = Vector{Int}(undef, 2 * length(bonds))
    for (i, j) in bonds
        nbr[start[i + 1]] = j
        start[i + 1] += 1
        nbr[start[j + 1]] = i
        start[j + 1] += 1
    end
    start[1] = 1
    return start, nbr
end

# The bond counts from atom `s` into `d`, without the bond (s, t), up to the one of `t`, which is returned: -1 when
# it is above `maxd`. A breadth-first search: when it reaches `t`, every atom closer to `s` has its count; the
# atoms not reached have -1. `queue` holds at least one entry per atom.
function _distances!(d::Vector{Int}, queue::Vector{Int}, start::Vector{Int}, nbr::Vector{Int}, s::Int, t::Int, maxd::Int)
    fill!(d, -1)
    d[s] = 0
    queue[1] = s
    head, tail = 1, 1
    while head <= tail
        x = queue[head]
        head += 1
        d[x] < maxd || return -1
        for k in start[x]:(start[x + 1] - 1)
            y = nbr[k]
            (x == s && y == t) && continue
            d[y] < 0 || continue
            d[y] = d[x] + 1
            y == t && return d[y]
            tail += 1
            queue[tail] = y
        end
    end
    return -1
end

# Every shortest path from atom `x` to the atom of count 0 along falling counts `d`, appended to `out`.
function _shortest_paths(out, start, nbr, d, x, path)
    push!(path, x)
    if iszero(d[x])
        push!(out, copy(path))
    else
        for k in start[x]:(start[x + 1] - 1)
            d[nbr[k]] == d[x] - 1 && _shortest_paths(out, start, nbr, d, nbr[k], path)
        end
    end
    pop!(path)
    return out
end

# The ring in the order that starts at its smallest atom and continues to the smaller neighbor.
function _canonical_ring(ring)
    n = length(ring)
    k = argmin(ring)
    nxt = ring[mod1(k + 1, n)]
    prv = ring[mod1(k - 1, n)]
    step = nxt < prv ? 1 : -1
    return [ring[mod1(k + step * (m - 1), n)] for m in 1:n]
end

"""
    homa(mol; bonds = nothing) -> Vector{RingHOMA}

The harmonic oscillator model of aromaticity of every smallest ring of 3 to 8 atoms of `mol`: for each
bond, every shortest ring through it. `bonds` is an iterable of pairs of atom indices; by default a
bond is a pair of non-ghost atoms closer than 1.3 times the sum of their covalent radii. The rings come
in lexicographic order of their atoms, independent of the order of the bonds. Each bond k of a ring has
Δₖ = √αₖ (R_opt,k − Rₖ) with the optimal length and normalization constant of its element pair and the length
in Å (CC, CN, CO, CS, NN and NO are parameterized); then `en` = (mean Δ)², `geo` = mean (Δₖ − mean Δ)²
and `homa` = 1 − `en` − `geo`. For a ring of one bond type these are the energetic and geometric
terms and the index of eqs. (1) to (4) of Krygowski and Szatylowicz (ChemTexts 1, 12 (2015)); for
several bond types `en` and `geo` are the squared mean and the variance of Δ. A ring with another bond
type is returned with `parameterized = false` and `NaN` values. Throws an `ArgumentError` for an atom
with a position that is not finite and for a bond that is not two different non-ghost atoms of the
molecule.
"""
function homa(mol::Molecule{T}; bonds = nothing) where {T}
    atoms = mol.atoms
    Base.require_one_based_indexing(atoms)
    for i in eachindex(atoms)
        all(isfinite, atoms[i].position) || throw(ArgumentError(@msg("analysis: atom $i has a position that is not finite")))
    end
    bl = isnothing(bonds) ? _default_bonds(atoms) : _checked_bonds(bonds, atoms)
    n = length(atoms)
    start, nbr = _neighbors(bl, n)
    d, queue = zeros(Int, n), zeros(Int, n)
    paths, path = Vector{Int}[], Int[]
    for (u, v) in bl
        # A bond of an atom without another neighbor is in no ring.
        (start[u + 1] - start[u] > 1 && start[v + 1] - start[v] > 1) || continue
        _distances!(d, queue, start, nbr, u, v, 7) < 0 || _shortest_paths(paths, start, nbr, d, v, path)
    end
    rings = _drop_repeats(sort!(map(_canonical_ring, paths)))
    out = RingHOMA{T}[]
    deltas = zeros(T, 8)
    for ring in rings
        m = length(ring)
        ok = true
        for k in 1:m
            a = atoms[ring[k]]
            b = atoms[ring[mod1(k + 1, m)]]
            ropt, alpha = _homa_parameters(a.Z, b.Z)
            alpha > 0 || (ok = false; break)
            deltas[k] = sqrt(T(alpha)) * (T(ropt) - norm(a.position - b.position) * T(BOHR_TO_ANGSTROM))
        end
        if ok
            mean = zero(T)
            for k in 1:m
                mean += deltas[k] / m
            end
            geo = zero(T)
            for k in 1:m
                geo += (deltas[k] - mean)^2 / m
            end
            push!(out, RingHOMA{T}(ring, 1 - mean^2 - geo, mean^2, geo, true))
        else
            push!(out, RingHOMA{T}(ring, T(NaN), T(NaN), T(NaN), false))
        end
    end
    return out
end

# Neighboring orbitals count as degenerate when their energies differ by at most this fraction of the HOMO-LUMO gap
# (J. I. Martínez-Araya, Front. Chem. 10, 869110 (2022), doi:10.3389/fchem.2022.869110, the text on eqs. (1) to (3)).
const DEGENERACY = 0.02

"""
    DualDescriptor{T, G}

What [`dual_descriptor`](@ref) returns: the `grid` and, with one value per grid point, the Fukui functions `f_plus` (f⁺) and
`f_minus` (f⁻) and their difference `delta`, the dual descriptor. Atomic units.
"""
struct DualDescriptor{T <: AbstractFloat, G <: AbstractFloat}
    grid::CubeGrid{G}
    f_plus::Vector{T}
    f_minus::Vector{T}
    delta::Vector{T}
end

# The coefficients of the HOMO and of the LUMO of a closed shell, each with the orbitals degenerate with it as columns.
_frontier_orbitals(::SCFResult{R, 2}, ::BasisSet) where {R} =
    throw(ArgumentError("analysis: the Fukui functions of the frontier orbitals are defined here for a closed shell only, but the result has α and β densities"))
function _frontier_orbitals(scf::SCFResult{R, 1, T}, bs::BasisSet{T}) where {R, T}
    C, energies, occupations = scf.mo_coefficients[1], scf.mo_energies[1], scf.occupations[1]
    size(C, 1) == bs.nao ||
        throw(DimensionMismatch(@msg("analysis: the orbitals have $(size(C, 1)) coefficients, but the basis has $(bs.nao) functions")))
    homo = count(>(1), occupations)
    for (k, n) in pairs(occupations)
        abs(n - (k <= homo ? 2 : 0)) <= 2 * sqrt(eps(T)) ||
            throw(ArgumentError(@msg("analysis: the Fukui functions need orbitals that are full up to the HOMO and empty above it, but orbital $k holds $(Float64(n)) electrons")))
    end
    homo >= 1 || throw(ArgumentError("analysis: the Fukui function f⁻ needs an occupied orbital"))
    homo < length(energies) || throw(ArgumentError("analysis: the Fukui function f⁺ needs a virtual orbital, but the basis has none"))
    gap = energies[homo + 1] - energies[homo]
    gap > 0 || throw(ArgumentError(@msg("analysis: the Fukui functions need a LUMO above the HOMO, but the gap is $(Float64(gap)) hartree")))
    lowest, highest = homo, homo + 1
    while lowest > 1 && energies[lowest] - energies[lowest - 1] <= T(DEGENERACY) * gap
        lowest -= 1
    end
    while highest < length(energies) && energies[highest + 1] - energies[highest] <= T(DEGENERACY) * gap
        highest += 1
    end
    return C[:, lowest:homo], C[:, (homo + 1):highest]
end

# Σ_μk L[μ, k] R[μ, k] over the functions μ of each atom, divided by the number of orbitals k.
function _atom_shares(L::Matrix{T}, R::Matrix{T}, bs::BasisSet, natoms::Int) where {T}
    share = zeros(T, natoms)
    for k in axes(L, 2), s in bs.shells, μ in ao_range(s)
        share[s.atom] += L[μ, k] * R[μ, k]
    end
    share ./= size(L, 2)
    all(isfinite, share) || throw(NumericalError("analysis: the condensed Fukui indices are not finite"))
    return share
end

"""
    condensed_fukui(scf::SCFResult, S, bs, mol; scheme = :mulliken) -> (; f_plus, f_minus, delta)

The Fukui functions of the frontier orbitals of a closed shell condensed to the atoms of `mol`, one value per atom: the
share of each atom in the LUMO, `f_plus`, and in the HOMO, `f_minus`, and their difference `delta`, the condensed dual
descriptor. `S` is the overlap matrix of the basis `bs`. The share of atom A in the orbital c is the sum over its functions
`Σ_{μ ∈ A} c_μ (S c)_μ` for `scheme = :mulliken`, as in the oracle (`src/analysis/dual_descriptor.rs:139-157` at commit 8871d5f1),
and `Σ_{μ ∈ A} (S^{1/2} c)_μ²` for `scheme = :lowdin`. A Mulliken share can be negative.

`f_plus` and `f_minus` each add up to 1 and `delta` to 0; a ghost atom has the share of its functions. Degenerate frontier
orbitals are averaged, as in [`dual_descriptor`](@ref).

Throws an `ArgumentError` for another `scheme`, a `DimensionMismatch` for an `S` or a `mol` that does not belong to `bs`, a
`NumericalError` for shares that are not finite, the errors of [`dual_descriptor`](@ref) for the orbitals and, for
`:lowdin`, those of [`lowdin_orthogonalizer!`](@ref QuantumEngine.SCF.lowdin_orthogonalizer!).
"""
function condensed_fukui(
        scf::SCFResult, S::AbstractMatrix, bs::BasisSet{T}, mol::Molecule; scheme::Symbol = :mulliken,
    ) where {T <: AbstractFloat}
    scheme in (:mulliken, :lowdin) ||
        throw(ArgumentError(@msg("analysis: the scheme of the condensed Fukui indices is :mulliken or :lowdin, got :$(String(scheme))")))
    Base.require_one_based_indexing(mol.atoms)
    _check_atoms(bs, length(mol.atoms), "molecule")
    overlap = _density_matrix(S, bs, "overlap matrix")
    homo, lumo = _frontier_orbitals(scf, bs)
    natoms = length(mol.atoms)
    if scheme === :mulliken
        f_plus = _atom_shares(lumo, overlap * lumo, bs, natoms)
        f_minus = _atom_shares(homo, overlap * homo, bs, natoms)
    else
        root = similar(overlap)
        lowdin_orthogonalizer!(similar(overlap), root, overlap, EigenWorkspace{T}(bs.nao))
        plus, minus = root * lumo, root * homo
        f_plus = _atom_shares(plus, plus, bs, natoms)
        f_minus = _atom_shares(minus, minus, bs, natoms)
    end
    return (; f_plus, f_minus, delta = f_plus - f_minus)
end

"""
    dual_descriptor(scf::SCFResult, bs, grid::CubeGrid; nworkers = 1, memory_limit_bytes = 2^31) -> DualDescriptor

The dual descriptor of a closed shell on `grid` in the approximation of the frontier molecular orbitals,

    Δf(r) = f⁺(r) − f⁻(r) = |φ_LUMO(r)|² − |φ_HOMO(r)|²

It is positive where a nucleophile attacks and negative where an electrophile does. For degenerate orbitals `|φ|²` is the mean
over the set, so the result does not depend on the arbitrary choice of orbitals inside it (J. I. Martínez-Araya, Front.
Chem. 10, 869110 (2022), eq. (6), with a doubly degenerate HOMO). A set is grown from the HOMO downward and from the LUMO
upward, as long as the next orbital differs in energy from its neighbor by at most 2% of the HOMO-LUMO gap: the
criterion of that paper, whose author bases it on experience. The convergence of the orbitals and
rounded coordinates split orbitals that are degenerate by symmetry by much less (7e-7 of a gap of 0.55 hartree for benzene). The
criterion also joins orbitals that are only nearly degenerate.

f⁺ and f⁻ are not negative and integrate to 1, and Δf to 0, up to the density outside the grid and the error of its spacing. The
points are evaluated as by [`evaluate_density`](@ref), so the result is identical (`==`) for every number of workers. The
result holds 3 values per point, checked against `memory_limit_bytes` before they are allocated. The oracle takes a margin of
4.0 bohr for this analysis (`src/analysis/dual_descriptor.rs:221` at commit 8871d5f1), `cube_grid(mol; resolution, margin = 4.0)`; the default of
[`cube_grid`](@ref) is 4.5.

Throws an `ArgumentError` for a result with α and β densities (the formula has one HOMO and one LUMO for both spins), for orbitals
that are not full up to the HOMO and empty above it, for a basis without a virtual orbital, for a LUMO that is not above
the HOMO, and for a grid above the limit; and a `DimensionMismatch` for a result in another basis.
"""
function dual_descriptor(
        scf::SCFResult, bs::BasisSet{T}, grid::CubeGrid{G}; nworkers::Integer = 1, memory_limit_bytes::Integer = 2^31,
    ) where {T <: AbstractFloat, G}
    homo, lumo = _frontier_orbitals(scf, bs)
    _check_memory(grid, 3, sizeof(T), memory_limit_bytes)
    mean_density(C) = C * transpose(C) ./ size(C, 2)
    f_plus, f_minus = evaluate_density((mean_density(lumo), mean_density(homo)), bs, grid; nworkers, memory_limit_bytes).rho
    return DualDescriptor{T, G}(grid, f_plus, f_minus, f_plus - f_minus)
end

"""
    write_dual_files(dir::AbstractString, result::DualDescriptor, mol::Molecule)

Write `dual_descriptor.cube` (Δf), `fukui_plus.cube` (f⁺) and `fukui_minus.cube` (f⁻) into the existing directory `dir`, Gaussian
cube files ([`write_cube`](@ref)) with the names and titles of the oracle (`src/analysis/dual_descriptor.rs:44-97` and `:325` at
commit 8871d5f1). Throws a `SystemError` when a file cannot be written.
"""
function write_dual_files(dir::AbstractString, result::DualDescriptor, mol::Molecule)
    write_cube(
        joinpath(dir, "dual_descriptor.cube"), mol, result.grid, result.delta; title = "Tognetti-Joubert Dual Descriptor Delta f(r)",
        subtitle = "> 0 (Blue): Electrophilic Site | < 0 (Red): Nucleophilic Site",
    )
    write_cube(
        joinpath(dir, "fukui_plus.cube"), mol, result.grid, result.f_plus; title = "Electrophilic Fukui Function f+(r) [LUMO Density]",
        subtitle = "Propensity for nucleophilic attack",
    )
    write_cube(
        joinpath(dir, "fukui_minus.cube"), mol, result.grid, result.f_minus; title = "Nucleophilic Fukui Function f-(r) [HOMO Density]",
        subtitle = "Propensity for electrophilic attack",
    )
    return nothing
end
