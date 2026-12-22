# The independent gradient model based on the Hirshfeld partition (IGMH).

"""
    IGMHResult{T, G}

What [`igmh`](@ref) returns, in atomic units:

- the `grid` and, with one value per grid point, the descriptors `delta_g` (δg), `delta_g_inter` (δg between the fragments) and
  `delta_g_intra` (δg within them), and `sign_rho` (sign(λ₂)ρ);
- `fragments`, the atoms of each fragment;
- `atom_pairs`, the symmetric matrix of the pair indices δG between atoms, with zeros on the diagonal.
"""
struct IGMHResult{T <: AbstractFloat, G <: AbstractFloat}
    grid::CubeGrid{G}
    delta_g::Vector{T}
    delta_g_inter::Vector{T}
    delta_g_intra::Vector{T}
    sign_rho::Vector{T}
    fragments::Vector{Vector{Int}}
    atom_pairs::Matrix{T}
end

# The buffers of one worker, for the points of a block.
struct _IGMHWorker{T <: AbstractFloat}
    density::_DensityWorker{T}
    free::FreeAtoms{T}
    w::Matrix{T}
    ∇w::Array{T, 3}
    # Of one point: the slope of every atom (the vector of the method) and its norm, the atoms where it is not zero, the sum of every fragment.
    slopes::Vector{SVector{3, T}}
    norms::Vector{T}
    active::Vector{Int}
    sums::Vector{SVector{3, T}}
end

# `fragment` is the number of the fragment of each atom, 0 for none. `pairs[i, j, lane]`, `i < j`, collects the pair index over the
# points of the blocks `lane, lane + OVERLAP_LANES, …`, so the result does not depend on the number of workers.
struct _IGMHJob{T <: AbstractFloat, G <: AbstractFloat, S <: AbstractFloat}
    bs::BasisSet{T}
    extents::Vector{T}
    P::Matrix{T}
    fragment::Vector{Int}
    result::IGMHResult{T, G}
    pairs::Array{S, 3}
    workers::Vector{_IGMHWorker{T}}
end

function chunk!(job::_IGMHJob, ::Int, c::Int)
    for lane in c:length(job.workers):OVERLAP_LANES, k in lane:OVERLAP_LANES:_nblocks(job.result.grid)
        _igmh_block!(job, job.workers[c], lane, k)
    end
    return nothing
end

function _igmh_block!(job::_IGMHJob{T}, worker::_IGMHWorker{T}, lane::Int, k::Int) where {T}
    d = worker.density
    b, r = d.batch, job.result
    m = _fill_block!(d.points, d.index, r.grid, k)
    _block_aos!(d, job.bs, job.extents, m)
    density_fields!(d.hess, b, job.P, false)
    hirshfeld_weights!(view(worker.w, :, 1:m), view(worker.∇w, :, :, 1:m), worker.free, view(d.points, :, 1:m))
    for p in 1:m
        i = d.index[p]
        ρ, ∇ρ = b.ρ[p], SVector{3, T}(b.gρ[1, p], b.gρ[2, p], b.gρ[3, p])
        λ = _middle_eigenvalue(SVector{6, T}(ntuple(c -> d.hess[c, p], Val(6))))
        r.sign_rho[i] = λ < 0 ? -ρ : ρ
        δg, inter = _igmh_point!(job, worker, lane, p, ρ, ∇ρ)
        r.delta_g[i], r.delta_g_inter[i], r.delta_g_intra[i] = δg, inter, δg - inter
    end
    return nothing
end

# δg and its part between fragments at point `p` of the block; adds the point to the pair indices of `lane`.
function _igmh_point!(job::_IGMHJob{T, G, S}, worker::_IGMHWorker{T}, lane::Int, p::Int, ρ::T, ∇ρ::SVector{3, T}) where {T, G, S}
    (; w, ∇w, slopes, norms, active, sums) = worker
    fill!(sums, zero(SVector{3, T}))
    n, all_atoms, total = 0, zero(T), zero(SVector{3, T})
    for a in eachindex(slopes)
        # The minus is the definition of the method (eq. 2 of the erratum): do not turn it into the plus of the gradient of w ρ.
        x = w[a, p] * ∇ρ - ρ * SVector{3, T}(∇w[1, a, p], ∇w[2, a, p], ∇w[3, a, p])
        slopes[a], norms[a] = x, norm(x)
        all_atoms += norms[a]
        total += x
        iszero(job.fragment[a]) || (sums[job.fragment[a]] += x)
        iszero(norms[a]) || (active[n += 1] = a)
    end
    fragments, joined = zero(T), zero(SVector{3, T})
    for x in sums
        fragments += norm(x)
        joined += x
    end
    for v in 2:n
        j = active[v]
        for u in 1:(v - 1)
            i = active[u]
            job.pairs[i, j, lane] += max(norms[i] + norms[j] - norm(slopes[i] + slopes[j]), zero(T))
        end
    end
    # Each difference is 0 or positive by the triangle inequality, up to rounding.
    inter = max(fragments - norm(joined), zero(T))
    return max(all_atoms - norm(total), inter), inter
end

"""
    igmh(scf::SCFResult, bs, mol, grid::CubeGrid, fragments = <the molecules of mol>;
         nworkers = 1, memory_limit_bytes = 2^31) -> IGMHResult

The independent gradient model based on the Hirshfeld partition of T. Lu and Q. Chen, which shows the regions of interaction. The
equations (P) are those of the authors' preprint of the article (doi:10.26434/chemrxiv-2021-628vh-v2; J. Comput. Chem. 43, 539
(2022)), and (E) those of its erratum (doi:10.26434/chemrxiv-2022-g1m34).

Each atom i has the slope

    sᵢ = wᵢ ∇ρ − ρ ∇wᵢ                                      (E2)

with the Hirshfeld weight `wᵢ` of [`hirshfeld_weights!`](@ref) (P6) and the total density ρ of `scf`. This is not the gradient of the
atom's density `wᵢ ρ`, which has a plus (P7, E1). The article states the plus, but its program and all its results have the minus; the
erratum makes the minus part of the definition, because the variant with the plus shows the interactions worse. That variant is
not offered. The slopes of all atoms add up to ∇ρ with either sign. With the fragments A,

    δg       = Σᵢ |sᵢ| − |Σᵢ sᵢ|                      (P1, P2)
    δg_inter = Σ_A |Σ_{i ∈ A} sᵢ| − |Σ_A Σ_{i ∈ A} sᵢ|    (P3, P4)
    δg_intra = δg − δg_inter                          (P5)

All three are 0 or positive. `δg_inter` shows the interaction between the fragments: it is 0 for one fragment and vanishes between
distant ones. On the axis of a diatomic molecule δg is 0 where the two slopes point the same way and positive where they oppose each other (E6): around
the bond critical point, and weakly in the tail behind an atom (for CO below 0.005, against 0.9 in the bond).
`sign_rho` is ρ with the sign of the middle eigenvalue λ₂ of its second derivatives, as in [`nci`](@ref): negative in
an attractive contact.

`fragments` holds the atoms of each fragment, as vectors of indices. The fragments share no atom, and an atom may be in none; δg
counts it, `δg_inter` does not. By default they are the sets of atoms joined by bonds, pairs closer than 1.3 times the sum of
their covalent radii.

`atom_pairs[i, j]` is the pair index `δG = ∫ (|sᵢ| + |sⱼ| − |sᵢ + sⱼ|)` (P10, P11), the sum over the grid. The paper
takes it for atoms of two fragments; here every pair has one. The sum of row i over the atoms of another fragment is the
atom's share in the interaction with it (P13). The pair indices of two fragments do not add up to the integral of `δg_inter`.

A ghost atom has the slope 0. Everything is analytic and evaluated in blocks of at most $(BLOCK_POINTS) points; the result is
identical (`==`) for every number of workers. The oracle takes a margin of 4.0 bohr for this analysis (`src/analysis/igmh.rs:247` at
commit 8871d5f1), `cube_grid(mol; resolution, margin = 4.0)`; the default of [`cube_grid`](@ref) is 4.5.

Memory: 4 values per grid point, checked against `memory_limit_bytes`, and `$(OVERLAP_LANES) natoms²` values for the pairs, which are not counted. The time grows
with the square of the number of atoms whose density reaches a point.

Throws an `ArgumentError` for a fragment that is empty, names an atom outside the molecule or shares one, for `nworkers` below 1 and
above the memory limit, a `DimensionMismatch` for a density or a molecule that does not belong to `bs`, a `NumericalError` for a
density that is not finite, and the errors of [`FreeAtoms`](@ref).
"""
function igmh(
        scf::SCFResult, bs::BasisSet{T}, mol::Molecule, grid::CubeGrid{G}, fragments::AbstractVector{<:AbstractVector{<:Integer}} = _bonded_fragments(mol.atoms);
        nworkers::Integer = 1, memory_limit_bytes::Integer = 2^31,
    ) where {T <: AbstractFloat, G}
    _check_workers(nworkers)
    P = _total_density_matrix(scf.density, bs)
    natoms, npoints = length(mol.atoms), length(grid)
    sets = Vector{Int}[Vector{Int}(f) for f in fragments]
    fragment = _fragment_numbers(sets, natoms)
    _check_memory(grid, 4, sizeof(T), memory_limit_bytes)
    free = FreeAtoms(mol, bs)
    S = promote_type(T, Float64)
    result = IGMHResult{T, G}(grid, zeros(T, npoints), zeros(T, npoints), zeros(T, npoints), zeros(T, npoints), sets, zeros(T, natoms, natoms))
    nw = min(Int(nworkers), OVERLAP_LANES)
    none = zero(SVector{3, T})
    workers = [
        _IGMHWorker{T}(
            _DensityWorker{T}(bs, 2), _with_own_buffers(free, 1), zeros(T, natoms, BLOCK_POINTS), zeros(T, 3, natoms, BLOCK_POINTS),
            fill(none, natoms), zeros(T, natoms), zeros(Int, natoms), fill(none, length(sets)),
        ) for _ in 1:nw
    ]
    job = _IGMHJob{T, G, S}(bs, shell_extents(bs), P, fragment, result, zeros(S, natoms, natoms, OVERLAP_LANES), workers)
    _run_job(job, nw)
    dv = prod(SVector{3, S}(grid.step))
    for j in 1:natoms, i in 1:(j - 1)
        s = zero(S)
        for lane in 1:OVERLAP_LANES
            s += job.pairs[i, j, lane]
        end
        result.atom_pairs[i, j] = result.atom_pairs[j, i] = s * dv
    end
    all(isfinite, result.delta_g) && all(isfinite, result.sign_rho) || throw(NumericalError("analysis: the density or its derivatives are not finite"))
    return result
end

# The sets of atoms joined by the default bonds, without the ghost atoms, in the order of their first atoms.
function _bonded_fragments(atoms)
    Base.require_one_based_indexing(atoms)
    root = collect(1:length(atoms))
    for (i, j) in _default_bonds(atoms)
        a, b = minmax(root[i], root[j])
        for k in eachindex(root)
            root[k] == b && (root[k] = a)
        end
    end
    sets = Vector{Int}[]
    for a in eachindex(root)
        root[a] == a && !atoms[a].ghost && push!(sets, [k for k in eachindex(root) if root[k] == a])
    end
    return sets
end

# The number of the fragment of each atom, 0 for an atom in none.
function _fragment_numbers(sets::Vector{Vector{Int}}, natoms::Int)
    isempty(sets) && throw(ArgumentError("analysis: the gradient model needs at least one fragment"))
    number = zeros(Int, natoms)
    for (f, set) in pairs(sets)
        isempty(set) && throw(ArgumentError(@msg("analysis: fragment $f has no atom")))
        for a in set
            a in 1:natoms || throw(ArgumentError(@msg("analysis: fragment $f names atom $a, but the molecule has $natoms")))
            iszero(number[a]) || throw(ArgumentError(@msg("analysis: atom $a is in fragment $(number[a]) and again in fragment $f")))
            number[a] = f
        end
    end
    return number
end

# The scatter file lists the points with δg above this value, as the oracle's does.
const IGMH_SCATTER = 0.005

"""
    write_igmh_files(dir::AbstractString, result::IGMHResult, mol::Molecule)

Write the four files of an IGMH analysis into the existing directory `dir`, with the names and the layout of the oracle
(`src/analysis/igmh.rs:64-133` and `:556-557` at commit 8871d5f1): the Gaussian cube files ([`write_cube`](@ref)) `igmh_dg.cube` (δg),
`igmh_dg_inter.cube` (`δg_inter`) and `igmh_sign_rho.cube` (sign(λ₂)ρ), and `igmh_scatter.dat`, two comment lines and a line with
sign(λ₂)ρ, δg and `δg_inter` for every point with δg above $(IGMH_SCATTER), in the order of the grid. Throws a `SystemError` when a file cannot be
written.
"""
function write_igmh_files(dir::AbstractString, result::IGMHResult, mol::Molecule)
    write_cube(
        joinpath(dir, "igmh_dg.cube"), mol, result.grid, result.delta_g; title = "IGMH Total Gradient Difference delta_g(r)",
        subtitle = "Independent Gradient Model based on Hirshfeld partition",
    )
    write_cube(
        joinpath(dir, "igmh_dg_inter.cube"), mol, result.grid, result.delta_g_inter; title = "IGMH Inter-fragment Gradient Difference delta_g_inter(r)",
        subtitle = "Non-covalent intermolecular interaction descriptor",
    )
    write_cube(
        joinpath(dir, "igmh_sign_rho.cube"), mol, result.grid, result.sign_rho; title = "IGMH sign(lambda2)*rho(r) Color Density Field",
        subtitle = "NCI / IGMH Interaction Character Coloring Field",
    )
    open(io -> _write_igmh_scatter(io, result), joinpath(dir, "igmh_scatter.dat"), "w")
    return nothing
end

# The text of `igmh_scatter.dat`, through one buffer that is written out when a further line might not fit.
function _write_igmh_scatter(io::Base.IO, result::IGMHResult)
    write(io, "# IGMH 2D Scatter Data: sign(lambda2)*rho (a.u.) vs delta_g (a.u.)\n")
    write(io, "# Col 1: sign(lambda2)*rho (a.u.)  |  Col 2: delta_g (a.u.)  |  Col 3: delta_g_inter (a.u.)\n")
    text, scratch = Vector{UInt8}(undef, 64 * _SCATTER_LINE), zeros(UInt8, 512)
    pos = 0
    for i in eachindex(result.delta_g)
        result.delta_g[i] > IGMH_SCATTER || continue
        for x in (Float64(result.sign_rho[i]), Float64(result.delta_g[i]), Float64(result.delta_g_inter[i]))
            signbit(x) || (text[pos += 1] = UInt8('+'))
            pos = _put_value!(text, pos, x, scratch, _SCATTER_VALUE, 1)
            text[pos += 1] = UInt8(' ')
            text[pos += 1] = UInt8(' ')
        end
        # The two spaces after the last number make room for the end of the line.
        text[pos -= 1] = UInt8('\n')
        if pos > length(text) - _SCATTER_LINE
            write(io, view(text, 1:pos))
            pos = 0
        end
    end
    write(io, view(text, 1:pos))
    return nothing
end
