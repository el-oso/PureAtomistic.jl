# The partition of a grid into the basins of a field, the integrals of the density over the basins of the
# atoms, and the localization and delocalization indices between them.

# Points of lower density belong to no atom.
const BASIN_RHO = 1.0e-6
# A point is a maximum when no neighbor is higher by more than this fraction of its value.
const MAXIMUM_TOLERANCE = 1.0e-10
# The partial sums of the basin overlaps. Their number is fixed, so that the order of the additions, and
# with it the rounding, does not depend on the number of workers.
const OVERLAP_LANES = 8

# The search for the maximum above every point `i` with `inside[i]`. `target[i]` becomes that maximum for the
# near-grid method (`near`), and the highest neighbor, or `i` itself at a maximum, for the other one.
struct _PartitionJob{T <: AbstractFloat}
    field::Vector{T}
    inside::Vector{Bool}
    n::NTuple{3, Int}
    step::SVector{3, T}
    near::Bool
    ismax::Vector{Bool}
    target::Vector{Int}
    nworkers::Int
end

# Chunk `c`: the blocks `c, c + nworkers, …` of 256 points. The near-grid method marks the maxima in phase 1
# and follows a trajectory from each point in phase 2. A point writes its own entries only, and reads none
# that its phase writes, so the results do not depend on the number of workers.
function chunk!(job::_PartitionJob, phase::Int, c::Int)
    n = length(job.field)
    for k in c:job.nworkers:cld(n, BLOCK_POINTS), i in ((k - 1) * BLOCK_POINTS + 1):min(k * BLOCK_POINTS, n)
        job.inside[i] || continue
        if phase == 2
            job.target[i] = _climb(job, i)
        elseif job.near
            job.ismax[i] = _is_maximum(job, i)
        else
            job.target[i] = _highest_neighbor(job, i)
        end
    end
    return nothing
end

# The zero-based indices along x, y and z of point `i`, and the number of the point `x`.
function _grid_indices(n::NTuple{3, Int}, i::Int)
    ixy, iz = divrem(i - 1, n[3])
    ix, iy = divrem(ixy, n[2])
    return SVector(ix, iy, iz)
end
_grid_number(n::NTuple{3, Int}, x::SVector{3, Int}) = (x[1] * n[2] + x[2]) * n[3] + x[3] + 1

# The index `x` with those next to it on an axis of `n` points.
_around(x::Int, n::Int) = max(x - 1, 0):min(x + 1, n - 1)

# The highest of point `i` and its neighbors that take part, x slowest; the first of equal ones, and `i` when
# none is higher.
function _highest_neighbor(job::_PartitionJob, i::Int)
    f, n = job.field, job.n
    x = _grid_indices(n, i)
    best = i
    for a in _around(x[1], n[1]), b in _around(x[2], n[2]), c in _around(x[3], n[3])
        q = _grid_number(n, SVector(a, b, c))
        f[q] > f[best] && job.inside[q] && (best = q)
    end
    return best
end

function _is_maximum(job::_PartitionJob{T}, i::Int) where {T}
    f = job.field
    return f[_highest_neighbor(job, i)] <= f[i] + T(MAXIMUM_TOLERANCE) * abs(f[i])
end

# The neighbor in the direction of the largest slope Δf/|Δr|. Point `i` has a higher neighbor, and every
# point this returns is higher, also when a slope underflows to 0.
function _steepest_neighbor(job::_PartitionJob{T}, i::Int) where {T}
    f, n = job.field, job.n
    x = _grid_indices(n, i)
    best, slope = i, zero(T)
    for a in _around(x[1], n[1]), b in _around(x[2], n[2]), c in _around(x[3], n[3])
        y = SVector(a, b, c)
        q = _grid_number(n, y)
        (f[q] > f[i] && job.inside[q]) || continue
        s = (f[q] - f[i]) / norm((y - x) .* job.step)
        (best == i || s > slope) && ((best, slope) = (q, s))
    end
    return best
end

# The derivative of the field along axis `k` at the point `x`: the central difference, the one-sided one at
# the edge of the grid, and 0 along an axis of one point.
function _difference(job::_PartitionJob{T}, x::SVector{3, Int}, k::Int) where {T}
    r = _around(x[k], job.n[k])
    lo, hi = first(r), last(r)
    lo == hi && return zero(T)
    return (job.field[_grid_number(job.n, setindex(x, hi, k))] - job.field[_grid_number(job.n, setindex(x, lo, k))]) / ((hi - lo) * job.step[k])
end

# The step along the gradient at `x` in units of the spacings: its largest component is ±1. Zero when the
# gradient vanishes or overflows.
function _gradient_step(job::_PartitionJob{T}, x::SVector{3, Int}) where {T}
    s = SVector{3, T}(_difference(job, x, 1), _difference(job, x, 2), _difference(job, x, 3)) ./ job.step
    m = maximum(abs, s)
    return 0 < m < T(Inf) ? s / m : zero(s)
end

# The nearest integers; every component is below 2 in absolute value.
_nearest(s::SVector{3}) = unsafe_trunc.(Int, round.(s))

# The maximum that the near-grid trajectory from point `i` reaches. Every move goes to a higher point, so a
# trajectory visits no point twice and ends, whatever the field.
function _climb(job::_PartitionJob{T}, i::Int) where {T}
    f, n = job.field, job.n
    x = _grid_indices(n, i)
    # From the grid point to the trajectory, in units of the spacings.
    correction = zero(SVector{3, T})
    while !job.ismax[i]
        s = _gradient_step(job, x)
        move = _nearest(s)
        off = correction + (s - move)
        back = _nearest(off)
        y = x + move + back
        j = all(y .>= 0) && all(y .< SVector(n)) ? _grid_number(n, y) : i
        if f[j] > f[i] && job.inside[j]
            i, x, correction = j, y, off - back
        else
            i = _steepest_neighbor(job, i)
            x, correction = _grid_indices(n, i), zero(correction)
        end
    end
    return i
end

# Replaces every entry of `next`, which points to a higher point or to itself, by the end of its chain.
function _follow_chains!(next::Vector{Int}, inside::Vector{Bool})
    for i in eachindex(next, inside)
        inside[i] || continue
        top = i
        while next[top] != top
            top = next[top]
        end
        q = i
        while q != top
            next[q], q = top, next[q]
        end
    end
    return nothing
end

# `v` as a `Vector{T}` with one entry per point of `grid`.
function _on_grid(::Type{T}, v::AbstractVector, grid::CubeGrid, what::String) where {T}
    length(v) == length(grid) ||
        throw(DimensionMismatch(@msg("analysis: the $what has $(length(v)) entries, but the grid has $(length(grid)) points")))
    return v isa Vector{T} ? v : copyto!(Vector{T}(undef, length(v)), v)
end

"""
    grid_partition(field, grid::CubeGrid, method::Symbol; mask, nworkers = 1) -> (labels, maxima)

The partition of the points of `grid` into the basins of the maxima of any `field`, one value per point in
the order of [`CubeGrid`](@ref). `mask` says which points take part, one `Bool` per point. `maxima` are the
numbers of the points that are maxima, ascending, and `labels` holds for each point the position in `maxima`
of the one its ascent ends at, or 0 for a point outside the mask. An ascent never leaves the mask, and a
point is a maximum among the points of the mask.

`method = :near_grid` is the method of W. Tang, E. Sanville and G. Henkelman, J. Phys.: Condens. Matter 21,
084204 (2009), section 2.3. A trajectory follows the gradient from grid point to grid point: the step along
the gradient that covers at most one spacing on every axis (eqs. (4) to (6)) is rounded to the grid, and the
rounding errors add up in a correction vector (eq. (7)), of which a component above half a spacing gives one more
step along its axis. It differs from the paper in three ways:

- the correction step is taken together with the grid step, so a move covers up to two spacings;
- a move that does not go uphill, or leaves the grid or the mask, is replaced by a step to the neighbor with
  the largest `Δf/|Δr|` (eq. (1)), and the correction starts again from 0;
- every point follows its own trajectory to a maximum, instead of ending at points already assigned with a
  refinement of the boundary afterwards.

The gradient is the central difference, also from points outside the mask; at the edge of the grid it is the
one-sided difference. A maximum has no neighbor (of 26) that is higher by more than $(MAXIMUM_TOLERANCE) of its value.

`method = :grid_bader` moves to the highest of the 26 neighbors, without dividing by the distance, the first
in the order of the grid among equal ones; a maximum has no higher neighbor. Its basins follow the directions of the grid,
an error that a finer grid does not remove.

Every move goes to a higher point, so every ascent ends. In a region where the field is constant every point
is a maximum of its own, and in one that is constant up to rounding so are the maxima of the rounding errors.
The result is identical (`==`) for every number of workers. Memory: 14 bytes per point beside `field`, and 8
per maximum.

Throws a `DimensionMismatch` for a `field` or `mask` of another length, and an `ArgumentError` for a field
that is not finite, another `method` or `nworkers` below 1.
"""
function grid_partition(field::AbstractVector{T}, grid::CubeGrid, method::Symbol; mask::AbstractVector{Bool}, nworkers::Integer = 1) where {T <: AbstractFloat}
    method in (:near_grid, :grid_bader) ||
        throw(ArgumentError(@msg("analysis: the partition method must be :near_grid or :grid_bader, got :$(String(method))")))
    _check_workers(nworkers)
    f = _on_grid(T, field, grid, "field")
    inside = _on_grid(Bool, mask, grid, "mask")
    all(isfinite, f) || throw(ArgumentError("analysis: the field of a partition must be finite"))
    near, nw = method === :near_grid, Int(nworkers)
    job = _PartitionJob{T}(f, inside, grid.n, grid.step, near, zeros(Bool, near ? length(f) : 0), zeros(Int, length(f)), nw)
    _run_job(job, nw, near ? 2 : 1)
    target = job.target
    near || _follow_chains!(target, inside)
    labels, maxima = zeros(Int32, length(f)), Int[]
    for i in eachindex(target)
        target[i] == i || continue
        push!(maxima, i)
        labels[i] = length(maxima)
    end
    for i in eachindex(target)
        inside[i] && (labels[i] = labels[target[i]])
    end
    return (; labels, maxima)
end

"""
    BasinPartition{T}

The grid-based Bader partition of a molecule, from [`basins`](@ref): `labels`, the index of the atom that
each grid point belongs to, 0 for a point of density below $(BASIN_RHO); the `grid`; the `method`; and
`natoms`, the number of atoms of the molecule. Throws a `DimensionMismatch` for labels that are not one per grid point.
"""
struct BasinPartition{T <: AbstractFloat}
    labels::Vector{Int32}
    grid::CubeGrid{T}
    method::Symbol
    natoms::Int
    function BasinPartition{T}(labels, grid, method, natoms) where {T}
        length(labels) == length(grid) ||
            throw(DimensionMismatch(@msg("analysis: a partition needs one label per grid point, got $(length(labels)) for $(length(grid)) points")))
        return new{T}(labels, grid, method, natoms)
    end
end

"""
    basins(rho, grid::CubeGrid, mol::Molecule; method = :near_grid, nworkers = 1) -> BasinPartition

The grid-based Bader partition: every point of `grid` where the total density `rho`, one value per point, is at least
$(BASIN_RHO) belongs to the nucleus nearest to the maximum that its ascent reaches. For two spin densities `rho` is their sum. `method` is
one of [`grid_partition`](@ref): the default `:near_grid`, or `:grid_bader`, whose basins depend on the
orientation of the molecule in the grid.

A ghost atom is no nucleus and gets no point. An atom that no point belongs to, for example because the grid
is too coarse, is no error: its integrals are 0. The memory and the errors are those of `grid_partition`, with an
`ArgumentError` for a molecule without nuclei.
"""
function basins(rho::AbstractVector{T}, grid::CubeGrid{G}, mol::Molecule; method::Symbol = :near_grid, nworkers::Integer = 1) where {T <: AbstractFloat, G}
    any(a -> !a.ghost, mol.atoms) || throw(ArgumentError("analysis: a partition into atoms needs a molecule with at least one nucleus"))
    f = _on_grid(T, rho, grid, "density")
    labels, maxima = grid_partition(f, grid, method; mask = Bool[x >= T(BASIN_RHO) for x in f], nworkers)
    atoms = Int32[_nearest_atom(mol, gridpoint(grid, i))[1] for i in maxima]
    for i in eachindex(labels)
        labels[i] > 0 && (labels[i] = atoms[labels[i]])
    end
    return BasinPartition{G}(labels, grid, method, length(mol.atoms))
end

"""
    BasinProperties{T}

The integrals of the density ρ over the basin of one atom, in atomic units:

- `population`, ∫ρ, and `charge`, the atomic number minus it;
- `volume`, and the volumes `volume_001` and `volume_002` where ρ ≥ 0.001 and ρ ≥ 0.002;
- `dipole`, `-∫ r ρ`, and `quadrupole`, `-∫ (3 r rᵀ - r² 1) ρ` (traceless), with `r` from the nucleus;
- `kinetic`, ∫τ, and `energy`, its negative: the energy of the atom by the virial theorem, not scaled by the
  virial ratio of the molecule;
- `entropy`, `-∫ ρ ln ρ`.
"""
struct BasinProperties{T <: AbstractFloat}
    population::T
    charge::T
    volume::T
    volume_001::T
    volume_002::T
    dipole::SVector{3, T}
    quadrupole::SMatrix{3, 3, T, 9}
    kinetic::T
    energy::T
    entropy::T
end

"""
    basin_properties(fields::DensityFields, partition::BasinPartition, mol::Molecule) -> Vector{BasinProperties}

The [`BasinProperties`](@ref) of every atom of `mol`, in its order, as sums over the grid points of `partition`.
`fields` is the density that was partitioned, on the same grid, from [`evaluate_density`](@ref) with
`tau = true`; two spin densities are added. An atom without a grid point, as every
ghost atom, has integrals of 0. The charge is the full atomic number minus the population, also for an atom whose core
electrons are replaced by an effective core potential. The sums are formed in `Float64` or higher precision.

Throws an `ArgumentError` for fields without τ, or whose density is not the partitioned
one (a point of the partition is assigned exactly where ρ ≥ $(BASIN_RHO)), and a `DimensionMismatch` for fields on
another number of points or a molecule with another number of atoms.
"""
function basin_properties(fields::DensityFields{T}, partition::BasinPartition, mol::Molecule) where {T}
    labels, grid, natoms = partition.labels, partition.grid, partition.natoms
    length(mol.atoms) == natoms ||
        throw(DimensionMismatch(@msg("analysis: the partition is one into $natoms atoms, but the molecule has $(length(mol.atoms))")))
    length(fields.rho[1]) == length(labels) ||
        throw(DimensionMismatch(@msg("analysis: the density has $(length(fields.rho[1])) points, but the partition has $(length(labels))")))
    length(fields.tau[1]) == length(labels) ||
        throw(ArgumentError("analysis: the basin properties need the kinetic-energy density (tau = true)"))
    S = promote_type(T, Float64)
    # One column per atom: ∫ρ, the three volumes, ∫rρ (3), ∫r rᵀρ (xx, xy, xz, yy, yz, zz), ∫τ, ∫ρ ln ρ.
    sums = zeros(S, 15, natoms)
    slack = sqrt(eps(T))
    for i in eachindex(labels)
        a = Int(labels[i])
        ρ = _spin_sum(fields.rho, i)
        # The threshold holds up to the rounding of a sum of spin densities.
        (a == 0 ? ρ <= T(BASIN_RHO) * (1 + slack) : ρ >= T(BASIN_RHO) * (1 - slack)) ||
            throw(ArgumentError(@msg("analysis: the density $(Float64(ρ)) at grid point $i is not the one that was partitioned")))
        a == 0 && continue
        r = SVector{3, S}(gridpoint(grid, i)) - SVector{3, S}(mol.atoms[a].position)
        sums[1, a] += ρ
        sums[2, a] += 1
        sums[3, a] += ρ >= T(0.001)
        sums[4, a] += ρ >= T(0.002)
        for k in 1:3
            sums[4 + k, a] += r[k] * ρ
        end
        for (k, (c, d)) in enumerate(((1, 1), (1, 2), (1, 3), (2, 2), (2, 3), (3, 3)))
            sums[7 + k, a] += r[c] * r[d] * ρ
        end
        sums[14, a] += _spin_sum(fields.tau, i)
        sums[15, a] += ρ * log(S(ρ))
    end
    dv = prod(SVector{3, S}(grid.step))
    return [_basin_properties(T, view(sums, :, a) .* dv, mol.atoms[a].Z) for a in 1:natoms]
end

# The sum over the spins at point `i`.
_spin_sum(v::NTuple{1, Vector}, i::Int) = v[1][i]
_spin_sum(v::NTuple{2, Vector}, i::Int) = v[1][i] + v[2][i]

# The properties of an atom of number `Z` from its integrals `v`.
function _basin_properties(::Type{T}, v::Vector{S}, Z::Int) where {T, S}
    second = SMatrix{3, 3, S, 9}(v[8], v[9], v[10], v[9], v[11], v[12], v[10], v[12], v[13])
    trace = v[8] + v[11] + v[13]
    quadrupole = SMatrix{3, 3, S, 9}(trace, 0, 0, 0, trace, 0, 0, 0, trace) - 3 * second
    return BasinProperties{T}(v[1], Z - v[1], v[2], v[3], v[4], -SVector{3, S}(v[5], v[6], v[7]), quadrupole, v[14], -v[14], -v[15])
end

# The buffers of one worker: the AOs of a block, those of one basin in it, and their product.
struct _OverlapWorker{T <: AbstractFloat}
    density::_DensityWorker{T}
    aos::Matrix{T}
    product::Matrix{T}
end

_OverlapWorker{T}(bs::BasisSet) where {T} = _OverlapWorker{T}(_DensityWorker{T}(bs, 0), zeros(T, bs.nao, BLOCK_POINTS), zeros(T, bs.nao, bs.nao))

# `sums[:, :, a, lane]` collects Σ φ φᵀ over the points of atom `a` in the blocks `lane, lane + OVERLAP_LANES, …`.
struct _OverlapJob{T <: AbstractFloat, G <: AbstractFloat}
    bs::BasisSet{T}
    extents::Vector{T}
    partition::BasinPartition{G}
    sums::Array{T, 4}
    workers::Vector{_OverlapWorker{T}}
end

function chunk!(job::_OverlapJob, ::Int, c::Int)
    for lane in c:length(job.workers):OVERLAP_LANES, k in lane:OVERLAP_LANES:_nblocks(job.partition.grid)
        _add_overlaps!(job, job.workers[c], lane, k)
    end
    return nothing
end

# Adds the products of block `k`: one for each atom with points in it.
function _add_overlaps!(job::_OverlapJob, w::_OverlapWorker, lane::Int, k::Int)
    labels, index, b = job.partition.labels, w.density.index, w.density.batch
    m = _fill_block!(w.density.points, index, job.partition.grid, k)
    lo, hi = extrema(p -> Int(labels[index[p]]), 1:m)
    hi == 0 && return nothing
    _block_aos!(w.density, job.bs, job.extents, m)
    n = b.nφ
    for a in max(lo, 1):hi
        q = 0
        for p in 1:m
            labels[index[p]] == a || continue
            q += 1
            for μ in 1:n
                w.aos[μ, q] = b.φ[μ, p]
            end
        end
        q == 0 && continue
        φ = view(w.aos, 1:n, 1:q)
        mul!(view(w.product, 1:n, 1:n), φ, transpose(φ))
        for j in 1:n, i in 1:n
            job.sums[b.idx[i], b.idx[j], a, lane] += w.product[i, j]
        end
    end
    return nothing
end

function _check_basis_atoms(bs::BasisSet, partition::BasinPartition)
    all(s -> s.atom <= partition.natoms, bs.shells) ||
        throw(DimensionMismatch(@msg("analysis: the partition is one into $(partition.natoms) atoms, but the basis has functions on more")))
    return nothing
end

# The overlaps ∫ φ_μ φ_ν over the basin of each atom, `nao × nao × natoms`.
function _basin_overlaps(bs::BasisSet{T}, partition::BasinPartition{G}, nworkers::Int) where {T, G}
    sums = zeros(T, bs.nao, bs.nao, partition.natoms, OVERLAP_LANES)
    nw = min(nworkers, OVERLAP_LANES)
    _run_job(_OverlapJob{T, G}(bs, shell_extents(bs), partition, sums, [_OverlapWorker{T}(bs) for _ in 1:nw]), nw)
    S = sums[:, :, :, 1]
    for lane in 2:OVERLAP_LANES
        S .+= view(sums, :, :, :, lane)
    end
    S .*= T(prod(partition.grid.step))
    return S
end

# tr(A B).
function _trace_product(A::AbstractMatrix{T}, B::AbstractMatrix{T}) where {T}
    s = zero(T)
    for j in axes(A, 2), i in axes(A, 1)
        s += A[i, j] * B[j, i]
    end
    return s
end

"""
    delocalization_indices(scf::SCFResult, bs, partition::BasinPartition; nworkers = 1,
                           memory_limit_bytes = 2^31) -> (; lambda, delta)

The localization index of every atom, `λ(A) = Σ_σ tr(P_σ S_A P_σ S_A)`, and the delocalization indices
`δ(A, B) = 2 Σ_σ tr(P_σ S_A P_σ S_B)`, a symmetric matrix, whose diagonal is `2 λ(A)`. `P_σ` are the spin density matrices of
`scf` over the AOs of `bs` (each half of the density of a closed shell), and `S_A` is the overlap of the AOs integrated over the
points of atom A in `partition`, the partition of the density of `scf`. For a density of one determinant `λ(A) + ½ Σ_{B≠A} δ(A, B)` is the
population of A, up to the error of the integration on the grid. An atom without a grid point has indices of 0.

`S_A` is summed over blocks of at most $(BLOCK_POINTS) points, one matrix product per block and atom, on up to
$(OVERLAP_LANES) of `nworkers` threads; the result is identical (`==`) for every number of workers.

Memory: `$(OVERLAP_LANES + 2) natoms nao²` values, checked against `memory_limit_bytes`. Each worker holds the AOs of one
block, never those of the whole grid: about `2 nao² + 3 nao $(BLOCK_POINTS)` values, outside that check.

Throws an `ArgumentError` above the memory limit or for `nworkers` below 1, and a `DimensionMismatch` when the density
matrices of `scf` are not `nao × nao` or a shell of `bs` is on an atom beyond the atoms of `partition`. Nothing else is
checked: a `scf`, `bs` or `partition` of another molecule or geometry that passes gives wrong indices.
"""
function delocalization_indices(
        scf::SCFResult{R, N}, bs::BasisSet{T}, partition::BasinPartition; nworkers::Integer = 1, memory_limit_bytes::Integer = 2^31,
    ) where {R, N, T <: AbstractFloat}
    _check_workers(nworkers)
    natoms, nao = partition.natoms, bs.nao
    _check_basis_atoms(bs, partition)
    P = map(p -> _density_matrix(p, bs), scf.density)
    need = Int128(OVERLAP_LANES + 2) * natoms * nao^2 * sizeof(T)
    need <= memory_limit_bytes ||
        throw(ArgumentError(@msg("analysis: the overlaps of $nao AOs over $natoms atoms need $need bytes, above memory_limit_bytes = $memory_limit_bytes")))
    S = _basin_overlaps(bs, partition, Int(nworkers))
    traces = zeros(T, natoms, natoms)
    PS = similar(S)
    for p in P
        for a in 1:natoms
            mul!(view(PS, :, :, a), p, view(S, :, :, a))
        end
        for b in 1:natoms, a in 1:b
            traces[a, b] += _trace_product(view(PS, :, :, a), view(PS, :, :, b))
        end
    end
    # Each spin of a closed shell has half of the density: 2 (½)² of the trace with the total one.
    N == 1 && (traces ./= 2)
    delta = T[2 * traces[min(a, b), max(a, b)] for a in 1:natoms, b in 1:natoms]
    return (; lambda = T[traces[a, a] for a in 1:natoms], delta)
end

# The buffers of one worker: the points of a block of the grid, and up to `BLOCK_POINTS` face centers with the axis
# each face is perpendicular to and the labels of its two sides, 0 for a point of no atom and outside the grid.
struct _FluxWorker{T <: AbstractFloat}
    density::_DensityWorker{T}
    cells::Vector{Int}
    axis::Vector{Int}
    below::Vector{Int}
    above::Vector{Int}
end

_FluxWorker{T}(bs::BasisSet) where {T} =
    _FluxWorker{T}(_DensityWorker{T}(bs, 1), zeros(Int, BLOCK_POINTS), zeros(Int, BLOCK_POINTS), zeros(Int, BLOCK_POINTS), zeros(Int, BLOCK_POINTS))

# `sums[a, lane]` collects -¼ of the outward flux of ∇ρ from atom `a` in the blocks `lane, lane + OVERLAP_LANES, …`.
struct _FluxJob{T <: AbstractFloat, G <: AbstractFloat}
    bs::BasisSet{T}
    extents::Vector{T}
    P::Matrix{T}
    partition::BasinPartition{G}
    sums::Matrix{Float64}
    workers::Vector{_FluxWorker{T}}
end

function chunk!(job::_FluxJob, ::Int, c::Int)
    for lane in c:length(job.workers):OVERLAP_LANES, k in lane:OVERLAP_LANES:_nblocks(job.partition.grid)
        _add_faces!(job, job.workers[c], lane, k)
    end
    return nothing
end

# Adds the faces of the points of block `k` between different labels: the upper face on every axis, and the lower one at the
# edge of the grid. So every face is visited once.
function _add_faces!(job::_FluxJob{T, G}, w::_FluxWorker, lane::Int, k::Int) where {T, G}
    labels, grid = job.partition.labels, job.partition.grid
    points, index = w.density.points, w.density.index
    m = 0
    for p in 1:_fill_block!(points, w.cells, grid, k)
        i = w.cells[p]
        x = _grid_indices(grid.n, i)
        for a in 1:3, side in (-1, 1)
            y = x[a] + side
            inside = 0 <= y < grid.n[a]
            inside && side == -1 && continue
            here = Int(labels[i])
            there = inside ? Int(labels[_grid_number(grid.n, setindex(x, y, a))]) : 0
            here == there && continue
            m += 1
            center = setindex(SVector{3, G}(x), x[a] + G(side) / 2, a)
            _set_point!(points, index, m, i, grid.origin + center .* grid.step)
            w.axis[m] = a
            (w.below[m], w.above[m]) = side == 1 ? (here, there) : (there, here)
            m == BLOCK_POINTS || continue
            _add_flux!(job, w, lane, m)
            m = 0
        end
    end
    m > 0 && _add_flux!(job, w, lane, m)
    return nothing
end

# Adds the flux through the `m` faces of the worker.
function _add_flux!(job::_FluxJob, w::_FluxWorker, lane::Int, m::Int)
    b, h = w.density.batch, job.partition.grid.step
    _block_aos!(w.density, job.bs, job.extents, m)
    density_fields!(w.density.hess, b, job.P, false)
    for p in 1:m
        a = w.axis[p]
        flux = Float64(b.gρ[a, p]) * Float64(h[mod1(a + 1, 3)]) * Float64(h[mod1(a + 2, 3)]) / 4
        w.below[p] > 0 && (job.sums[w.below[p], lane] -= flux)
        w.above[p] > 0 && (job.sums[w.above[p], lane] += flux)
    end
    return nothing
end

"""
    basin_lagrangian(scf::SCFResult, bs, partition::BasinPartition; nworkers = 1, memory_limit_bytes = 2^31) -> Vector
    basin_lagrangian(Ps::NTuple{N, AbstractMatrix}, bs, partition::BasinPartition; …) -> Vector

The Lagrangian `L(A) = -¼ ∫_A ∇²ρ` of the total density over the basin of every atom, in atomic units: a measure of how far the
surface of the basin is from one of zero flux of ∇ρ, on which it is 0. The density is that of `scf`, or of the symmetric density
matrices `Ps` (`N = 1` or 2, which are added) over the AOs of `bs`, and `partition` is its partition.

By Gauss's theorem it is computed as -¼ of the flux of ∇ρ out of the basin, which is the union of the cells of its grid points:
the analytic ∇ρ at the center of every face between two cells of different labels, a point of no atom being one of label 0, and of
every outer face of the grid, times the area of the face. A sum of ∇²ρ over the points instead is dominated by the error at the nucleus:
-4.7 for O in water at 0.15 bohr, where the flux gives -0.015.

The surface of a basin on a grid is a staircase, so `L` is not 0. Compare it between spacings `h`. For a flat dividing
plane `|L|` is bounded by a constant times `h`, but the single values depend on where the plane lies between two planes of
the grid and need not fall steadily: in N2 `L` is linear in the shift of the grid along the axis and passes through 0. An atom without
a grid point has 0.

The points are evaluated in blocks of at most $(BLOCK_POINTS) on up to $(OVERLAP_LANES) of `nworkers` threads; the result is identical
(`==`) for every number of workers. No value is stored per point or per face. Memory: `nao²` values, and in each worker
`nao² + 5 nao $(BLOCK_POINTS)`; `memory_limit_bytes` limits their sum. About 65 kB more per worker do not depend on the size of the
molecule, and are not counted.

Throws an `ArgumentError` above the memory limit, for `nworkers` below 1 or another number of density matrices, and a
`DimensionMismatch` when a density matrix is not `nao × nao` or a shell of `bs` is on an atom beyond the atoms of `partition`.
"""
function basin_lagrangian(
        Ps::NTuple{N, AbstractMatrix}, bs::BasisSet{T}, partition::BasinPartition{G}; nworkers::Integer = 1, memory_limit_bytes::Integer = 2^31,
    ) where {N, T <: AbstractFloat, G}
    _check_workers(nworkers)
    _check_basis_atoms(bs, partition)
    nw = Int(min(nworkers, OVERLAP_LANES))
    need = ((nw + 1) * Int128(bs.nao)^2 + 5 * nw * bs.nao * BLOCK_POINTS) * sizeof(T)
    need <= memory_limit_bytes ||
        throw(ArgumentError(@msg("analysis: the flux of the density of $(bs.nao) AOs on $nw workers needs $need bytes, above memory_limit_bytes = $memory_limit_bytes")))
    sums = zeros(partition.natoms, OVERLAP_LANES)
    job = _FluxJob{T, G}(bs, shell_extents(bs), _total_density_matrix(Ps, bs), partition, sums, [_FluxWorker{T}(bs) for _ in 1:nw])
    _run_job(job, nw)
    return T[sum(view(sums, a, :)) for a in axes(sums, 1)]
end

basin_lagrangian(scf::SCFResult, bs::BasisSet, partition::BasinPartition; nworkers::Integer = 1, memory_limit_bytes::Integer = 2^31) =
    basin_lagrangian(scf.density, bs, partition; nworkers, memory_limit_bytes)
