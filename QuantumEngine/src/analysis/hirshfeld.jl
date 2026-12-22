# The Hirshfeld partition: the share of each atom in the sum of the free-atom densities.

"""
    FreeAtoms(mol::Molecule, bs::BasisSet{T}; derivatives = 1)

The free-atom densities `ρ⁰_A` of the atoms of `mol`, ready to be evaluated by [`hirshfeld_weights!`](@ref): the neutral,
spherical atoms of [`atomic_densities`](@ref QuantumEngine.SCF.atomic_densities) in the functions of `bs`, whatever the charge
of `mol`. An atom without electrons (a ghost) or without basis functions has no density. It holds the buffers of the
evaluation, so one object serves one task at a time. `derivatives = 0` leaves out what only the gradients of the weights
need.

Throws an `ArgumentError` when no atom has a density and for `derivatives` other than 0 and 1, a `DimensionMismatch` for
a basis with functions on atoms that `mol` does not have, and the errors of `atomic_densities`.
"""
struct FreeAtoms{T <: AbstractFloat}
    natoms::Int
    # One entry per atom with a density: its number, its position, its shells with their extents, and its density matrix.
    atom::Vector{Int}
    center::Vector{SVector{3, T}}
    bases::Vector{BasisSet{T}}
    extents::Vector{Vector{T}}
    P::Vector{Matrix{T}}
    workers::Vector{_DensityWorker{T}}
end

function FreeAtoms(mol::Molecule, bs::BasisSet{T}; derivatives::Integer = 1) where {T <: AbstractFloat}
    derivatives in (0, 1) || throw(ArgumentError(@msg("analysis: the free atoms take derivatives 0 or 1, got $derivatives")))
    _check_atoms(bs, mol)
    f = FreeAtoms{T}(length(mol.atoms), Int[], SVector{3, T}[], BasisSet{T}[], Vector{T}[], Matrix{T}[], _DensityWorker{T}[])
    for (a, P) in pairs(atomic_densities(mol, bs))
        isempty(P) && continue
        own = _atom_basis(bs, a)[1]
        push!(f.atom, a)
        push!(f.center, SVector{3, T}(mol.atoms[a].position))
        push!(f.bases, own)
        push!(f.extents, shell_extents(own))
        push!(f.P, P)
        push!(f.workers, _DensityWorker{T}(own, Int(derivatives)))
    end
    isempty(f.atom) && throw(ArgumentError("analysis: the Hirshfeld weights need an atom with electrons and basis functions"))
    return f
end

# The same atoms with buffers of their own, for another task.
_with_own_buffers(f::FreeAtoms{T}, derivatives::Int) where {T} =
    FreeAtoms{T}(f.natoms, f.atom, f.center, f.bases, f.extents, f.P, [_DensityWorker{T}(b, derivatives) for b in f.bases])

function _check_atoms(bs::BasisSet, mol::Molecule)
    Base.require_one_based_indexing(mol.atoms)
    all(s -> s.atom <= length(mol.atoms), bs.shells) ||
        throw(DimensionMismatch(@msg("analysis: the molecule has $(length(mol.atoms)) atoms, but the basis has functions on more")))
    return nothing
end

"""
    hirshfeld_weights!(w, f::FreeAtoms, X) -> w
    hirshfeld_weights!(w, ∇w, f::FreeAtoms, X) -> w

The Hirshfeld weights at the points `X` (`3 × m`, bohr, `m ≤ $(BLOCK_POINTS)`),

    w_A(r) = ρ⁰_A(r) / Σ_B ρ⁰_B(r)

with the free-atom densities ρ⁰ of `f` (D. E. P. Vanpoucke, P. Bultinck and I. Van Driessche, arXiv:1311.3557, eqs. (2) to
(4), which state the method of F. L. Hirshfeld with neutral reference atoms), into the matrix `w` (atoms × `m`), and
their analytic gradients `∇w_A = (∇ρ⁰_A − w_A Σ_B ∇ρ⁰_B) / Σ_B ρ⁰_B` into `∇w` (`3 ×` atoms `× m`). An atom without a density,
such as a ghost, has the weight 0.

At every point the weights add up to 1 and their gradients to 0. Far from the molecule every ρ⁰ is 0, by underflow or
because no shell reaches the block of points of the call ([`shell_extents`](@ref QuantumEngine.DFT.shell_extents)); in that far tail the
weights can depend on which points share a call. Where every ρ⁰ is 0 the nearest atom with a
density, the first of several at the same distance, has the weight 1, and the gradients are 0.

A call allocates nothing. Throws a `DimensionMismatch` for arrays of the wrong size, and an `ArgumentError` for a point that is
not finite, for a `w` or `∇w` whose axes do not start at 1, and for gradients from an `f` with `derivatives = 0`.
"""
hirshfeld_weights!(w::AbstractMatrix, f::FreeAtoms, X::AbstractMatrix) = _hirshfeld!(w, nothing, f, X)
hirshfeld_weights!(w::AbstractMatrix, ∇w::AbstractArray{<:Any, 3}, f::FreeAtoms, X::AbstractMatrix) = _hirshfeld!(w, ∇w, f, X)

function _hirshfeld!(w::AbstractMatrix, ∇w::Union{Nothing, AbstractArray}, f::FreeAtoms{T}, X::AbstractMatrix) where {T}
    m = _check_weights(w, ∇w, f, X)
    m == 0 && return w
    fill!(w, zero(eltype(w)))
    for k in eachindex(f.atom)
        worker = f.workers[k]
        _fill_block!(worker.points, worker.index, X, 1)
        _block_aos!(worker, f.bases[k], f.extents[k], m)
        density_fields!(worker.hess, worker.batch, f.P[k], false)
    end
    for p in 1:m
        total = zero(T)
        for worker in f.workers
            total += worker.batch.ρ[p]
        end
        if iszero(total)
            w[f.atom[_nearest_atom(f, p)], p] = 1
        else
            for k in eachindex(f.atom)
                w[f.atom[k], p] = f.workers[k].batch.ρ[p] / total
            end
        end
        isnothing(∇w) || _weight_gradients!(∇w, f, p, total)
    end
    return w
end

# The gradients of the weights at point `p` of the block, where the free-atom densities add up to `total`.
function _weight_gradients!(∇w::AbstractArray, f::FreeAtoms{T}, p::Int, total::T) where {T}
    for a in 1:f.natoms, c in 1:3
        ∇w[c, a, p] = 0
    end
    iszero(total) && return nothing
    for c in 1:3
        slope = zero(T)
        for worker in f.workers
            slope += worker.batch.gρ[c, p]
        end
        for k in eachindex(f.atom)
            b = f.workers[k].batch
            ∇w[c, f.atom[k], p] = (b.gρ[c, p] - b.ρ[p] / total * slope) / total
        end
    end
    return nothing
end

# The entry of `f` whose atom is nearest to point `p` of the block.
function _nearest_atom(f::FreeAtoms{T}, p::Int) where {T}
    points = first(f.workers).points
    r = SVector{3, T}(points[1, p], points[2, p], points[3, p])
    best, nearest = T(Inf), 1
    for k in eachindex(f.center)
        d = norm(r - f.center[k])
        d < best && ((best, nearest) = (d, k))
    end
    return nearest
end

# The number of points of `X`, after the checks of the arrays.
function _check_weights(w::AbstractMatrix, ∇w::Union{Nothing, AbstractArray}, f::FreeAtoms, X::AbstractMatrix)
    _check_source(X)
    m = size(X, 2)
    m <= BLOCK_POINTS || throw(DimensionMismatch(@msg("analysis: the Hirshfeld weights take at most $BLOCK_POINTS points, got $m")))
    Base.require_one_based_indexing(w)
    size(w) == (f.natoms, m) ||
        throw(DimensionMismatch(@msg("analysis: the weights of $(f.natoms) atoms at $m points need a matrix of that size, got $(size(w, 1)) × $(size(w, 2))")))
    isnothing(∇w) && return m
    Base.require_one_based_indexing(∇w)
    size(∇w) == (3, f.natoms, m) ||
        throw(DimensionMismatch(@msg("analysis: the gradients of the weights need a 3 × $(f.natoms) × $m array, got $(size(∇w, 1)) × $(size(∇w, 2)) × $(size(∇w, 3))")))
    first(f.workers).batch.derivatives >= 1 ||
        throw(ArgumentError("analysis: the gradients of the weights need free atoms with derivatives = 1"))
    return m
end

# What the workers read, their buffers, and the electrons of each atom in each batch of the grid (atoms × batches).
struct _HirshfeldJob{T <: AbstractFloat, S <: AbstractFloat}
    bs::BasisSet{T}
    extents::Vector{T}
    P::Matrix{T}
    grid::MolecularGrid{T}
    atoms::Vector{FreeAtoms{T}}
    workers::Vector{_DensityWorker{T}}
    weights::Vector{Matrix{T}}
    electrons::Matrix{S}
end

# Chunk `c` of `n`: the batches `c, c + n, c + 2n, …`. Each batch has its own column of `electrons`, so their sum does not depend
# on `n`.
function chunk!(job::_HirshfeldJob{T, S}, ::Int, c::Int) where {T, S}
    worker = job.workers[c]
    for k in c:length(job.workers):length(job.grid.batches)
        r = job.grid.batches[k]
        m = length(r)
        X = view(job.grid.points, :, r)
        _fill_block!(worker.points, worker.index, X, 1)
        _block_aos!(worker, job.bs, job.extents, m)
        density_fields!(worker.hess, worker.batch, job.P, false)
        w = view(job.weights[c], :, 1:m)
        hirshfeld_weights!(w, job.atoms[c], X)
        for p in 1:m
            x = S(job.grid.weights[r[p]]) * S(worker.batch.ρ[p])
            for a in axes(w, 1)
                job.electrons[a, k] += w[a, p] * x
            end
        end
    end
    return nothing
end

"""
    hirshfeld_charges(scf::SCFResult, bs::BasisSet{T}, mol::Molecule; grid = grid_level_spec(1), nworkers = 1) -> Vector{T}

The Hirshfeld charge of each atom of `mol`, `q_A = Z_A − ∫ w_A ρ`, with the weights of [`hirshfeld_weights!`](@ref) and the total
density ρ of `scf`. The integral is the sum over the molecular grid of [`build_grid`](@ref QuantumEngine.DFT.build_grid) with
the atomic grids `grid`, an `AtomicGridSpec` or a dictionary from atomic number to one.

The reference atoms are neutral also in an ion. The charges add up to the charge of the molecule, up to the error of the
grid. A ghost atom has the charge 0: the density in its basis functions belongs to the other atoms. The result is
identical (`==`) for every number of workers. The sums are formed in `Float64` or higher precision.

Throws an `ArgumentError` for `nworkers` below 1, a `DimensionMismatch` for a density or a molecule that does not belong to
`bs`, a `NumericalError` for a charge that is not finite, and the errors of [`FreeAtoms`](@ref) and `build_grid`.
"""
function hirshfeld_charges(
        scf::SCFResult, bs::BasisSet{T}, mol::Molecule; grid::Union{AtomicGridSpec, AbstractDict{Int, AtomicGridSpec}} = grid_level_spec(1),
        nworkers::Integer = 1,
    ) where {T <: AbstractFloat}
    _check_workers(nworkers)
    nw = Int(nworkers)
    P = _total_density_matrix(scf.density, bs)
    free = FreeAtoms(mol, bs; derivatives = 0)
    points = build_grid(mol, bs, grid, T; nworkers = nw, max_batch = BLOCK_POINTS)
    S = promote_type(T, Float64)
    job = _HirshfeldJob{T, S}(
        bs, shell_extents(bs), P, points, [_with_own_buffers(free, 0) for _ in 1:nw], [_DensityWorker{T}(bs, 0) for _ in 1:nw],
        [zeros(T, free.natoms, BLOCK_POINTS) for _ in 1:nw], zeros(S, free.natoms, length(points.batches)),
    )
    _run_job(job, nw)
    q = Vector{T}(undef, free.natoms)
    for a in eachindex(q)
        electrons = zero(S)
        for k in axes(job.electrons, 2)
            electrons += job.electrons[a, k]
        end
        q[a] = mol.atoms[a].Z - electrons
    end
    all(isfinite, q) || throw(NumericalError("analysis: the Hirshfeld charges are not finite"))
    return q
end
