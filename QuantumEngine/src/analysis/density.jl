# The density and its derivatives on a grid or at given points.

"""
    DensityFields{T, N}

What [`evaluate_density`](@ref) returns: one entry per density matrix (`N = 1` for a total density, 2 for
the α and β densities) in each of `rho` (ρ, a vector over the points), `grad` (∇ρ, `3 × n`), `hess` (the
second derivatives, `6 × n`, rows xx, xy, xz, yy, yz, zz) and `tau` (`τ = ½ Σ_i n_i |∇ψ_i|²`, a vector).
A field that was not asked for has no entries. Atomic units.
"""
struct DensityFields{T <: AbstractFloat, N}
    rho::NTuple{N, Vector{T}}
    grad::NTuple{N, Matrix{T}}
    hess::NTuple{N, Matrix{T}}
    tau::NTuple{N, Vector{T}}
end

# Room for `N` densities at `n` points.
function _density_fields(::Type{T}, ::Val{N}, n::Int, derivatives::Int, tau::Bool) where {T, N}
    ng, nh, nt = derivatives >= 1 ? n : 0, derivatives == 2 ? n : 0, tau ? n : 0
    return DensityFields{T, N}(
        ntuple(_ -> zeros(T, n), Val(N)), ntuple(_ -> zeros(T, 3, ng), Val(N)),
        ntuple(_ -> zeros(T, 6, nh), Val(N)), ntuple(_ -> zeros(T, nt), Val(N)),
    )
end

# The buffers of one worker: the AO batch with ρ, ∇ρ and τ of a block, the second derivatives, and the
# points of the block, their numbers and the shells that reach it.
struct _DensityWorker{T <: AbstractFloat}
    batch::AOBatch{T}
    hess::Matrix{T}
    points::Matrix{T}
    index::Vector{Int}
    shells::Vector{Int}
end

_DensityWorker{T}(bs::BasisSet, derivatives::Int) where {T} = _DensityWorker{T}(
    AOBatch{T}(bs.nao, BLOCK_POINTS; derivatives), zeros(T, 6, derivatives == 2 ? BLOCK_POINTS : 0),
    zeros(T, 3, BLOCK_POINTS), zeros(Int, BLOCK_POINTS), zeros(Int, length(bs.shells)),
)

# The AOs at the first `m` points of the worker, from the shells that reach them.
function _block_aos!(w::_DensityWorker{T}, bs::BasisSet{T}, extents::Vector{T}, m::Int) where {T}
    n = _shell_list!(w.shells, bs, extents, w.points, 1, m)
    evaluate_aos!(w.batch, bs, w.points, 1:m, view(w.shells, 1:n))
    copyto!(w.batch.point_index, 1, w.index, 1, m)
    return nothing
end

function _check_workers(nworkers::Integer)
    nworkers >= 1 || throw(ArgumentError(@msg("analysis: nworkers must be at least 1, got $nworkers")))
    return nothing
end

# The chunks 1 to `nw` of `job`, each on its own thread, in each of the `phases` one after the other.
function _run_job(job::J, nw::Int, phases::Int = 1) where {J}
    if nw == 1
        for phase in 1:phases
            chunk!(job, phase, 1)
        end
    else
        pool = ChunkWorkers{J}(nw)
        try
            for phase in 1:phases
                run_chunks!(pool, job, phase, nw)
            end
        catch err
            # The exception of the block, not the task wrapper around it.
            throw(err isa TaskFailedException ? err.task.result : err)
        finally
            close(pool)
        end
    end
    return nothing
end

# What the workers read, and the fields they write: `source` is a grid or a matrix of points.
struct _DensityJob{T <: AbstractFloat, N, S}
    bs::BasisSet{T}
    extents::Vector{T}
    P::NTuple{N, Matrix{T}}
    source::S
    tau::Bool
    fields::DensityFields{T, N}
    workers::Vector{_DensityWorker{T}}
end

# Chunk `c` of `n`: the blocks `c, c + n, c + 2n, …`. Each block writes its own points, so the fields do
# not depend on `n`.
function chunk!(job::_DensityJob, ::Int, c::Int)
    for k in c:length(job.workers):_nblocks(job.source)
        _evaluate_block!(job, job.workers[c], k)
    end
    return nothing
end

# The fields at the points of block `k`, by the worker `w`.
function _evaluate_block!(job::_DensityJob, w::_DensityWorker, k::Int)
    m = _fill_block!(w.points, w.index, job.source, k)
    _block_aos!(w, job.bs, job.extents, m)
    for s in eachindex(job.P)
        density_fields!(w.hess, w.batch, job.P[s], job.tau)
        _store_block!(job.fields, s, w, m)
    end
    return nothing
end

"""
    density_on_device(backend, job::_DensityJob, device_memory_limit_bytes::Int) -> Int

Evaluate the fields of `job` on a device and return how many of its blocks the CPU evaluated again. The package extension
`QuantumEngineGPUExt`, loaded with KernelAbstractions, holds the method for a KernelAbstractions `Backend`; any other
`backend` is an `ArgumentError`.
"""
function density_on_device(backend, ::_DensityJob, ::Int)
    throw(
        ArgumentError(
            @msg("analysis: a device needs a KernelAbstractions backend (load KernelAbstractions and Metal, CUDA or AMDGPU), got a value of type $(nameof(typeof(backend)))")
        )
    )
end

# The fields of density `s` at the `m` points of the worker's block, into those that have entries.
function _store_block!(f::DensityFields, s::Int, w::_DensityWorker, m::Int)
    rho, grad, hess, tau = f.rho[s], f.grad[s], f.hess[s], f.tau[s]
    b = w.batch
    for p in 1:m
        i = w.index[p]
        rho[i] = b.ρ[p]
        if !isempty(grad)
            for c in 1:3
                grad[c, i] = b.gρ[c, p]
            end
        end
        if !isempty(hess)
            for c in 1:6
                hess[c, i] = w.hess[c, p]
            end
        end
        isempty(tau) || (tau[i] = b.τ[p])
    end
    return nothing
end

# A matrix over the AOs of `bs`, named `what` in the error, copied through its axes.
function _density_matrix(P::AbstractMatrix, bs::BasisSet{T}, what::String = "density matrix") where {T}
    (size(P, 1) == bs.nao && size(P, 2) == bs.nao) ||
        throw(DimensionMismatch(@msg("analysis: the $what must be $(bs.nao) × $(bs.nao), got $(size(P, 1)) × $(size(P, 2))")))
    return copyto!(Matrix{T}(undef, bs.nao, bs.nao), P)
end

_check_density_count(N::Int) =
    N in (1, 2) || throw(ArgumentError(@msg("analysis: a density has 1 (total) or 2 (α, β) density matrices, got $N")))

# Throws when `bs` has functions on more than the `natoms` atoms of `owner`, "molecule" or "partition".
function _check_atoms(bs::BasisSet, natoms::Int, owner::String)
    all(s -> s.atom <= natoms, bs.shells) ||
        throw(DimensionMismatch(@msg("analysis: the $owner has $natoms atoms, but the basis has functions on more")))
    return nothing
end

# The sum of one or two density matrices.
function _total_density_matrix(Ps::NTuple{N, AbstractMatrix}, bs::BasisSet) where {N}
    _check_density_count(N)
    return reduce(+, map(p -> _density_matrix(p, bs), Ps))
end

_check_source(::CubeGrid) = nothing
function _check_source(X::AbstractMatrix)
    size(X, 1) == 3 || throw(DimensionMismatch(@msg("analysis: the points must be a 3 × n matrix, got $(size(X, 1)) × $(size(X, 2))")))
    return nothing
end

# Throws when `values` numbers of `bytes` bytes at every point of `source` need more than `limit` bytes. The
# buffers of the workers are not counted: each holds the density matrix block (`nao²` values) and, for second
# derivatives, 11 matrices of `nao × BLOCK_POINTS` values (φ, ∇φ, ∇∇φ and Pφ).
function _check_memory(source, values::Int, bytes::Int, limit::Integer)
    n = _npoints(source)
    fit = max(limit, 0) ÷ (values * bytes)
    n <= fit && return nothing
    need = Int128(n) * (values * bytes)
    throw(ArgumentError(@msg("analysis: $values values at each of $n points need $need bytes, above memory_limit_bytes = $limit$(_advice(source, Int(min(fit, typemax(Int)))))")))
end

_advice(::AbstractMatrix, ::Int) = "; evaluate fewer points at a time"
function _advice(g::CubeGrid, fit::Int)
    fit >= 1 || return ""
    return @msg("; a spacing of $(_fitting_spacing(g, fit)) bohr fits")
end

# A spacing, rounded up to 3 digits, at which a cubic grid over the box of `g` has at most `fit` points.
function _fitting_spacing(g::CubeGrid, fit::Int)
    ex, ey, ez = Float64(g.n[1] * g.step[1]), Float64(g.n[2] * g.step[2]), Float64(g.n[3] * g.step[3])
    h = cbrt(ex * ey * ez / fit)
    while ceil(ex / h) * ceil(ey / h) * ceil(ez / h) > fit
        h *= 1.01
    end
    return round(h, RoundUp; sigdigits = 3)
end

"""
    evaluate_density(scf::SCFResult, bs, points; derivatives = 0, tau = false, nworkers = 1,
                     memory_limit_bytes = 2^31, backend = nothing, device_memory_limit_bytes = 2^31) -> DensityFields
    evaluate_density(Ps::NTuple{N, AbstractMatrix}, bs, points; …) -> DensityFields

The density of a self-consistent field result, or of the symmetric density matrices `Ps` (`N = 1` or 2)
over the AOs of the basis `bs`, at `points`: a [`CubeGrid`](@ref), or a `3 × n` matrix of positions in
bohr, whose columns in order are the points 1 to `n` of the result. A closed-shell result gives its total
density, an unrestricted or restricted open-shell one the α and the β density. `derivatives = 1` adds the
gradient, `derivatives = 2` also the second derivatives, and `tau = true` the kinetic-energy density.
Every derivative is analytic.

The points are evaluated in blocks of at most $(BLOCK_POINTS), each with the shells whose values exceed
1e-15 somewhere in it ([`shell_extents`](@ref QuantumEngine.DFT.shell_extents)), on `nworkers` threads;
the result is identical (`==`) for every number of workers. The element type is that of `bs`.

The memory of the result is checked before it is allocated: an `ArgumentError` states the points, the
bytes they need, the limit and, for a grid, a spacing that fits. The limit does not count the buffers of
the workers: each holds about `nao² + 11 nao $(BLOCK_POINTS)` values with second derivatives, and fewer without.

With a KernelAbstractions `backend` (load KernelAbstractions and Metal, CUDA or AMDGPU, and pass for example `ROCBackend()`) a device
evaluates the points and `nworkers` is not used. The result is that of the CPU up to rounding and to the values below 1e-15 that the
screening leaves out. A block in which the device finds a negative density or a value that is not finite is evaluated again by the CPU, so
its errors are thrown here too; with several faults in the input another one may come first. The device needs a basis in a precision it
computes in and arrays of at most `device_memory_limit_bytes`, an `ArgumentError` otherwise.

Throws an `ArgumentError` for a point that is not finite in the element type of `bs`, `derivatives` outside 0
to 2, `nworkers` below 1 or another number of density matrices, a `DimensionMismatch` for arrays of the wrong
size, and a `NumericalError` for a density that is negative beyond rounding.
"""
function evaluate_density(
        Ps::NTuple{N, AbstractMatrix}, bs::BasisSet{T}, points::Union{CubeGrid, AbstractMatrix}; derivatives::Integer = 0,
        tau::Bool = false, nworkers::Integer = 1, memory_limit_bytes::Integer = 2^31,
        backend = nothing, device_memory_limit_bytes::Integer = 2^31,
    ) where {N, T <: AbstractFloat}
    _check_density_count(N)
    derivatives in (0, 1, 2) || throw(ArgumentError(@msg("analysis: derivatives must be 0, 1 or 2, got $derivatives")))
    _check_workers(nworkers)
    _check_source(points)
    d = Int(derivatives)
    _check_memory(points, N * ((1, 4, 10)[d + 1] + tau), sizeof(T), memory_limit_bytes)
    P = map(p -> _density_matrix(p, bs), Ps)
    fields = _density_fields(T, Val(N), _npoints(points), d, tau)
    nw = isnothing(backend) ? Int(nworkers) : 1
    workers = [_DensityWorker{T}(bs, max(d, Int(tau))) for _ in 1:nw]
    job = _DensityJob{T, N, typeof(points)}(bs, shell_extents(bs), P, points, tau, fields, workers)
    if isnothing(backend)
        _run_job(job, nw)
    else
        density_on_device(backend, job, Int(device_memory_limit_bytes))
    end
    return fields
end

evaluate_density(
    scf::SCFResult, bs::BasisSet, points::Union{CubeGrid, AbstractMatrix}; derivatives::Integer = 0, tau::Bool = false,
    nworkers::Integer = 1, memory_limit_bytes::Integer = 2^31, backend = nothing, device_memory_limit_bytes::Integer = 2^31,
) = evaluate_density(scf.density, bs, points; derivatives, tau, nworkers, memory_limit_bytes, backend, device_memory_limit_bytes)

"""
    DensityAt(scf::SCFResult, bs)
    DensityAt(Ps::NTuple{N, AbstractMatrix}, bs)

The total density (the sum of `Ps`, so α plus β for an open shell) as a function of a batch of points:
`f(X)` for a `3 × m` matrix `X` of positions in bohr, `m ≤ $(BLOCK_POINTS)`, returns
`(; rho, grad, hess, tau)`: ρ, ∇ρ (`3 × m`), the second derivatives (`6 × m`, rows xx, xy, xz, yy, yz,
zz) and the kinetic-energy density at each point, equal to those of [`evaluate_density`](@ref) up to
rounding. They are views of buffers of `f`, which the next call overwrites, and a call allocates
nothing; so one `f` serves one task at a time. Throws a `DimensionMismatch` for an `X` of another size and an
`ArgumentError` for a point that is not finite.
"""
struct DensityAt{T <: AbstractFloat}
    bs::BasisSet{T}
    extents::Vector{T}
    P::Matrix{T}
    worker::_DensityWorker{T}
end

function DensityAt(Ps::NTuple{N, AbstractMatrix}, bs::BasisSet{T}) where {N, T <: AbstractFloat}
    return DensityAt{T}(bs, shell_extents(bs), _total_density_matrix(Ps, bs), _DensityWorker{T}(bs, 2))
end

DensityAt(scf::SCFResult, bs::BasisSet) = DensityAt(scf.density, bs)

(f::DensityAt)(X::AbstractMatrix) = _evaluate!(f, X)

# The fields at the points `X` into the buffers of `f`, and the views of them.
function _evaluate!(f::DensityAt, X::AbstractMatrix)
    _check_source(X)
    m = size(X, 2)
    m <= BLOCK_POINTS || throw(DimensionMismatch(@msg("analysis: DensityAt takes at most $BLOCK_POINTS points, got $m")))
    w = f.worker
    if m > 0
        _fill_block!(w.points, w.index, X, 1)
        _block_aos!(w, f.bs, f.extents, m)
        density_fields!(w.hess, w.batch, f.P, true)
    end
    b = w.batch
    return (; rho = view(b.ρ, 1:m), grad = view(b.gρ, :, 1:m), hess = view(w.hess, :, 1:m), tau = view(b.τ, 1:m))
end
