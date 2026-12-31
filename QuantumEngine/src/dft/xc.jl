# The exchange-correlation energy and potential on the molecular grid.

# The buffers of one worker: its AO batch with the density buffers, the PureXC outputs for the batch
# size for a closed-shell density (`out`) and for separate spin densities (`outu`), the weighted
# derivative blocks `B` and `Bβ` (the second only with spin densities), the block `M = φ Bᵀ`, for a
# meta-GGA the τ weights `wτ` (`¼ w v_τ` per spin and point) and the weighted gradient block `G`
# (both empty for the other families), and the accumulators of the potentials and the energy over
# the batches of the worker; `energy[2]` counts the batches whose device densities the host replaced.
struct _XCWorker{T <: AbstractFloat, O, U}
    batch::AOBatch{T}
    out::O
    outu::U
    B::Matrix{T}
    Bβ::Matrix{T}
    M::Matrix{T}
    wτ::Matrix{T}
    G::Matrix{T}
    V::Matrix{T}
    Vβ::Matrix{T}
    energy::Vector{T}
end

# What a chunk reads: the functional, the grid, the basis, a private copy of the density matrix and
# the workers (`P` holds the total density matrix for `spin[1] == 1` and the α matrix for 2, `Pβ` the β
# matrix); chunk `c` takes the batches `c, c + n, c + 2n, …` of `n` chunks, a fixed split. `device` is empty or holds the
# task of a device, which then forms the densities and the potential, while a chunk evaluates the functional.
struct _XCJob{T <: AbstractFloat, F, B <: BasisSet, W <: _XCWorker{T}}
    f::F
    grid::MolecularGrid{T}
    bs::B
    P::Matrix{T}
    Pβ::Matrix{T}
    spin::Vector{Int}
    workers::Vector{W}
    device::Vector{DeviceTask{T}}
end

"""
    XCWorkspace{T}(spec::XCSpec, grid::MolecularGrid{T}, bs; nworkers = 1, backend = nothing, device_memory_limit_bytes = 2^31)

The workspace of [`xc_energy_potential!`](@ref) for the functional of `spec` on `grid`, with one set
of buffers per worker. With `nworkers > 1` it starts a pool of `nworkers - 1` worker tasks that
`close` stops, and each worker needs a thread of its own. The functional is of the family `:lda`,
`:gga` or `:mgga`; a method without a functional is refused.

With a KernelAbstractions `backend` the densities on the grid and the potential matrix are formed on that device
([`xc_device`](@ref QuantumEngine.DFT.xc_device), with at most `device_memory_limit_bytes` of its memory), which takes one more thread until
`close`; the workers then evaluate the functional alone.
"""
struct XCWorkspace{T <: AbstractFloat, J <: _XCJob{T}}
    name::Symbol
    family::Symbol
    job::J
    pool::Union{Nothing, ChunkWorkers{J}}
    nworkers::Int
end

function XCWorkspace{T}(
        spec::XCSpec, grid::MolecularGrid, bs::BasisSet;
        nworkers::Integer = 1, backend::D = nothing, device_memory_limit_bytes::Integer = 2^31,
    ) where {T <: AbstractFloat, D}
    if !(spec.family in (:lda, :gga, :mgga))
        throw(ArgumentError(@msg("dft: the exchange-correlation potential supports the families lda, gga and mgga, not $(spec.family) (method $(spec.name))")))
    end
    if nworkers < 1
        throw(ArgumentError(@msg("dft: nworkers must be at least 1, got $nworkers")))
    end
    if !(grid isa MolecularGrid{T})
        throw(ArgumentError(@msg("dft: the grid is a MolecularGrid{$(string(eltype(grid.weights)))} but the workspace is for $(string(T))")))
    end
    nw = Int(nworkers)
    f = spec.functional
    workers = [_xc_worker(T, f, bs.nao, grid.max_batch) for _ in 1:nw]
    P, Pβ = zeros(T, bs.nao, bs.nao), zeros(T, bs.nao, bs.nao)
    job = _XCJob{T, typeof(f), typeof(bs), eltype(workers)}(f, grid, bs, P, Pβ, [1], workers, DeviceTask{T}[])
    pool = nw > 1 ? ChunkWorkers{typeof(job)}(nw) : nothing
    # The device comes last, so that nothing is left on it when another part fails.
    try
        append!(job.device, _xc_device(backend, job, Int(device_memory_limit_bytes)))
    catch
        isnothing(pool) || close(pool)
        rethrow()
    end
    return XCWorkspace{T, typeof(job)}(spec.name, spec.family, job, pool, nw)
end

XCWorkspace(spec::XCSpec, grid::MolecularGrid{T}, bs::BasisSet; nworkers::Integer = 1, backend::D = nothing, device_memory_limit_bytes::Integer = 2^31) where {T, D} =
    XCWorkspace{T}(spec, grid, bs; nworkers, backend, device_memory_limit_bytes)

# The device of `job`: none without a backend.
_xc_device(::Nothing, job::_XCJob{T}, ::Int) where {T <: AbstractFloat} = xc_device(nothing, job.grid, job.bs, Matrix{T}[])
function _xc_device(backend, job::_XCJob, limit::Int)
    # Before any array is made, not when the task starts.
    _check_threads(1)
    points = XCPoints(job.grid)
    host = _device_host(points, job.P, job.Pβ, job.workers[1].V, job.workers[1].Vβ)
    return xc_device(backend, job.grid, job.bs, host; tau = family(job.f) === :mgga, device_memory_limit_bytes = limit)
end

# The PureXC output buffers of the orders up to the one given, for the family of `f`: at order 1 the energy and `vρ`, `vσ` for a
# GGA, and `vσ` and `vτ` for a meta-GGA.
_xc_outputs(f, order::Val, b::AOBatch, ::Val{:lda}) = xc_outputs(f, order, b.ρ)
_xc_outputs(f, order::Val, b::AOBatch, ::Val{:gga}) = xc_outputs(f, order, b.ρ, b.σ)
_xc_outputs(f, order::Val, b::AOBatch, ::Val{:mgga}) = xc_outputs(f, order, b.ρ, b.σ, b.τ)

_xc_outputs_spin(f, order::Val, b::AOBatch, ::Val{:lda}) = xc_outputs(f, order, b.ρs)
_xc_outputs_spin(f, order::Val, b::AOBatch, ::Val{:gga}) = xc_outputs(f, order, b.ρs, b.σs)
_xc_outputs_spin(f, order::Val, b::AOBatch, ::Val{:mgga}) = xc_outputs(f, order, b.ρs, b.σs, b.τs)

# The families without a potential here, and a method without a functional (`:none`), are errors that
# the constructors of the workspaces raise before any worker is built; these methods keep every
# compiled signature free of an unresolved call.
_xc_family_error(fam::Symbol) =
    ArgumentError(@msg("dft: the exchange-correlation potential supports the families lda, gga and mgga, not $fam"))
_xc_outputs(f, ::Val, ::AOBatch, ::Val{F}) where {F} = throw(_xc_family_error(F))
_xc_outputs_spin(f, ::Val, ::AOBatch, ::Val{F}) where {F} = throw(_xc_family_error(F))

# The family of the functional `f`; `:none` for the `nothing` of Hartree–Fock.
_xc_family(f) = family(f)
_xc_family(::Nothing) = :none

function _xc_worker(::Type{T}, f, nao::Int, max_batch::Int) where {T}
    batch = AOBatch{T}(nao, max_batch)
    out = _xc_outputs(f, Val(1), batch, Val(_xc_family(f)))
    outu = _xc_outputs_spin(f, Val(1), batch, Val(_xc_family(f)))
    mg = _xc_family(f) === :mgga
    return _XCWorker{T, typeof(out), typeof(outu)}(
        batch, out, outu, zeros(T, nao, max_batch), zeros(T, nao, max_batch), zeros(T, nao, nao),
        zeros(T, mg ? 2 : 0, mg ? max_batch : 0), zeros(T, mg ? nao : 0, mg ? max_batch : 0),
        zeros(T, nao, nao), zeros(T, nao, nao), zeros(T, 2),
    )
end

function Base.close(ws::XCWorkspace)
    pool = ws.pool
    # A pool that serves an evaluation refuses here, before the device is touched.
    isnothing(pool) || close(pool)
    foreach(close, ws.job.device)
    return nothing
end

# Idles the pool and the device; an evaluation throws until `unpark!` releases it.
function park!(ws::XCWorkspace)
    pool = ws.pool
    isnothing(pool) || park!(pool)
    foreach(park!, ws.job.device)
    return nothing
end

# Releases the pool and the device that `park!` idled.
function unpark!(ws::XCWorkspace)
    pool = ws.pool
    isnothing(pool) || unpark!(pool)
    foreach(unpark!, ws.job.device)
    return nothing
end

# Chunk `c` of `n`: the batches of the worker `c` into its accumulators. With a device the potentials are formed there, and the
# chunk turns the densities of its batches into the energy and the coefficients of the potential.
function chunk!(job::_XCJob{T}, ::Int, c::Int) where {T}
    w = job.workers[c]
    n = length(job.workers)
    fill!(w.V, zero(T))
    fill!(w.Vβ, zero(T))
    fill!(w.energy, zero(T))
    isempty(job.device) || return _device_chunk!(w, job, c, n)
    for ib in c:n:length(job.grid.batches)
        job.spin[1] == 1 ? _xc_batch!(w, job, ib) : _xc_batch_spin!(w, job, ib)
    end
    return nothing
end

# The columns `1:n` of each PureXC output of the batch.
_output_views(out::NamedTuple{(:e, :vrho)}, n::Int) = (; e = view(out.e, :, 1:n), vrho = view(out.vrho, :, 1:n))
_output_views(out::NamedTuple{(:e, :vrho, :vsigma)}, n::Int) =
    (; e = view(out.e, :, 1:n), vrho = view(out.vrho, :, 1:n), vsigma = view(out.vsigma, :, 1:n))
_output_views(out::NamedTuple{(:e, :vrho, :vsigma, :vtau)}, n::Int) =
    (; e = view(out.e, :, 1:n), vrho = view(out.vrho, :, 1:n), vsigma = view(out.vsigma, :, 1:n), vtau = view(out.vtau, :, 1:n))

# τ of the batch, only for a meta-GGA, called right after `density!` of the same density matrices:
# `b.P` then holds the gathered block of `P` (closed shell) or of `Pβ` (`density!` gathers β last),
# so that block is used as it is and only `Pα` is gathered again.
_tau!(b::AOBatch, P::AbstractMatrix, ::Union{Val{:lda}, Val{:gga}}) = nothing
function _tau!(b::AOBatch, P::AbstractMatrix, ::Val{:mgga})
    _tau_pass!(b.τ, b)
    _clip_negative!(b.τ, b, Val(:tau))
    return nothing
end
_tau!(b::AOBatch, Pα::AbstractMatrix, Pβ::AbstractMatrix, ::Union{Val{:lda}, Val{:gga}}) = nothing
function _tau!(b::AOBatch, Pα::AbstractMatrix, Pβ::AbstractMatrix, ::Val{:mgga})
    _tau_pass!(view(b.τs, 2, :), b)
    _clip_negative!(b.τs, 2, b, Val(:tau))
    _spin_tau!(b, Pα, 1)
    return nothing
end

# PureXC on the density buffers of a batch, closed shell (`Val(1)`) or with spin densities (`Val(2)`).
_xc_eval!(outv, f, b::AOBatch, ::Val{:lda}, s::Val) = xc_evaluate!(outv, f, Val(1), batch_rho(b, s))
_xc_eval!(outv, f, b::AOBatch, ::Val{:gga}, s::Val) = xc_evaluate!(outv, f, Val(1), batch_rho(b, s), batch_sigma(b, s))
_xc_eval!(outv, f, b::AOBatch, ::Val{:mgga}, s::Val) =
    xc_evaluate!(outv, f, Val(1), batch_rho(b, s), batch_sigma(b, s), batch_tau(b, s))

# The σ derivatives at a point, zero for a family without them.
_vsigma(outv, p::Int, ::Val{:lda}) = zero(eltype(outv.e))
_vsigma(outv, p::Int, ::Val{:gga}) = outv.vsigma[1, p]
_vsigma(outv, p::Int, ::Val{:mgga}) = outv.vsigma[1, p]
_vsigma3(outv, p::Int, ::Val{:lda}) = (z = zero(eltype(outv.e)); (z, z, z))
_vsigma3(outv, p::Int, ::Val{:gga}) = (outv.vsigma[1, p], outv.vsigma[2, p], outv.vsigma[3, p])
_vsigma3(outv, p::Int, ::Val{:mgga}) = (outv.vsigma[1, p], outv.vsigma[2, p], outv.vsigma[3, p])

# The τ weight `¼ w v_τ` of each spin (one row closed shell, two with spin densities) at the point `p`
# of a meta-GGA, nothing for the other families. With `M + Mᵀ` in `_scatter_block!` it gives the
# potential term `½ w v_τ ∇φ_μ·∇φ_ν`, the derivative of `w e` through `τ = ½ Σ P_μν ∇φ_μ·∇φ_ν`.
_tau_weight!(w::_XCWorker, outv, p::Int, wp, ::Union{Val{:lda}, Val{:gga}}) = nothing
function _tau_weight!(w::_XCWorker, outv, p::Int, wp, ::Val{:mgga})
    for s in axes(outv.vtau, 1)
        w.wτ[s, p] = wp * outv.vtau[s, p] / 4
    end
    return nothing
end

# The energy and the potential block of the batch `ib` into the accumulators of the worker `w`.
function _xc_batch!(w::_XCWorker{T}, job::_XCJob{T}, ib::Int) where {T}
    b = w.batch
    r = job.grid.batches[ib]
    evaluate_aos!(b, job.bs, job.grid.points, r, job.grid.shell_lists[ib])
    density!(b, job.P)
    fam = Val(family(job.f))
    _tau!(b, job.P, fam)
    n = b.npts
    outv = _output_views(w.out, n)
    _xc_eval!(outv, job.f, b, fam, Val(1))
    m = b.nφ
    energy = zero(T)
    for p in 1:n
        wp = job.grid.weights[first(r) + p - 1]
        energy += wp * outv.e[1, p]
        vr = outv.vrho[1, p]
        _tau_weight!(w, outv, p, wp, fam)
        vs = _vsigma(outv, p, fam)
        gx = b.gρ[1, p]
        gy = b.gρ[2, p]
        gz = b.gρ[3, p]
        for μ in 1:m
            dot = gx * b.∇φ[μ, p, 1] + gy * b.∇φ[μ, p, 2] + gz * b.∇φ[μ, p, 3]
            w.B[μ, p] = wp * (vr * b.φ[μ, p] / 2 + 2 * vs * dot)
        end
    end
    w.energy[1] += energy
    _scatter_block!(w.V, w, w.B, b, n, 1, fam)
    return nothing
end

# The energy and the potential blocks of the batch `ib` for separate α and β densities.
function _xc_batch_spin!(w::_XCWorker{T}, job::_XCJob{T}, ib::Int) where {T}
    b = w.batch
    r = job.grid.batches[ib]
    evaluate_aos!(b, job.bs, job.grid.points, r, job.grid.shell_lists[ib])
    density!(b, job.P, job.Pβ)
    fam = Val(family(job.f))
    _tau!(b, job.P, job.Pβ, fam)
    n = b.npts
    outv = _output_views(w.outu, n)
    _xc_eval!(outv, job.f, b, fam, Val(2))
    m = b.nφ
    energy = zero(T)
    for p in 1:n
        wp = job.grid.weights[first(r) + p - 1]
        energy += wp * outv.e[1, p]
        vra = outv.vrho[1, p]
        vrb = outv.vrho[2, p]
        _tau_weight!(w, outv, p, wp, fam)
        vaa, vab, vbb = _vsigma3(outv, p, fam)
        # The coefficients of ∇φ in the derivative block of each spin: 2 vσσσ ∇ρσ + vσαβ ∇ρσ'.
        ax = 2 * vaa * b.gρs[1, 1, p] + vab * b.gρs[1, 2, p]
        ay = 2 * vaa * b.gρs[2, 1, p] + vab * b.gρs[2, 2, p]
        az = 2 * vaa * b.gρs[3, 1, p] + vab * b.gρs[3, 2, p]
        bx = 2 * vbb * b.gρs[1, 2, p] + vab * b.gρs[1, 1, p]
        by = 2 * vbb * b.gρs[2, 2, p] + vab * b.gρs[2, 1, p]
        bz = 2 * vbb * b.gρs[3, 2, p] + vab * b.gρs[3, 1, p]
        for μ in 1:m
            w.B[μ, p] = wp * (vra * b.φ[μ, p] / 2 + ax * b.∇φ[μ, p, 1] + ay * b.∇φ[μ, p, 2] + az * b.∇φ[μ, p, 3])
            w.Bβ[μ, p] = wp * (vrb * b.φ[μ, p] / 2 + bx * b.∇φ[μ, p, 1] + by * b.∇φ[μ, p, 2] + bz * b.∇φ[μ, p, 3])
        end
    end
    w.energy[1] += energy
    _scatter_block!(w.V, w, w.B, b, n, 1, fam)
    _scatter_block!(w.Vβ, w, w.Bβ, b, n, 2, fam)
    return nothing
end

# `V += M + Mᵀ` over the AOs of the batch with `M = φ Bᵀ`, plus for a meta-GGA the τ block of spin `s`.
function _scatter_block!(V::Matrix{T}, w::_XCWorker{T}, B::Matrix{T}, b::AOBatch{T}, n::Int, s::Int, fam::Val) where {T}
    m = b.nφ
    mul!(view(w.M, 1:m, 1:m), ao_values(b), transpose(view(B, 1:m, 1:n)))
    _tau_block!(w, b, n, s, fam)
    for j in 1:m
        cj = b.idx[j]
        for i in 1:m
            V[b.idx[i], cj] += w.M[i, j] + w.M[j, i]
        end
    end
    return nothing
end

# `M += Σ_c ∂_cφ (wτ ⊙ ∂_cφ)ᵀ` with the τ weights of spin `s`: one `mul!` per Cartesian component.
_tau_block!(w::_XCWorker, b::AOBatch, n::Int, s::Int, ::Union{Val{:lda}, Val{:gga}}) = nothing
function _tau_block!(w::_XCWorker{T}, b::AOBatch{T}, n::Int, s::Int, ::Val{:mgga}) where {T}
    m = b.nφ
    for c in 1:3
        for p in 1:n
            t = w.wτ[s, p]
            for μ in 1:m
                w.G[μ, p] = t * b.∇φ[μ, p, c]
            end
        end
        mul!(view(w.M, 1:m, 1:m), ao_gradient(b, c), transpose(view(w.G, 1:m, 1:n)), true, true)
    end
    return nothing
end

# Whether several workers evaluate the exchange-correlation potential with one BLAS thread. With OpenBLAS their products are slower with more: 0.60 s
# against 1.5 s with four for tetraglycine in 6-31G and four workers. The number of BLAS threads belongs to the whole process, so the
# package leaves it alone unless the program sets this value, as the command line does.
const ONE_BLAS_THREAD = Ref(false)

# The chunks of the job on the workers, with one BLAS thread if `ONE_BLAS_THREAD` holds; the number before comes back, also after an error.
function _run_workers!(pool::ChunkWorkers, job, n::Int)
    ONE_BLAS_THREAD[] || return run_chunks!(pool, job, 1, n)
    threads = BLAS.get_num_threads()
    BLAS.set_num_threads(1)
    try
        run_chunks!(pool, job, 1, n)
    finally
        BLAS.set_num_threads(threads)
    end
    return nothing
end

# Run every chunk of the job over the workers of the workspace, between the two passes of the device, if there is one.
function _run_job!(ws::XCWorkspace)
    pool = ws.pool
    device = ws.job.device
    closed = ws.job.spin[1] == 1
    isempty(device) || _run_claimed!(device[1], closed ? XC_DENSITY : XC_DENSITY_SPIN)
    if isnothing(pool)
        chunk!(ws.job, 1, 1)
    else
        _run_workers!(pool, ws.job, ws.nworkers)
    end
    isempty(device) || _run_claimed!(device[1], closed ? XC_POTENTIAL : XC_POTENTIAL_SPIN)
    return nothing
end

# The potential accumulator of a worker for the spin `which` (`Val(:V)` is α or the closed shell).
_accumulator(w::_XCWorker, ::Val{:V}) = w.V
_accumulator(w::_XCWorker, ::Val{:Vβ}) = w.Vβ

# `V` overwritten by the sum over the workers of their accumulator `S` (`:V` or `:Vβ`), in worker
# order, through the axes of `V`; and the energy summed the same way.
function _reduce_potential!(V::AbstractMatrix, workers::Vector{<:_XCWorker{T}}, which::Val) where {T}
    nao = size(_accumulator(workers[1], which), 1)
    o1 = first(axes(V, 1)) - 1
    o2 = first(axes(V, 2)) - 1
    for j in 1:nao, i in 1:nao
        s = zero(T)
        for w in workers
            s += _accumulator(w, which)[i, j]
        end
        V[o1 + i, o2 + j] = s
    end
    return nothing
end

function _reduce_energy(workers::Vector{<:_XCWorker{T}}) where {T}
    energy = zero(T)
    for w in workers
        energy += w.energy[1]
    end
    return energy
end

function _check_square(M::AbstractMatrix, nao::Int, what::String)
    if size(M, 1) != nao || size(M, 2) != nao
        throw(DimensionMismatch(@msg("dft: $what must be $nao × $nao, got $(size(M, 1)) × $(size(M, 2))")))
    end
    return nothing
end

"""
    xc_energy_potential!(V, ws::XCWorkspace, P) -> E_xc

The exchange-correlation energy `E_xc = Σ_p w_p e(ρ_p, σ_p)` of the closed-shell density matrix `P`
(the total, `ρ = Σ P_μν φ_μ φ_ν`) on the grid of `ws`, and its potential matrix
`V_μν = ∂E_xc/∂P_μν` into the `nao × nao` matrix `V`, which it overwrites. The batches are split
over the workers in a fixed way and each worker has its own accumulators, reduced in worker order,
so the result is the same in every run at a fixed number of workers. `P` is copied through its
axes; a view or an offset array gives the same result as an `Array`. For a meta-GGA, `e` also depends
on `τ = ½ Σ P_μν ∇φ_μ·∇φ_ν` (PureXC's convention) and `V` gains `½ Σ_p w_p v_τ ∇φ_μ·∇φ_ν`.
"""
function xc_energy_potential!(V::AbstractMatrix, ws::XCWorkspace, P::AbstractMatrix)
    nao = size(ws.job.P, 1)
    _check_square(V, nao, "V")
    _check_square(P, nao, "the density matrix")
    device = ws.job.device
    isempty(device) && return _evaluate!(V, ws, P)
    # Claimed from the first number written into the host matrices to the last one read.
    _claim!(device[1])
    try
        return _evaluate!(V, ws, P)
    finally
        _release!(device[1])
    end
end
# The energy and potential of checked arguments.
function _evaluate!(V::AbstractMatrix, ws::XCWorkspace, P::AbstractMatrix)
    _copy_through_axes!(ws.job.P, P)
    ws.job.spin[1] = 1
    _run_job!(ws)
    _reduce_potential!(V, ws.job.workers, Val(:V))
    return _reduce_energy(ws.job.workers)
end

"""
    xc_energy_potential!(Vα, Vβ, ws::XCWorkspace, Pα, Pβ) -> E_xc

The exchange-correlation energy of the spin density matrices `Pα` and `Pβ` and the potential
matrices `V^σ_μν = ∂E_xc/∂P^σ_μν` into `Vα` and `Vβ`, which it overwrites. The derivative block of
spin α holds `v_ρα φ/2 + (2 v_σαα ∇ρ_α + v_σαβ ∇ρ_β)·∇φ`, and that of β the same with the spins
exchanged; for a meta-GGA, `V^σ` gains `½ Σ_p w_p v_τσ ∇φ_μ·∇φ_ν` with `τ_σ = ½ Σ P^σ_μν ∇φ_μ·∇φ_ν`.
Splitting and reduction are those of the closed-shell method; with `Pα = Pβ = P/2` the energy is
that of `P` and `Vα = Vβ` is the closed-shell `V`.
"""
function xc_energy_potential!(Vα::AbstractMatrix, Vβ::AbstractMatrix, ws::XCWorkspace, Pα::AbstractMatrix, Pβ::AbstractMatrix)
    nao = size(ws.job.P, 1)
    _check_square(Vα, nao, "Vα")
    _check_square(Vβ, nao, "Vβ")
    _check_square(Pα, nao, "the α density matrix")
    _check_square(Pβ, nao, "the β density matrix")
    device = ws.job.device
    isempty(device) && return _evaluate!(Vα, Vβ, ws, Pα, Pβ)
    _claim!(device[1])
    try
        return _evaluate!(Vα, Vβ, ws, Pα, Pβ)
    finally
        _release!(device[1])
    end
end
function _evaluate!(Vα::AbstractMatrix, Vβ::AbstractMatrix, ws::XCWorkspace, Pα::AbstractMatrix, Pβ::AbstractMatrix)
    _copy_through_axes!(ws.job.P, Pα)
    _copy_through_axes!(ws.job.Pβ, Pβ)
    ws.job.spin[1] = 2
    _run_job!(ws)
    _reduce_potential!(Vα, ws.job.workers, Val(:V))
    _reduce_potential!(Vβ, ws.job.workers, Val(:Vβ))
    return _reduce_energy(ws.job.workers)
end

function _copy_through_axes!(dst::Matrix, src::AbstractMatrix)
    o1 = first(axes(src, 1)) - 1
    o2 = first(axes(src, 2)) - 1
    for j in axes(dst, 2), i in axes(dst, 1)
        dst[i, j] = src[o1 + i, o2 + j]
    end
    return nothing
end
