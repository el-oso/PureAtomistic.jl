# The in-core 8-fold packed store of the electron-repulsion integrals of an `MDEngine`, and the
# Coulomb and exchange matrices it gives.

"""
    PackedERI{T<:AbstractFloat}
    PackedERI(eng::MDEngine{T}; memory_limit_bytes::Int, nworkers::Int = 1) -> PackedERI{T}

The electron-repulsion integrals `(μν|λσ)` of the engine's basis set (`nao` functions), stored
once per 8-fold permutational class in `eri`: with the function pairs `ij = μ(μ − 1)/2 + ν`
(`μ ≥ ν`) and `kl = λ(λ − 1)/2 + σ` (`λ ≥ σ`), the integral with `ij ≥ kl` is at
`ij(ij − 1)/2 + kl`, for `npair = nao(nao + 1)/2` pairs and `npair(npair + 1)/2` entries.

The store holds the integrals that [`jk!`](@ref) on the engine keeps before its density screen:
those of the unique shell quartets with `Q_ab Q_cd ≥ thresholds.schwarz`
([`schwarz_bounds`](@ref)) and with `|(μν|λσ)| ≥ thresholds.primitive`; every other entry is
zero. The engine's exponent and prefactor cuts act inside [`eri_shell_quartet!`](@ref), which
computes the integrals with the engine's own `ERIWorkspace`.

With `nworkers = w > 1` the shell quartets are built on `w` chunks, as a [`JKWorkspace`](@ref)
visits them: the calling task and `w − 1` worker tasks that stop before the constructor returns.
The chunks write disjoint entries, so the store is `==` to the serial one whatever `w`. The
per-worker integral workspace and quartet block are not counted against `memory_limit_bytes`.

Throws an `ArgumentError` naming both byte counts when the `npair(npair + 1)/2 · sizeof(T)` bytes
of the store exceed `memory_limit_bytes`; nothing is allocated before this check. It throws an
`ArgumentError` too for `nworkers < 1`, for `nworkers` above `Threads.nthreads(:default)`, and when
open threaded workspaces keep the threads the workers need.
"""
struct PackedERI{T <: AbstractFloat}
    nao::Int
    eri::Vector{T}
    PackedERI{T}(nao, eri) where {T} = new{T}(nao, eri)
end

# The position of the canonical integral of the function pairs `ij ≥ kl`.
_packed_index(ij::Int, kl::Int) = ij * (ij - 1) ÷ 2 + kl

# The function pair of `μ, ν`, in either order.
_pair(μ::Int, ν::Int) = μ >= ν ? μ * (μ - 1) ÷ 2 + ν : ν * (ν - 1) ÷ 2 + μ

# The bytes of the packed store of `nao` functions in `T`: `npair(npair + 1)/2` integrals with
# `npair = nao(nao + 1)/2`.
function _packed_eri_bytes(::Type{T}, nao::Int) where {T}
    npair = nao * (nao + 1) ÷ 2
    return widemul(widemul(npair, npair + 1) ÷ 2, sizeof(T))
end

# Throws unless the packed store of `nao` functions in `T` fits `memory_limit_bytes`.
function _check_packed_eri(::Type{T}, nao::Int, memory_limit_bytes::Int) where {T}
    bytes = _packed_eri_bytes(T, nao)
    bytes <= memory_limit_bytes || throw(
        ArgumentError(
            @msg("integrals: PackedERI needs $(string(bytes)) bytes, above memory_limit_bytes = $(memory_limit_bytes)")
        )
    )
    return nothing
end

function PackedERI(eng::MDEngine{T}; memory_limit_bytes::Int, nworkers::Int = 1) where {T <: AbstractFloat}
    nworkers >= 1 || throw(ArgumentError(@msg("integrals: nworkers must be ≥ 1, got $(nworkers)")))
    nao = eng.basis.nao
    npair = nao * (nao + 1) ÷ 2
    _check_packed_eri(T, nao, memory_limit_bytes)
    if nworkers > 1
        _check_nworkers(nworkers)
        _check_threads(nworkers - 1)
    end
    eri = zeros(T, npair * (npair + 1) ÷ 2)
    m = ncart(_lmax(eng.basis))
    if nworkers == 1
        _packed_build!(eri, zeros(T, m, m, m, m), eng.workspaces[1], eng, 1, 1)
    else
        L = eng.workspaces[1].L
        job = _PackedBuildJob{T, typeof(eng)}(
            eng, eri, [ERIWorkspace(L, T) for _ in 1:nworkers], [zeros(T, m, m, m, m) for _ in 1:nworkers], nworkers
        )
        workers = ChunkWorkers{_PackedBuildJob{T, typeof(eng)}}(nworkers)
        try
            run_chunks!(workers, job, 1, nworkers)
        finally
            close(workers)
        end
    end
    return PackedERI{T}(nao, eri)
end

# The chunk job of a threaded build: the engine, the store, and the ERI workspace and quartet block
# of each chunk. Chunks write disjoint entries of the store.
struct _PackedBuildJob{T, E}
    eng::E
    eri::Vector{T}
    eris::Vector{ERIWorkspace{T}}
    blocks::Vector{Array{T, 4}}
    nworkers::Int
    _PackedBuildJob{T, E}(eng, eri, eris, blocks, nworkers) where {T, E} = new{T, E}(eng, eri, eris, blocks, nworkers)
end

chunk!(job::_PackedBuildJob, phase::Int, c::Int) =
    _packed_build!(job.eri, job.blocks[c], job.eris[c], job.eng, c, job.nworkers)

# The unique shell quartets of the shell pairs `(a, b)` of chunk `chunk` of `w`, those with
# `mod(pair_index(a, b) − 1, w) + 1 == chunk`, stored into `eri`.
function _packed_build!(
        eri::Vector{T}, block::Array{T, 4}, ws::ERIWorkspace{T}, eng::MDEngine{T}, chunk::Int, w::Int,
    ) where {T}
    shells = eng.basis.shells
    Q = eng.pairs.Q
    th = eng.thresholds
    for a in eachindex(shells), b in 1:a
        mod(pair_index(a, b) - 1, w) + 1 == chunk || continue
        for c in 1:a, d in 1:(c == a ? b : c)
            Q[a, b] * Q[c, d] < th.schwarz && continue
            _packed_quartet!(eri, block, ws, eng, a, b, c, d)
        end
    end
    return nothing
end

# The integrals of the shell quartet `(a b|c d)`, each stored at its canonical position.
function _packed_quartet!(
        eri::Vector{T}, block::Array{T, 4}, ws::ERIWorkspace{T}, eng::MDEngine{T}, a::Int, b::Int, c::Int, d::Int,
    ) where {T}
    shells = eng.basis.shells
    sa, sb, sc, sd = shells[a], shells[b], shells[c], shells[d]
    na, nb, nc, nd = ncart(sa.l), ncart(sb.l), ncart(sc.l), ncart(sd.l)
    buf = view(block, 1:na, 1:nb, 1:nc, 1:nd)
    eri_shell_quartet!(buf, ws, eng, a, b, c, d)
    oa, ob, oc, od = sa.ao_offset, sb.ao_offset, sc.ao_offset, sd.ao_offset
    primitive = eng.thresholds.primitive
    # Within a quartet with equal shells, the elements that are permutations of one another
    # hold one integral: only the one with i ≥ j, k ≥ l and ij ≥ kl is stored.
    for l in 1:nd, k in 1:nc, j in 1:nb, i in 1:na
        (a == b && i < j) && continue
        (c == d && k < l) && continue
        ij, kl = _pair(oa + i, ob + j), _pair(oc + k, od + l)
        (a == c && b == d && ij < kl) && continue
        I = buf[i, j, k, l]
        abs(I) < primitive && continue
        eri[_packed_index(max(ij, kl), min(ij, kl))] = I
    end
    return nothing
end

"""
    jk!(J::NTuple{N,AbstractMatrix}, K::NTuple{N,AbstractMatrix}, store::PackedERI,
        densities::NTuple{N,AbstractMatrix}; want_K::Bool = true) -> nothing

Overwrite `J[n]` and, when `want_K`, `K[n]` with the Coulomb and exchange matrices of
`P = densities[n]` from the integrals of `store`, with the conventions of the integral-direct
`jk!`: `J_μν = Σ_λσ (μν|λσ) P_λσ`, `K_μν = Σ_λσ (μλ|νσ) P_λσ`, no factor ½, no symmetrization,
each density read from its lower triangle only, `N = 1` or `2`, and every matrix indexed through
its own axes. Every nonzero stored integral contributes; there is no density screen.

Throws an `ArgumentError` for other than one or two densities, and a `DimensionMismatch` for a
density, J or (with `want_K`) K matrix that is not `store.nao × store.nao`.
"""
function jk!(
        J::NTuple{N, AbstractMatrix}, K::NTuple{N, AbstractMatrix}, store::PackedERI,
        densities::NTuple{N, AbstractMatrix}; want_K::Bool = true,
    ) where {N}
    1 <= N <= 2 || throw(ArgumentError(@msg("integrals: jk! takes one or two densities, got $(N)")))
    nao = store.nao
    _check_sizes(densities, "density", nao, 1)
    _check_sizes(J, "J", nao, 1)
    want_K && _check_sizes(K, "K", nao, 1)
    _zero!(J)
    if want_K
        _zero!(K)
        _packed_jk!(J, K, store, densities, Val(true))
    else
        _packed_jk!(J, K, store, densities, Val(false))
    end
    return nothing
end

# The serial call is the one chunk of one.
_packed_jk!(Js::Tuple, Ks::Tuple, store::PackedERI, Ps::Tuple, ::Val{doK}) where {doK} =
    _packed_rows!(Js, Ks, store.eri, store.nao, Ps, Val(doK), 1, 1)

# The function-pair rows `ij` of chunk `chunk` of `w`, those with `mod(ij − 1, w) + 1 == chunk`, in
# storage order: `(μ, ν)` with `ν ≤ μ` is the pair `ij`. Row `ij` holds `ij` integrals, so the
# cyclic split gives every chunk nearly the same number.
function _packed_rows!(
        Js::Tuple, Ks::Tuple, eri::Vector{T}, nao::Int, Ps::Tuple, ::Val{doK}, chunk::Int, w::Int,
    ) where {T, doK}
    ij = 0
    for μ in 1:nao, ν in 1:μ
        ij += 1
        mod(ij - 1, w) + 1 == chunk || continue
        _packed_row!(Js, Ks, Ps, eri, _packed_index(ij, 0), μ, ν, Val(doK))
    end
    return nothing
end

# The canonical integrals of the row of the pair `(μ, ν)`, which start after position `p0`: `(λ, σ)`
# runs over the pairs `kl ≤ ij` in order, so the position `p` advances by one per integral.
function _packed_row!(
        Js::Tuple, Ks::Tuple, Ps::Tuple, eri::Vector{T}, p0::Int, μ::Int, ν::Int, ::Val{doK},
    ) where {T, doK}
    half = inv(T(2))
    p = p0
    for λ in 1:μ, σ in 1:(λ == μ ? ν : λ)
        p += 1
        v = eri[p]
        iszero(v) && continue
        w = one(T)
        μ == ν && (w *= half)
        λ == σ && (w *= half)
        (λ == μ && σ == ν) && (w *= half)
        _scatter!(Js, Ks, Ps, w * v, μ, ν, λ, σ, Val(true), Val(doK))
    end
    return nothing
end

# The chunk job of a threaded packed call: the integrals, the number of functions, the density
# copies, the J and K accumulators of each chunk (two per chunk), the number of densities and the
# number of chunks. The phase picks the entry: 1 with K, 2 without.
struct _PackedJob{T}
    eri::Vector{T}
    nao::Int
    dens::Vector{Matrix{T}}
    accJ::Vector{Matrix{T}}
    accK::Vector{Matrix{T}}
    ndens::Int
    nworkers::Int
    _PackedJob{T}(eri, nao, dens, accJ, accK, ndens, nworkers) where {T} =
        new{T}(eri, nao, dens, accJ, accK, ndens, nworkers)
end

"""
    PackedJKWorkspace{T<:AbstractFloat}
    PackedJKWorkspace(store::PackedERI{T}; nworkers::Int = 1, memory_limit_bytes::Int = 2^31) -> PackedJKWorkspace{T}

The Coulomb and exchange matrices of `store` on `nworkers` chunks: `jk!(J, K, ws, densities)` takes
the arguments and gives the matrices of the [`jk!`](@ref) of `store`, differing from them by
summation order only. With `nworkers = w > 1` a call runs on `w` chunks, chunks `1` to `w − 1` on
`w − 1` worker tasks, which the constructor starts, and chunk `w` on the calling task. Chunk `c`
visits the function-pair rows `ij` of the store with `mod(ij − 1, w) + 1 == c`, in storage order,
into its own J/K accumulator pair, and `J` and `K` are the sums of the accumulators in chunk order
`1:w`; so results are `==` across calls with the same `w`. Each worker sleeps in the OS between calls
and keeps its thread until `close(ws)` or until `ws` is garbage collected, so every worker of every
open threaded workspace needs a thread of the default pool besides the calling one. With
`nworkers = 1` the call is that of `store`, on the calling task alone. A threaded workspace holds
`4 w + 2` matrices of `nao²` elements (a J/K pair per worker for up to two densities, and two
density copies); the memory check counts them with the bytes of the store. A workspace serves one
call at a time.

Throws an `ArgumentError` for `nworkers < 1`, for a store and buffers that need more than
`memory_limit_bytes` (`"integrals: PackedJKWorkspace needs … bytes for w workers, above
memory_limit_bytes = …"`), and for `nworkers` above `Threads.nthreads(:default)` or when the open
threaded workspaces keep the threads the workers need, checked in that order.
"""
mutable struct PackedJKWorkspace{T <: AbstractFloat}
    const store::PackedERI{T}
    const nworkers::Int
    const accJ::Vector{Matrix{T}}
    const accK::Vector{Matrix{T}}
    const dens::Vector{Matrix{T}}
    const workers::Union{Nothing, ChunkWorkers{_PackedJob{T}}}
    @atomic busy::Bool
    PackedJKWorkspace{T}(store, nworkers, accJ, accK, dens, workers, busy) where {T} =
        new{T}(store, nworkers, accJ, accK, dens, workers, busy)
end

function PackedJKWorkspace(store::PackedERI{T}; nworkers::Int = 1, memory_limit_bytes::Int = 2^31) where {T <: AbstractFloat}
    nworkers >= 1 || throw(ArgumentError(@msg("integrals: nworkers must be ≥ 1, got $(nworkers)")))
    nao = store.nao
    nworkers > 1 && _check_packed_workspace(T, nao, nworkers, memory_limit_bytes)
    nacc = nworkers > 1 ? 2nworkers : 0
    accJ = [zeros(T, nao, nao) for _ in 1:nacc]
    accK = [zeros(T, nao, nao) for _ in 1:nacc]
    dens = [zeros(T, nao, nao) for _ in 1:(nworkers > 1 ? 2 : 0)]
    workers = nworkers > 1 ? ChunkWorkers{_PackedJob{T}}(nworkers) : nothing
    return PackedJKWorkspace{T}(store, nworkers, accJ, accK, dens, workers, false)
end

# The bytes of the packed store of `nao` functions in `T` and of the buffers of a threaded workspace
# of `nworkers` workers on it.
_packed_jk_bytes(::Type{T}, nao::Int, nworkers::Int) where {T} =
    _packed_eri_bytes(T, nao) + (nworkers > 1 ? widemul((4nworkers + 2) * nao * nao, sizeof(T)) : 0)

# Throws unless the store and the buffers of a threaded workspace of `nworkers > 1` workers fit
# `memory_limit_bytes`, then unless the default pool has a thread for each chunk.
function _check_packed_workspace(::Type{T}, nao::Int, nworkers::Int, memory_limit_bytes::Int) where {T}
    bytes = _packed_jk_bytes(T, nao, nworkers)
    bytes <= memory_limit_bytes || throw(
        ArgumentError(
            @msg("integrals: PackedJKWorkspace needs $(string(bytes)) bytes for $(nworkers) workers, above memory_limit_bytes = $(memory_limit_bytes)")
        )
    )
    _check_nworkers(nworkers)
    return nothing
end

function _acquire_packed!(ws::PackedJKWorkspace)
    (@atomicswap ws.busy = true) &&
        throw(ArgumentError("integrals: the PackedJKWorkspace is in use by another call; a workspace serves one call at a time"))
    return nothing
end

_release_packed!(ws::PackedJKWorkspace) = (@atomic ws.busy = false; nothing)

"""
    park!(ws::PackedJKWorkspace) -> nothing
    unpark!(ws::PackedJKWorkspace) -> nothing

Stop the worker tasks of a threaded `PackedJKWorkspace` and free their threads, so that a call on `ws`
throws until `unpark!(ws)` starts them again, which throws when their threads are no longer free
(see [`park!(::ChunkWorkers)`](@ref park!)). A serial workspace does nothing. Both throw an
`ArgumentError` while a call runs on `ws`.
"""
function park!(ws::PackedJKWorkspace)
    _acquire_packed!(ws)
    try
        isnothing(ws.workers) || park!(ws.workers)
    finally
        _release_packed!(ws)
    end
    return nothing
end

function unpark!(ws::PackedJKWorkspace)
    _acquire_packed!(ws)
    try
        isnothing(ws.workers) || unpark!(ws.workers)
    finally
        _release_packed!(ws)
    end
    return nothing
end

"""
    close(ws::PackedJKWorkspace) -> nothing

Stop the worker tasks of a threaded `PackedJKWorkspace` and free their threads; every later call on
`ws` throws an `ArgumentError` from the worker pool. Closing a closed or a serial workspace does
nothing. Throws an `ArgumentError` while a call runs on `ws`.
"""
function Base.close(ws::PackedJKWorkspace)
    _acquire_packed!(ws)
    try
        workers = ws.workers
        isnothing(workers) || close(workers)
    finally
        _release_packed!(ws)
    end
    return nothing
end

"""
    jk!(J::NTuple{N,AbstractMatrix}, K::NTuple{N,AbstractMatrix}, ws::PackedJKWorkspace,
        densities::NTuple{N,AbstractMatrix}; want_K::Bool = true) -> nothing

The [`jk!`](@ref) of `ws.store`, on the chunks of `ws`. Throws as `jk!` of the store does, and an
`ArgumentError` when another call is running on `ws` or when `ws` is threaded and closed or parked.
"""
function jk!(
        J::NTuple{N, AbstractMatrix}, K::NTuple{N, AbstractMatrix}, ws::PackedJKWorkspace,
        densities::NTuple{N, AbstractMatrix}; want_K::Bool = true,
    ) where {N}
    isnothing(ws.workers) && return jk!(J, K, ws.store, densities; want_K)
    1 <= N <= 2 || throw(ArgumentError(@msg("integrals: jk! takes one or two densities, got $(N)")))
    nao = ws.store.nao
    _check_sizes(densities, "density", nao, 1)
    _check_sizes(J, "J", nao, 1)
    want_K && _check_sizes(K, "K", nao, 1)
    _acquire_packed!(ws)
    try
        if want_K
            _packed_threaded!(J, K, ws, densities, Val(true))
        else
            _packed_threaded!(J, K, ws, densities, Val(false))
        end
    finally
        _release_packed!(ws)
    end
    return nothing
end

function _packed_threaded!(Js::Tuple, Ks::Tuple, ws::PackedJKWorkspace{T}, Ps::Tuple, ::Val{doK}) where {T, doK}
    w = ws.nworkers
    _copy_lower!(ws.dens, Ps, 1)
    job = _PackedJob{T}(ws.store.eri, ws.store.nao, ws.dens, ws.accJ, ws.accK, length(Ps), w)
    run_chunks!(ws.workers::ChunkWorkers{_PackedJob{T}}, job, doK ? 1 : 2, w)
    _reduce!(Js, ws.accJ, w, 1)
    doK && _reduce!(Ks, ws.accK, w, 1)
    return nothing
end

function chunk!(job::_PackedJob, phase::Int, c::Int)
    k = 2(c - 1)
    if job.ndens == 1
        return _packed_chunk!(job, phase, c, (job.dens[1],), (job.accJ[k + 1],), (job.accK[k + 1],))
    end
    return _packed_chunk!(job, phase, c, (job.dens[1], job.dens[2]), (job.accJ[k + 1], job.accJ[k + 2]), (job.accK[k + 1], job.accK[k + 2]))
end

# Chunk `c` of a threaded call into its accumulators `Js` and `Ks`; `Ks` is left alone without K.
function _packed_chunk!(job::_PackedJob, phase::Int, c::Int, Ps::Tuple, Js::Tuple, Ks::Tuple)
    _zero!(Js)
    if phase == 1
        _zero!(Ks)
        _packed_rows!(Js, Ks, job.eri, job.nao, Ps, Val(true), c, job.nworkers)
    else
        _packed_rows!(Js, Ks, job.eri, job.nao, Ps, Val(false), c, job.nworkers)
    end
    return nothing
end
