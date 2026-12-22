# The Coulomb and exchange matrices of a stack of densities in one pass over the two-electron
# integrals, and the density-fitted exchange of general densities: the linear-response operators of
# the coupled-perturbed equations.

# The chunk job of a call: the integral source (an `MDEngine` or a `PackedERI`), each chunk's ERI
# workspace and quartet block (none for a packed store) and its J and K accumulators, the density
# copy, the shell-pair maxima, the matrices of a small batch on a packed store (`_small_rows!`), the number of densities and the number of
# chunks. The phase picks the terms: 1 J and K, 2 J alone, and 3 and 4 the same for a small batch.
struct _JKRJob{T, S}
    src::S
    eris::Vector{ERIWorkspace{T}}
    blocks::Vector{Array{T, 4}}
    accJ::Vector{Array{T, 3}}
    accK::Vector{Array{T, 3}}
    dens::Array{T, 3}
    pmax::Matrix{T}
    small::Vector{Matrix{T}}
    nd::Int
    nworkers::Int
    _JKRJob{T, S}(src, eris, blocks, accJ, accK, dens, pmax, small, nd, nworkers) where {T, S} =
        new{T, S}(src, eris, blocks, accJ, accK, dens, pmax, small, nd, nworkers)
end

"""
    JKResponseWorkspace{T<:AbstractFloat,S}
    JKResponseWorkspace(eng::MDEngine{T}, nao::Int; nmax::Int, nworkers::Int = 1) -> JKResponseWorkspace{T}
    JKResponseWorkspace(store::PackedERI{T}, nao::Int; nmax::Int, nworkers::Int = 1) -> JKResponseWorkspace{T}

Scratch of [`jk_response!`](@ref) for up to `nmax` densities of `nao` functions at once, on the
integral-direct engine `eng` or the packed store `store`, which it keeps and which every call must
pass again. It holds a copy of the densities and, for each of the `nworkers` chunks, a J and a K
accumulator, each `nmax × nao × nao` with the density index running fastest, so that the loop over
the densities of one integral reads and writes contiguous memory: `(2 nworkers + 1) nmax nao²
sizeof(T)` bytes (`nmax = 36`, `nao = 1000`, one chunk, Float64: 864 MB), besides the shell-pair
maxima and, on an engine, an [`ERIWorkspace`](@ref) and a quartet block per chunk. On a packed store a call for one or two symmetric
densities takes the loop of [`jk!`](@ref), which is faster than the batched one there, on `min(nmax, 2) (2 nworkers + 1) nao²` values more.

With `nworkers = w > 1`, a call runs on `w` chunks as a [`JKWorkspace`](@ref) or a
[`PackedJKWorkspace`](@ref) splits its loop (shell pairs of the engine, function-pair rows of the
store): chunks `1` to `w − 1` on `w − 1` worker tasks, which the constructor starts, and chunk `w`
on the calling task, each into its own accumulators, summed in chunk order `1:w`; so results are
`==` across calls with the same `w`. Each worker keeps its thread until `close(ws)` or until `ws`
is garbage collected. A workspace serves one call at a time.

Throws a `DimensionMismatch` when `nao` is not the number of functions of the source, and an
`ArgumentError` for `nmax < 1`, `nworkers < 1`, `nworkers` above `Threads.nthreads(:default)`, and
when the open threaded workspaces keep the threads the workers need.
"""
mutable struct JKResponseWorkspace{T <: AbstractFloat, S}
    const src::S
    const nao::Int
    const nmax::Int
    const nworkers::Int
    const eris::Vector{ERIWorkspace{T}}
    const blocks::Vector{Array{T, 4}}
    const accJ::Vector{Array{T, 3}}
    const accK::Vector{Array{T, 3}}
    const dens::Array{T, 3}
    const pmax::Matrix{T}
    const small::Vector{Matrix{T}}
    const workers::Union{Nothing, ChunkWorkers{_JKRJob{T, S}}}
    @atomic busy::Bool
    JKResponseWorkspace{T, S}(src, nao, nmax, nworkers, eris, blocks, accJ, accK, dens, pmax, small, workers, busy) where {T, S} =
        new{T, S}(src, nao, nmax, nworkers, eris, blocks, accJ, accK, dens, pmax, small, workers, busy)
end

function JKResponseWorkspace(eng::MDEngine{T}, nao::Int; nmax::Int, nworkers::Int = 1) where {T <: AbstractFloat}
    _check_response_args(eng.basis.nao, nao, nmax, nworkers)
    n = ncart(_lmax(eng.basis))
    L = eng.workspaces[1].L
    eris = [ERIWorkspace(L, T) for _ in 1:nworkers]
    blocks = [zeros(T, n, n, n, n) for _ in 1:nworkers]
    nsh = length(eng.basis.shells)
    return _response_workspace(eng, nao, nmax, nworkers, eris, blocks, zeros(T, nsh, nsh), Matrix{T}[])
end

function JKResponseWorkspace(store::PackedERI{T}, nao::Int; nmax::Int, nworkers::Int = 1) where {T <: AbstractFloat}
    _check_response_args(store.nao, nao, nmax, nworkers)
    # Two density copies, then per chunk two J and two K accumulators; those of the second density are empty when no batch holds two.
    n(i) = isodd(i) || nmax > 1 ? nao : 0
    small = [zeros(T, n(i), n(i)) for i in 1:(4 * nworkers + 2)]
    return _response_workspace(store, nao, nmax, nworkers, ERIWorkspace{T}[], Array{T, 4}[], zeros(T, 0, 0), small)
end

function _check_response_args(nsrc::Int, nao::Int, nmax::Int, nworkers::Int)
    nao == nsrc || throw(DimensionMismatch(@msg("integrals: nao = $(nao), the basis has $(nsrc) functions")))
    nmax >= 1 || throw(ArgumentError(@msg("integrals: nmax must be ≥ 1, got $(nmax)")))
    nworkers >= 1 || throw(ArgumentError(@msg("integrals: nworkers must be ≥ 1, got $(nworkers)")))
    nworkers > 1 && _check_nworkers(nworkers)
    return nothing
end

function _response_workspace(
        src::S, nao::Int, nmax::Int, nworkers::Int, eris::Vector{ERIWorkspace{T}}, blocks::Vector{Array{T, 4}},
        pmax::Matrix{T}, small::Vector{Matrix{T}},
    ) where {T, S}
    accJ = [zeros(T, nmax, nao, nao) for _ in 1:nworkers]
    accK = [zeros(T, nmax, nao, nao) for _ in 1:nworkers]
    workers = nworkers > 1 ? ChunkWorkers{_JKRJob{T, S}}(nworkers) : nothing
    return JKResponseWorkspace{T, S}(src, nao, nmax, nworkers, eris, blocks, accJ, accK, zeros(T, nmax, nao, nao), pmax, small, workers, false)
end

function _acquire_response!(ws::JKResponseWorkspace)
    (@atomicswap ws.busy = true) &&
        throw(ArgumentError("integrals: the JKResponseWorkspace is in use by another call; a workspace serves one call at a time"))
    return nothing
end

_release_response!(ws::JKResponseWorkspace) = (@atomic ws.busy = false; nothing)

"""
    close(ws::JKResponseWorkspace) -> nothing

Stop the worker tasks of a threaded `JKResponseWorkspace` and free their threads; every later call
on `ws` throws an `ArgumentError` from the worker pool. Closing a closed or a serial workspace does
nothing. Throws an `ArgumentError` while a call runs on `ws`.
"""
function Base.close(ws::JKResponseWorkspace)
    _acquire_response!(ws)
    try
        workers = ws.workers
        isnothing(workers) || close(workers)
    finally
        _release_response!(ws)
    end
    return nothing
end

"""
    jk_response!(J::AbstractArray{<:Any,3}, K::AbstractArray{<:Any,3}, ws::JKResponseWorkspace,
                 src::Union{MDEngine,PackedERI}, D::AbstractArray{T,3};
                 want_K::Bool = true, antisymmetric::Bool = false) -> (J, K)

Overwrite `J[:, :, k]` with the Coulomb matrix `J_μν = Σ_λσ (μν|λσ) P_λσ` and, when `want_K`,
`K[:, :, k]` with the exchange matrix `K_μν = Σ_λσ (μλ|νσ) P_λσ` of `P = D[:, :, k]`, for every
`k ∈ axes(D, 3)`, at most `ws.nmax` densities, with the conventions of [`jk!`](@ref): no factor ½,
each density read from its lower triangle `P_μν, μ ≥ ν` only, every array indexed through its own
axes. Every integral is computed (engine) or read (store) once and contracted with all the
densities.

With `antisymmetric = true`, `P` is the antisymmetric part `(D_k − D_kᵀ)/2` of each slice, read
from both triangles; `J` is zero and `K` is the antisymmetric exchange matrix of `P`.

On an engine, the shell quartets, the Schwarz screen, the density screen and the integral skip
are those of `jk!` on the engine, with the shell-pair density maximum `P_ab` the largest `|P_μν|`
of the pair's block over all the densities: a quartet is kept for every density when it is kept for
one. On a store, every nonzero stored integral contributes. Each integral `(μν|λσ)` of weight `w`
adds `2 w P_λσ` to `J_μν`, `2 w P_μν` to `J_λσ`, and `w P_νσ`, `w P_μσ`, `w P_νλ`, `w P_μλ` to
`K_μλ`, `K_νλ`, `K_μσ`, `K_νσ` of an accumulator `A`; the results are `J = A_J + A_Jᵀ` and
`K = A_K ± A_Kᵀ` (`−` for antisymmetric densities), which equal the sums of `jk!`'s eight
permutations up to summation order.

Throws an `ArgumentError` if `ws` was built for another source, for more than `ws.nmax` densities,
if another call is running on `ws`, or if `ws` is threaded and closed, and a `DimensionMismatch`
for a `D` whose slices are not `nao × nao` or a `J` or (with `want_K`) `K` whose axes differ from
those of `D`.
"""
function jk_response!(
        J::AbstractArray{<:Any, 3}, K::AbstractArray{<:Any, 3}, ws::JKResponseWorkspace{T},
        src::Union{MDEngine{T}, PackedERI{T}}, D::AbstractArray{T, 3}; want_K::Bool = true,
        antisymmetric::Bool = false,
    ) where {T}
    ws.src === src || throw(ArgumentError("integrals: the JKResponseWorkspace belongs to another integral source"))
    nao = ws.nao
    (size(D, 1) == nao && size(D, 2) == nao) ||
        throw(DimensionMismatch(@msg("integrals: D is $(size(D, 1))×$(size(D, 2))×$(size(D, 3)), the basis has $(nao) functions")))
    nd = size(D, 3)
    nd <= ws.nmax || throw(ArgumentError(@msg("integrals: $(nd) densities, above nmax = $(ws.nmax) of the JKResponseWorkspace")))
    axes(J) == axes(D) || throw(DimensionMismatch(@msg("integrals: J has axes $(string(axes(J))), D has $(string(axes(D)))")))
    want_K && (axes(K) == axes(D) || throw(DimensionMismatch(@msg("integrals: K has axes $(string(axes(K))), D has $(string(axes(D)))"))))
    _acquire_response!(ws)
    try
        if !antisymmetric && nd <= _small_batch(ws.src)
            _small_response!(J, K, ws, D, nd, want_K)
            return (J, K)
        end
        if antisymmetric
            fill!(J, zero(eltype(J)))
            want_K || return (J, K)
            _copy_antisymmetric!(ws.dens, D)
        else
            _copy_batch_lower!(ws.dens, D)
        end
        _response_pmax!(ws.pmax, ws.src, ws.dens, nd)
        job = _JKRJob{T, typeof(ws.src)}(ws.src, ws.eris, ws.blocks, ws.accJ, ws.accK, ws.dens, ws.pmax, ws.small, nd, ws.nworkers)
        phase = want_K ? 1 : 2
        w = ws.nworkers
        if w == 1
            chunk!(job, phase, 1)
        else
            run_chunks!(ws.workers::ChunkWorkers{_JKRJob{T, typeof(ws.src)}}, job, phase, w)
        end
        antisymmetric || _symmetrize_out!(J, ws.accJ, nd, w, true)
        want_K && _symmetrize_out!(K, ws.accK, nd, w, !antisymmetric)
    finally
        _release_response!(ws)
    end
    return (J, K)
end

# The largest batch of symmetric densities that the loop of `jk!` serves: on a packed store of benzene/6-31G one density takes it half the
# time of the batched loop.
_small_batch(::MDEngine) = 0
_small_batch(::PackedERI) = 2

# A batch of one or two symmetric densities by the row loop of `jk!`: the matrices `ws.small` hold the density copies (1 and 2) and, for chunk
# `c`, J (`4c − 1`, `4c`) and K (`4c + 1`, `4c + 2`) in their lower triangles, summed in chunk order.
function _small_response!(J::AbstractArray, K::AbstractArray, ws::JKResponseWorkspace{T, S}, D::AbstractArray, nd::Int, want_K::Bool) where {T, S}
    o1, o2, o3 = firstindex(D, 1) - 1, firstindex(D, 2) - 1, firstindex(D, 3) - 1
    for k in 1:nd
        P = ws.small[k]
        for ν in axes(P, 2), μ in axes(P, 1)
            i, j = μ >= ν ? (μ, ν) : (ν, μ)
            P[μ, ν] = D[o1 + i, o2 + j, o3 + k]
        end
    end
    job = _JKRJob{T, S}(ws.src, ws.eris, ws.blocks, ws.accJ, ws.accK, ws.dens, ws.pmax, ws.small, nd, ws.nworkers)
    phase, w = want_K ? 3 : 4, ws.nworkers
    w == 1 ? chunk!(job, phase, 1) : run_chunks!(ws.workers::ChunkWorkers{_JKRJob{T, S}}, job, phase, w)
    for k in 1:nd
        _sum_small!(J, ws.small, 2 + k, k, w)
        want_K && _sum_small!(K, ws.small, 4 + k, k, w)
    end
    return nothing
end

# `M[:, :, k]`, symmetric, from the lower triangles of `small[first]`, `small[first + 4]`, … of the `w` chunks.
function _sum_small!(M::AbstractArray, small::Vector{Matrix{T}}, first::Int, k::Int, w::Int) where {T}
    o1, o2, o3 = firstindex(M, 1) - 1, firstindex(M, 2) - 1, firstindex(M, 3) - 1
    n = size(M, 1)
    for ν in 1:n, μ in ν:n
        t = zero(T)
        for c in 1:w
            t += small[first + 4 * (c - 1)][μ, ν]
        end
        M[o1 + μ, o2 + ν, o3 + k] = t
        M[o1 + ν, o2 + μ, o3 + k] = t
    end
    return M
end

_small_chunk!(::_JKRJob{T, <:MDEngine}, doK::Bool, c::Int) where {T} = nothing
function _small_chunk!(job::_JKRJob{T, PackedERI{T}}, doK::Bool, c::Int) where {T}
    s, o = job.small, 4 * c - 2
    if job.nd == 1
        _small_rows!((s[o + 1],), (s[o + 3],), (s[1],), job, doK, c)
    else
        _small_rows!((s[o + 1], s[o + 2]), (s[o + 3], s[o + 4]), (s[1], s[2]), job, doK, c)
    end
    return nothing
end

function _small_rows!(Js::Tuple, Ks::Tuple, Ps::Tuple, job::_JKRJob{T, PackedERI{T}}, doK::Bool, c::Int) where {T}
    _zero!(Js)
    if doK
        _zero!(Ks)
        _packed_rows!(Js, Ks, job.src.eri, job.src.nao, Ps, Val(true), c, job.nworkers)
    else
        _packed_rows!(Js, Ks, job.src.eri, job.src.nao, Ps, Val(false), c, job.nworkers)
    end
    return nothing
end

# dens[k, μ, ν] = D[μ, ν, k] read from the lower triangle of each slice, through the axes of `D`.
function _copy_batch_lower!(dens::Array{T, 3}, D::AbstractArray) where {T}
    o1, o2, o3 = firstindex(D, 1) - 1, firstindex(D, 2) - 1, firstindex(D, 3) - 1
    n = size(D, 1)
    for ν in 1:n, μ in 1:n
        i, j = μ >= ν ? (μ, ν) : (ν, μ)
        for k in 1:size(D, 3)
            dens[k, μ, ν] = D[o1 + i, o2 + j, o3 + k]
        end
    end
    return dens
end

# dens[k, μ, ν] = (D[μ, ν, k] − D[ν, μ, k]) / 2, through the axes of `D`.
function _copy_antisymmetric!(dens::Array{T, 3}, D::AbstractArray) where {T}
    o1, o2, o3 = firstindex(D, 1) - 1, firstindex(D, 2) - 1, firstindex(D, 3) - 1
    n = size(D, 1)
    half = inv(T(2))
    for ν in 1:n, μ in 1:n, k in 1:size(D, 3)
        dens[k, μ, ν] = (D[o1 + μ, o2 + ν, o3 + k] - D[o1 + ν, o2 + μ, o3 + k]) * half
    end
    return dens
end

# pm[a, b] = max over the densities and the block of the shell pair (a, b) of |dens[k, μ, ν]|; a
# packed store has no density screen.
_response_pmax!(pm::Matrix, ::PackedERI, dens::Array, nd::Int) = pm
function _response_pmax!(pm::Matrix{T}, eng::MDEngine, dens::Array{T, 3}, nd::Int) where {T}
    shells = eng.basis.shells
    for b in eachindex(shells), a in b:lastindex(shells)
        sa, sb = shells[a], shells[b]
        m = zero(T)
        for j in 1:ncart(sb.l), i in 1:ncart(sa.l), k in 1:nd
            m = max(m, abs(dens[k, sa.ao_offset + i, sb.ao_offset + j]), abs(dens[k, sb.ao_offset + j, sa.ao_offset + i]))
        end
        pm[a, b] = pm[b, a] = m
    end
    return pm
end

# M[μ, ν, k] = a + s b with a = Σ_c acc[c][k, μ, ν] and b = Σ_c acc[c][k, ν, μ] (sign `s` = ±1 by
# `sym`), each summed in chunk order, through the axes of `M`.
function _symmetrize_out!(M::AbstractArray, acc::Vector{Array{T, 3}}, nd::Int, w::Int, sym::Bool) where {T}
    o1, o2, o3 = firstindex(M, 1) - 1, firstindex(M, 2) - 1, firstindex(M, 3) - 1
    n = size(M, 1)
    for ν in 1:n, μ in 1:n, k in 1:nd
        a = zero(T)
        b = zero(T)
        for c in 1:w
            A = acc[c]
            a += A[k, μ, ν]
            b += A[k, ν, μ]
        end
        M[o1 + μ, o2 + ν, o3 + k] = sym ? a + b : a - b
    end
    return M
end

function chunk!(job::_JKRJob{T}, phase::Int, c::Int) where {T}
    phase > 2 && return _small_chunk!(job, phase == 3, c)
    AJ, AK, nd = job.accJ[c], job.accK[c], job.nd
    _zero_rows!(AJ, nd)
    phase == 1 && _zero_rows!(AK, nd)
    if phase == 1
        _response_loop!(AJ, AK, job, Val(true), c)
    else
        _response_loop!(AJ, AK, job, Val(false), c)
    end
    return nothing
end

function _zero_rows!(A::Array{T, 3}, nd::Int) where {T}
    for j in axes(A, 3), i in axes(A, 2), k in 1:nd
        A[k, i, j] = zero(T)
    end
    return A
end

# The shell quartets of chunk `c` of the engine, in the order, with the screens and weights, of
# `jk!`'s `_quartets!`.
function _response_loop!(
        AJ::Array{T, 3}, AK::Array{T, 3}, job::_JKRJob{T, <:MDEngine}, ::Val{doK}, chunk::Int,
    ) where {T, doK}
    eng = job.src
    eri, block, pm, w, D, nd = job.eris[chunk], job.blocks[chunk], job.pmax, job.nworkers, job.dens, job.nd
    shells = eng.basis.shells
    Q = eng.pairs.Q
    th = eng.thresholds
    half = inv(T(2))
    for a in eachindex(shells), b in 1:a
        mod(pair_index(a, b) - 1, w) + 1 == chunk || continue
        sa, sb = shells[a], shells[b]
        Qab = Q[a, b]
        for c in 1:a
            sc = shells[c]
            for d in 1:(c == a ? b : c)
                q = Qab * Q[c, d]
                q < th.schwarz && continue
                q * _pmax(_JKScreen(), pm, a, b, c, d) < th.density && continue
                sd = shells[d]
                wt = one(T)
                a == b && (wt *= half)
                c == d && (wt *= half)
                (a == c && b == d) && (wt *= half)
                na, nb, nc, ndd = ncart(sa.l), ncart(sb.l), ncart(sc.l), ncart(sd.l)
                buf = view(block, 1:na, 1:nb, 1:nc, 1:ndd)
                eri_shell_quartet!(buf, eri, eng, a, b, c, d)
                oa, ob, oc, od = sa.ao_offset, sb.ao_offset, sc.ao_offset, sd.ao_offset
                for l in 1:ndd, k in 1:nc, j in 1:nb, i in 1:na
                    v = buf[i, j, k, l]
                    abs(v) < th.primitive && continue
                    _scatter_batch!(AJ, AK, D, nd, wt * v, oa + i, ob + j, oc + k, od + l, Val(doK))
                end
            end
        end
    end
    return nothing
end

# The function-pair rows of chunk `c` of the store, in the order and with the weights of the packed
# `jk!`.
function _response_loop!(
        AJ::Array{T, 3}, AK::Array{T, 3}, job::_JKRJob{T, PackedERI{T}}, ::Val{doK}, chunk::Int,
    ) where {T, doK}
    eri, nao, w, D, nd = job.src.eri, job.src.nao, job.nworkers, job.dens, job.nd
    half = inv(T(2))
    ij = 0
    for μ in 1:nao, ν in 1:μ
        ij += 1
        mod(ij - 1, w) + 1 == chunk || continue
        p = _packed_index(ij, 0)
        for λ in 1:μ, σ in 1:(λ == μ ? ν : λ)
            p += 1
            v = eri[p]
            iszero(v) && continue
            wt = one(T)
            μ == ν && (wt *= half)
            λ == σ && (wt *= half)
            (λ == μ && σ == ν) && (wt *= half)
            _scatter_batch!(AJ, AK, D, nd, wt * v, μ, ν, λ, σ, Val(doK))
        end
    end
    return nothing
end

# The terms of one weighted integral `v = (μν|λσ)` for every density of the batch, one pass over the
# batch per term: a single loop with all six updates stays scalar, since the vectorizer cannot rule
# out overlap between the columns.
@inline function _scatter_batch!(
        AJ::Array{T, 3}, AK::Array{T, 3}, D::Array{T, 3}, nd::Int, v::T, μ::Int, ν::Int, λ::Int, σ::Int, ::Val{doK},
    ) where {T, doK}
    v2 = v + v
    _batch_axpy!(AJ, μ, ν, v2, D, λ, σ, nd)
    _batch_axpy!(AJ, λ, σ, v2, D, μ, ν, nd)
    if doK
        _batch_axpy!(AK, μ, λ, v, D, ν, σ, nd)
        _batch_axpy!(AK, ν, λ, v, D, μ, σ, nd)
        _batch_axpy!(AK, μ, σ, v, D, ν, λ, nd)
        _batch_axpy!(AK, ν, σ, v, D, μ, λ, nd)
    end
    return nothing
end

# A[1:nd, i, j] += s D[1:nd, k, l]. The two ranges are checked first, so the loop runs without
# per-element bounds checks, which would keep it from vectorizing: with them, `jk_response!` on 36
# densities of benzene/6-31G takes 1.17 times as long on an engine and 2.25 times on a packed store.
@inline function _batch_axpy!(A::Array{T, 3}, i::Int, j::Int, s::T, D::Array{T, 3}, k::Int, l::Int, nd::Int) where {T}
    checkbounds(A, 1:nd, i, j)
    checkbounds(D, 1:nd, k, l)
    @inbounds for m in 1:nd
        A[m, i, j] += s * D[m, k, l]
    end
    return nothing
end

"""
    ri_exchange_density!(K::AbstractArray{<:Any,3}, ctx::RIContext{T}, D::AbstractArray{T,3}) -> K

Overwrite `K[:, :, k]` with the density-fitted exchange matrix `K_k = Σ_P B^P D_k B^P` of the
square matrix `D_k = D[:, :, k]`, symmetric or not, for every `k ∈ axes(D, 3)`, where
`B^P_μν = Σ_A (μν|A) V^{-1/2}_{AP}` with the `V^{-1/2}` of [`ri_exchange!`](@ref) (`λ^{-1/2}` on
the eigenvalues above [`RI_INVSQRT_CUTOFF`](@ref)); for `D_k = C Cᵀ` this is `ri_exchange!` of the
orbitals `C`. Each `B^P` is formed once, from the in-core three-center integrals, and applied to
every density: `2 naux nao³` multiply-adds per density, through BLAS.

`K` and `D` are one-based (`Base.require_one_based_indexing`). Throws an `ArgumentError` for a
direct (not in-core) context, while another call runs on `ctx`, and a `DimensionMismatch` for a `D`
whose slices are not `nao × nao` or a `K` of another size than `D`.
"""
function ri_exchange_density!(K::AbstractArray{<:Any, 3}, ctx::RIContext{T}, D::AbstractArray{T, 3}) where {T}
    Base.require_one_based_indexing(K, D)
    nao = ctx.eng.basis.nao
    (size(D, 1) == nao && size(D, 2) == nao) ||
        throw(DimensionMismatch(@msg("integrals: D is $(size(D, 1))×$(size(D, 2))×$(size(D, 3)), the basis has $(nao) functions")))
    size(K) == size(D) || throw(DimensionMismatch(@msg("integrals: K is $(string(size(K))), D is $(string(size(D)))")))
    ctx.in_core || throw(ArgumentError("integrals: ri_exchange_density! needs an in-core RIContext"))
    _acquire_ri!(ctx)
    try
        fill!(K, zero(eltype(K)))
        M, Tm = ctx.M, ctx.Kbuf
        for P in axes(ctx.Vinvhalf, 2)
            # B^P packed into `Pp`, then unpacked into `M`.
            mul!(ctx.Pp, ctx.B, view(ctx.Vinvhalf, :, P))
            _unpack!(M, ctx.Pp)
            for k in axes(D, 3)
                mul!(Tm, M, view(D, :, :, k))
                mul!(view(K, :, :, k), Tm, M, true, true)
            end
        end
    finally
        _release_ri!(ctx)
    end
    return K
end
