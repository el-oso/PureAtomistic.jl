# Integral-direct Coulomb and exchange matrices over the unique shell quartets of an `MDEngine`,
# and the contract of the two-electron integral engines.

# The chunk job of a threaded call: the engine, the workers' scratch and accumulators, the density
# copies and their shell-pair maxima, the screen counts of each chunk, the number of densities and
# the number of chunks. The phase picks the entry: 1 `jk!`, 2 `jk!` without K, 3 `coulomb!`,
# 4 `exchange!`.
struct _JKJob{T, E}
    eng::E
    eris::Vector{ERIWorkspace{T}}
    blocks::Vector{Array{T, 4}}
    accJ::Vector{Matrix{T}}
    accK::Vector{Matrix{T}}
    dens::Vector{Matrix{T}}
    pmax::Matrix{T}
    counts::Matrix{Int}
    ndens::Int
    nworkers::Int
    _JKJob{T, E}(eng, eris, blocks, accJ, accK, dens, pmax, counts, ndens, nworkers) where {T, E} =
        new{T, E}(eng, eris, blocks, accJ, accK, dens, pmax, counts, ndens, nworkers)
end

"""
    JKWorkspace{T<:AbstractFloat,E}
    JKWorkspace(eng::MDEngine{T}; nworkers::Int = 1, memory_limit_bytes::Int = 2^31) -> JKWorkspace{T}

Scratch of [`jk!`](@ref), [`coulomb!`](@ref) and [`exchange!`](@ref) on the engine `eng`, which
it keeps and which every call must pass again (the engine is never mutated): the shell-pair
density maxima `pmax` (`nshell × nshell`) and, for each of the `nworkers` workers, an
[`ERIWorkspace`](@ref) and a quartet block buffer (`ncart(lmax)^4`), of which each shell quartet
uses a one-based view of its own size.

With `nworkers = w > 1`, a call runs on `w` chunks: chunks `1` to `w − 1` on `w − 1` worker
tasks, which the constructor starts, and chunk `w` on the calling task. Chunk `c` visits the
shell pairs `(a, b)` with `mod(pair_index(a, b) − 1, w) + 1 == c`, in the serial quartet order,
into its own J/K accumulator pair, and `J` and `K` are the sums of the accumulators in chunk order
`1:w`; so results are `==` across calls with the same `w`, and differ from the serial ones by
summation order only. Each worker sleeps in the OS between calls and keeps its thread until
`close(ws)` or until `ws` is garbage collected, so every worker of every open threaded workspace
needs a thread of the default pool besides the calling one. A threaded workspace holds `4 w`
accumulators (a J/K pair per worker for up to two densities) and two density copies,
`(4 w + 2) nao² sizeof(T)` bytes (`w = 4`, `nao = 1000`, Float64: 144 MB), besides the `w` ERI
workspaces and block buffers, `pmax` and the screen counts; the memory check counts all of them.
A workspace serves one call at a time.

The fields `nschwarz::Int` and `ndensity::Int` are diagnostics: the numbers of unique shell
quartets the last call of `jk!`, `coulomb!` or `exchange!` skipped by the Schwarz screen and by
the density screen.

Throws an `ArgumentError` for `nworkers < 1`, for a threaded workspace whose buffers need more
than `memory_limit_bytes`, and for `nworkers` above `Threads.nthreads(:default)`, checked in that
order, and when the open threaded workspaces keep the threads the workers need.
"""
mutable struct JKWorkspace{T <: AbstractFloat, E <: MDEngine{T}}
    const eng::E
    const nworkers::Int
    const eris::Vector{ERIWorkspace{T}}
    const blocks::Vector{Array{T, 4}}
    const pmax::Matrix{T}
    const accJ::Vector{Matrix{T}}
    const accK::Vector{Matrix{T}}
    const dens::Vector{Matrix{T}}
    const counts::Matrix{Int}
    const workers::Union{Nothing, ChunkWorkers{_JKJob{T, E}}}
    nschwarz::Int
    ndensity::Int
    @atomic busy::Bool
    JKWorkspace{T, E}(eng, nworkers, eris, blocks, pmax, accJ, accK, dens, counts, workers, nschwarz, ndensity, busy) where {T, E} =
        new{T, E}(eng, nworkers, eris, blocks, pmax, accJ, accK, dens, counts, workers, nschwarz, ndensity, busy)
end

function JKWorkspace(eng::MDEngine{T}; nworkers::Int = 1, memory_limit_bytes::Int = 2^31) where {T <: AbstractFloat}
    nworkers >= 1 || throw(ArgumentError(@msg("integrals: nworkers must be ≥ 1, got $(nworkers)")))
    nao = eng.basis.nao
    lmax = _lmax(eng.basis)
    n = ncart(lmax)
    L = eng.workspaces[1].L
    eri1 = ERIWorkspace(L, T)
    nworkers > 1 && _check_jk_workspace(eri1, eng.basis, nworkers, memory_limit_bytes)
    eris = [k == 1 ? eri1 : ERIWorkspace(L, T) for k in 1:nworkers]
    blocks = [zeros(T, n, n, n, n) for _ in 1:nworkers]
    nacc = nworkers > 1 ? 2nworkers : 0
    accJ = [zeros(T, nao, nao) for _ in 1:nacc]
    accK = [zeros(T, nao, nao) for _ in 1:nacc]
    dens = [zeros(T, nao, nao) for _ in 1:(nworkers > 1 ? 2 : 0)]
    E = typeof(eng)
    workers = nworkers > 1 ? ChunkWorkers{_JKJob{T, E}}(nworkers) : nothing
    return JKWorkspace{T, E}(
        eng, nworkers, eris, blocks, zeros(T, length(eng.basis.shells), length(eng.basis.shells)), accJ, accK, dens, zeros(Int, 2, nworkers),
        workers, 0, 0, false,
    )
end

# The checks of a threaded `JKWorkspace` (`nworkers > 1`) on the basis set `bs`, with `eri1` an ERI
# workspace of its engine's size: its buffers against `memory_limit_bytes`, then `nworkers` against
# the threads of the default pool. With `held > 0` it also checks the threads its workers need as if
# other pools kept `held` more threads than now, for a caller that opens such a pool before the
# workspace; without it the workers' own start checks them.
function _check_jk_workspace(eri1::ERIWorkspace{T}, bs::BasisSet, nworkers::Int, memory_limit_bytes::Int; held::Int = 0) where {T}
    nao = bs.nao
    n = ncart(_lmax(bs))
    nsh = length(bs.shells)
    bytes = nworkers * (_buffer_bytes(eri1) + n^4 * sizeof(T) + 2 * sizeof(Int)) +
        (4 * nworkers + 2) * nao * nao * sizeof(T) + nsh * nsh * sizeof(T)
    bytes <= memory_limit_bytes || throw(
        ArgumentError(
            @msg("integrals: JKWorkspace needs $(bytes) bytes for $(nworkers) workers, above memory_limit_bytes = $(memory_limit_bytes)")
        )
    )
    _check_nworkers(nworkers)
    held > 0 && _check_threads(nworkers - 1; extra = held)
    return nothing
end

"""
    _check_jk_workspace(bs::BasisSet{T}, nworkers::Int, memory_limit_bytes::Int; held::Int = 0) -> nothing

Throws what `JKWorkspace(MDEngine(bs); nworkers, memory_limit_bytes)` would throw for its buffers
and threads with `nworkers > 1`, when other pools keep `held` more threads than now, without
building anything but an ERI workspace of the engine's size; nothing for `nworkers = 1`.
"""
function _check_jk_workspace(bs::BasisSet{T}, nworkers::Int, memory_limit_bytes::Int; held::Int = 0) where {T <: AbstractFloat}
    nworkers > 1 || return nothing
    return _check_jk_workspace(ERIWorkspace(_engine_L(_lmax(bs), 0), T), bs, nworkers, memory_limit_bytes; held)
end

# Throws unless the default pool has a thread for each of `nworkers` chunks.
function _check_nworkers(nworkers::Int)
    nt = Threads.nthreads(:default)
    nworkers <= nt ||
        throw(ArgumentError(@msg("integrals: nworkers = $(nworkers) is above the $(nt) threads of the default pool")))
    return nothing
end

# The bytes of the arrays of an ERI workspace.
_buffer_bytes(e::ERIWorkspace) =
    sizeof(e.F) + sizeof(e.R) + sizeof(e.Eab) + sizeof(e.Ecd) + sizeof(e.Rm) + sizeof(e.acc) + sizeof(e.row) +
    sizeof(e.block) + sizeof(e.htuv) + sizeof(e.comp) + sizeof(e.hsum) + sizeof(e.E1) + sizeof(e.cscale)

function _acquire_workspace!(ws::JKWorkspace)
    (@atomicswap ws.busy = true) &&
        throw(ArgumentError("integrals: the JKWorkspace is in use by another call; a workspace serves one call at a time"))
    return nothing
end

_release_workspace!(ws::JKWorkspace) = (@atomic ws.busy = false; nothing)

"""
    park!(ws::JKWorkspace) -> nothing

Stop the worker tasks of a threaded `JKWorkspace` and free their threads; a call on `ws`
throws until `unpark!(ws)` starts them again (see [`park!(::ChunkWorkers)`](@ref park!)).
A serial workspace does nothing. Throws an `ArgumentError` while a call runs on `ws`.
"""
function park!(ws::JKWorkspace)
    _acquire_workspace!(ws)
    try
        isnothing(ws.workers) || park!(ws.workers)
    finally
        _release_workspace!(ws)
    end
    return nothing
end

"""
    unpark!(ws::JKWorkspace) -> nothing

Start the worker tasks that `park!(ws)` stopped; throws when their threads are no longer free.
"""
function unpark!(ws::JKWorkspace)
    _acquire_workspace!(ws)
    try
        isnothing(ws.workers) || unpark!(ws.workers)
    finally
        _release_workspace!(ws)
    end
    return nothing
end

"""
    close(ws::JKWorkspace) -> nothing

Stop the worker tasks of a threaded `JKWorkspace` and free their threads; every later call on
`ws` throws an `ArgumentError` from the worker pool. Closing a closed or a serial workspace does
nothing. Throws an `ArgumentError` while a call runs on `ws`.
"""
function Base.close(ws::JKWorkspace)
    _acquire_workspace!(ws)
    try
        workers = ws.workers
        workers === nothing || close(workers)
    finally
        _release_workspace!(ws)
    end
    return nothing
end
# The density screens: `P_max` over the shell-pair blocks each entry's terms read.
struct _JKScreen end
struct _CoulombScreen end
struct _ExchangeScreen end

_pmax(::_JKScreen, pm::Matrix, a::Int, b::Int, c::Int, d::Int) = max(pm[a, b], pm[c, d], pm[a, c], pm[a, d], pm[b, c], pm[b, d])
_pmax(::_CoulombScreen, pm::Matrix, a::Int, b::Int, c::Int, d::Int) = max(pm[a, b], pm[c, d])
_pmax(::_ExchangeScreen, pm::Matrix, a::Int, b::Int, c::Int, d::Int) = max(pm[a, c], pm[a, d], pm[b, c], pm[b, d])

"""
    jk!(J::NTuple{N,AbstractMatrix}, K::NTuple{N,AbstractMatrix}, ws::JKWorkspace, eng::MDEngine,
        densities::NTuple{N,AbstractMatrix}; want_K::Bool = true) -> nothing

Overwrite `J[n]` with the Coulomb matrix `J_μν = Σ_λσ (μν|λσ) P_λσ` and, when `want_K`, `K[n]`
with the exchange matrix `K_μν = Σ_λσ (μλ|νσ) P_λσ` of `P = densities[n]`, for `N = 1` or `2`
densities, with no factor ½ and no symmetrization. Each density is read from its lower triangle
`P_μν, μ ≥ ν` only, as `Symmetric(P, :L)` reads it. With `want_K = false`, `K` is neither read
nor written. Matrices are indexed through their own axes.

The unique shell quartets are visited with `a` ascending, `b ≤ a`, `c ≤ a` and
`d ≤ (c == a ? b : c)`. A quartet is skipped when `Q_ab Q_cd < thresholds.schwarz`
([`schwarz_bounds`](@ref)), or when `Q_ab Q_cd P_max < thresholds.density` with `P_max` the
largest of the six shell-pair density maxima `P_ab, P_cd, P_ac, P_ad, P_bc, P_bd`, whatever
`want_K`. A shell-pair maximum is the largest `|P_μν|` of the pair's block; for two densities it
is the sum of the two densities' maxima, which bounds each density's own. Each kept quartet is
weighted by ½ for `a = b`, ½ for `c = d` and ½ for `(ab) = (cd)`, and its integrals with
`|(μν|λσ)| < thresholds.primitive` are skipped; the others are scattered into the eight
permutational J and K terms. The numbers of skipped quartets are left in `ws.nschwarz` and
`ws.ndensity`. With `ws.nworkers > 1` the quartets are split into chunks and summed as
[`JKWorkspace`](@ref) states, on the workers the workspace started.

Throws an `ArgumentError` if `ws` was built for another engine, if there are other than one
or two densities, if another call is running on `ws`, or if `ws` is threaded and closed, and a
`DimensionMismatch` for a
density, J or (with `want_K`) K matrix that is not `nao × nao`; tuples of unequal lengths or of
non-matrices have no method.
"""
function jk!(
        J::NTuple{N, AbstractMatrix}, K::NTuple{N, AbstractMatrix}, ws::JKWorkspace, eng::MDEngine,
        densities::NTuple{N, AbstractMatrix}; want_K::Bool = true,
    ) where {N}
    _check_workspace(ws, eng)
    1 <= N <= 2 || throw(ArgumentError(@msg("integrals: jk! takes one or two densities, got $(N)")))
    nao = eng.basis.nao
    _check_sizes(densities, "density", nao, 1)
    _check_sizes(J, "J", nao, 1)
    want_K && _check_sizes(K, "K", nao, 1)
    _acquire_workspace!(ws)
    try
        if want_K
            _direct!(J, K, ws, eng, densities, _JKScreen(), Val(true), Val(true), 1)
        else
            _direct!(J, K, ws, eng, densities, _JKScreen(), Val(true), Val(false), 2)
        end
    finally
        _release_workspace!(ws)
    end
    return nothing
end

"""
    coulomb!(J::AbstractMatrix, ws::JKWorkspace, eng::MDEngine, P::AbstractMatrix) -> nothing

Overwrite `J` with the Coulomb matrix of `P` alone, as [`jk!`](@ref) computes it (the same
quartet loop, Schwarz screen, weights and integral skip, `P` read from its lower triangle, and
the same chunks with one accumulator per worker when `ws.nworkers > 1`), with the J-only density
screen: `Q_ab Q_cd P_max < thresholds.density` with `P_max = max(P_ab, P_cd)`. No exchange term
is formed. Throws as `jk!` does.
"""
function coulomb!(J::AbstractMatrix, ws::JKWorkspace, eng::MDEngine, P::AbstractMatrix)
    _check_workspace(ws, eng)
    nao = eng.basis.nao
    _check_sizes((P,), "density", nao, 1)
    _check_sizes((J,), "J", nao, 1)
    _acquire_workspace!(ws)
    try
        _direct!((J,), (J,), ws, eng, (P,), _CoulombScreen(), Val(true), Val(false), 3)
    finally
        _release_workspace!(ws)
    end
    return nothing
end

"""
    exchange!(K::AbstractMatrix, ws::JKWorkspace, eng::MDEngine, P::AbstractMatrix) -> nothing

Overwrite `K` with the exchange matrix of `P` alone, as [`jk!`](@ref) computes it (the same
quartet loop, Schwarz screen, weights and integral skip, `P` read from its lower triangle, and
the same chunks with one accumulator per worker when `ws.nworkers > 1`), with the K-only density
screen: `Q_ab Q_cd P_max < thresholds.density` with `P_max = max(P_ac, P_ad, P_bc, P_bd)`. No
Coulomb term is formed. Throws as `jk!` does.
"""
function exchange!(K::AbstractMatrix, ws::JKWorkspace, eng::MDEngine, P::AbstractMatrix)
    _check_workspace(ws, eng)
    nao = eng.basis.nao
    _check_sizes((P,), "density", nao, 1)
    _check_sizes((K,), "K", nao, 1)
    _acquire_workspace!(ws)
    try
        _direct!((K,), (K,), ws, eng, (P,), _ExchangeScreen(), Val(false), Val(true), 4)
    finally
        _release_workspace!(ws)
    end
    return nothing
end

function _check_workspace(ws::JKWorkspace, eng::MDEngine)
    ws.eng === eng || throw(ArgumentError("integrals: the JKWorkspace belongs to another engine"))
    return nothing
end

_check_sizes(::Tuple{}, name::String, nao::Int, n::Int) = nothing
function _check_sizes(Ms::Tuple, name::String, nao::Int, n::Int)
    M = first(Ms)
    m, k = size(M)
    (m == nao && k == nao) ||
        throw(DimensionMismatch(@msg("integrals: $(name) $(n) is $(m)×$(k), the basis has $(nao) functions")))
    return _check_sizes(Base.tail(Ms), name, nao, n + 1)
end

_zero!(::Tuple{}) = nothing
function _zero!(Ms::Tuple)
    M = first(Ms)
    fill!(M, zero(eltype(M)))
    return _zero!(Base.tail(Ms))
end

# `P_μν` of the lower triangle, for one-based function indices `μ, ν`.
@inline function _lower(P::AbstractMatrix, μ::Int, ν::Int)
    i, j = μ >= ν ? (μ, ν) : (ν, μ)
    return P[firstindex(P, 1) - 1 + i, firstindex(P, 2) - 1 + j]
end

# pm[a, b] = pm[b, a] = Σ_n max_{μ∈a, ν∈b} |Ps[n]_μν| over the lower triangles.
function _density_max!(pm::Matrix{T}, shells::Vector, Ps::Tuple) where {T}
    for b in eachindex(shells), a in b:lastindex(shells)
        pm[a, b] = pm[b, a] = _block_max_sum(T, Ps, shells[a], shells[b])
    end
    return pm
end

_block_max_sum(::Type{T}, ::Tuple{}, sa, sb) where {T} = zero(T)
_block_max_sum(::Type{T}, Ps::Tuple, sa, sb) where {T} =
    _block_max(T, first(Ps), sa, sb) + _block_max_sum(T, Base.tail(Ps), sa, sb)

function _block_max(::Type{T}, P::AbstractMatrix, sa, sb) where {T}
    m = zero(T)
    for j in 1:ncart(sb.l), i in 1:ncart(sa.l)
        m = max(m, T(abs(_lower(P, sa.ao_offset + i, sb.ao_offset + j))))
    end
    return m
end

# The body shared by the three entries: `screen` picks the density screen, `doJ` and `doK` the
# terms scattered into `Js` and `Ks`, one pair per density of `Ps`, and `phase` the entry of a
# threaded call (see `_JKJob`). A serial workspace accumulates straight into `Js` and `Ks`.
function _direct!(
        Js::Tuple, Ks::Tuple, ws::JKWorkspace{T}, eng::MDEngine{T}, Ps::Tuple, screen,
        ::Val{doJ}, ::Val{doK}, phase::Int,
    ) where {T, doJ, doK}
    pm = _density_max!(ws.pmax, eng.basis.shells, Ps)
    w = ws.nworkers
    if w == 1
        doJ && _zero!(Js)
        doK && _zero!(Ks)
        ws.nschwarz, ws.ndensity = _quartets!(
            Js, Ks, ws.eris[1], ws.blocks[1], eng, Ps, pm, screen, Val(doJ), Val(doK), 1, 1
        )
        return nothing
    end
    _copy_lower!(ws.dens, Ps, 1)
    job = _JKJob{T, typeof(eng)}(
        eng, ws.eris, ws.blocks, ws.accJ, ws.accK, ws.dens, pm, ws.counts, length(Ps), w
    )
    run_chunks!(ws.workers::ChunkWorkers, job, phase, w)
    doJ && _reduce!(Js, ws.accJ, w, 1)
    doK && _reduce!(Ks, ws.accK, w, 1)
    nschwarz = 0
    ndensity = 0
    for c in 1:w
        nschwarz += ws.counts[1, c]
        ndensity += ws.counts[2, c]
    end
    ws.nschwarz = nschwarz
    ws.ndensity = ndensity
    return nothing
end

# dens[n][μ, ν] = Ps[n]_μν read from its lower triangle, so the copy is exactly symmetric.
_copy_lower!(dens::Vector, ::Tuple{}, n::Int) = nothing
function _copy_lower!(dens::Vector, Ps::Tuple, n::Int)
    D = dens[n]
    P = first(Ps)
    for ν in axes(D, 2), μ in axes(D, 1)
        D[μ, ν] = _lower(P, μ, ν)
    end
    return _copy_lower!(dens, Base.tail(Ps), n + 1)
end

# Ms[n] = Σ_{c=1}^{w} acc[2(c − 1) + n], summed in chunk order.
_reduce!(::Tuple{}, acc::Vector, w::Int, n::Int) = nothing
function _reduce!(Ms::Tuple, acc::Vector, w::Int, n::Int)
    _sum_chunks!(first(Ms), acc, n, 2, w)
    return _reduce!(Base.tail(Ms), acc, w, n + 1)
end

# M = Σ_{c=1}^{w} acc[stride (c − 1) + n], summed in chunk order into `acc[n]` and copied into `M`
# through its own axes.
function _sum_chunks!(M::AbstractMatrix, acc::Vector, n::Int, stride::Int, w::Int)
    A = acc[n]
    for c in 2:w
        B = acc[stride * (c - 1) + n]
        for k in eachindex(A, B)
            A[k] += B[k]
        end
    end
    o1, o2 = firstindex(M, 1) - 1, firstindex(M, 2) - 1
    for j in axes(A, 2), i in axes(A, 1)
        M[o1 + i, o2 + j] = A[i, j]
    end
    return M
end

function chunk!(job::_JKJob, phase::Int, c::Int)
    k = 2(c - 1)
    if job.ndens == 1
        Ps1 = (job.dens[1],)
        return _jk_chunk!(job, phase, c, Ps1, (job.accJ[k + 1],), (job.accK[k + 1],))
    end
    Ps2 = (job.dens[1], job.dens[2])
    return _jk_chunk!(job, phase, c, Ps2, (job.accJ[k + 1], job.accJ[k + 2]), (job.accK[k + 1], job.accK[k + 2]))
end

# Chunk `c` of a threaded call into its accumulators `Js` and `Ks`; `coulomb!` and `exchange!`
# use the J and the K accumulator of the first density.
function _jk_chunk!(job::_JKJob, phase::Int, c::Int, Ps::Tuple, Js::Tuple, Ks::Tuple)
    eng, eri, blk, pm, w = job.eng, job.eris[c], job.blocks[c], job.pmax, job.nworkers
    if phase == 1
        _zero!(Js)
        _zero!(Ks)
        ns, nd = _quartets!(Js, Ks, eri, blk, eng, Ps, pm, _JKScreen(), Val(true), Val(true), c, w)
    elseif phase == 2
        _zero!(Js)
        ns, nd = _quartets!(Js, Ks, eri, blk, eng, Ps, pm, _JKScreen(), Val(true), Val(false), c, w)
    elseif phase == 3
        _zero!(Js)
        ns, nd = _quartets!(Js, Js, eri, blk, eng, Ps, pm, _CoulombScreen(), Val(true), Val(false), c, w)
    else
        _zero!(Ks)
        ns, nd = _quartets!(Ks, Ks, eri, blk, eng, Ps, pm, _ExchangeScreen(), Val(false), Val(true), c, w)
    end
    job.counts[1, c] = ns
    job.counts[2, c] = nd
    return nothing
end

# The quartet loop over the shell pairs `(a, b)` of chunk `chunk` of `w`, those with
# `mod(pair_index(a, b) − 1, w) + 1 == chunk`, adding into `Js` and `Ks`. Returns the numbers of
# quartets skipped by the Schwarz and the density screens.
function _quartets!(
        Js::Tuple, Ks::Tuple, eri::ERIWorkspace{T}, block::Array{T, 4}, eng::MDEngine{T}, Ps::Tuple,
        pm::Matrix{T}, screen, ::Val{doJ}, ::Val{doK}, chunk::Int, w::Int,
    ) where {T, doJ, doK}
    shells = eng.basis.shells
    Q = eng.pairs.Q
    th = eng.thresholds
    half = inv(T(2))
    nschwarz = 0
    ndensity = 0
    for a in eachindex(shells), b in 1:a
        mod(pair_index(a, b) - 1, w) + 1 == chunk || continue
        sa, sb = shells[a], shells[b]
        Qab = Q[a, b]
        for c in 1:a
            sc = shells[c]
            for d in 1:(c == a ? b : c)
                q = Qab * Q[c, d]
                if q < th.schwarz
                    nschwarz += 1
                    continue
                end
                if q * _pmax(screen, pm, a, b, c, d) < th.density
                    ndensity += 1
                    continue
                end
                sd = shells[d]
                wt = one(T)
                a == b && (wt *= half)
                c == d && (wt *= half)
                (a == c && b == d) && (wt *= half)
                na, nb, nc, nd = ncart(sa.l), ncart(sb.l), ncart(sc.l), ncart(sd.l)
                buf = view(block, 1:na, 1:nb, 1:nc, 1:nd)
                eri_shell_quartet!(buf, eri, eng, a, b, c, d)
                oa, ob, oc, od = sa.ao_offset, sb.ao_offset, sc.ao_offset, sd.ao_offset
                for l in 1:nd, k in 1:nc, j in 1:nb, i in 1:na
                    I = buf[i, j, k, l]
                    abs(I) < th.primitive && continue
                    _scatter!(Js, Ks, Ps, wt * I, oa + i, ob + j, oc + k, od + l, Val(doJ), Val(doK))
                end
            end
        end
    end
    return nschwarz, ndensity
end

@inline _scatter!(::Tuple{}, ::Tuple{}, ::Tuple{}, v, μ::Int, ν::Int, λ::Int, σ::Int, dJ, dK) = nothing
@inline function _scatter!(Js::Tuple, Ks::Tuple, Ps::Tuple, v, μ::Int, ν::Int, λ::Int, σ::Int, dJ, dK)
    _scatter1!(first(Js), first(Ks), first(Ps), v, μ, ν, λ, σ, dJ, dK)
    return _scatter!(Base.tail(Js), Base.tail(Ks), Base.tail(Ps), v, μ, ν, λ, σ, dJ, dK)
end

# The eight permutations (μν|λσ), (νμ|λσ), (μν|σλ), (νμ|σλ), (λσ|μν), (σλ|μν), (λσ|νμ), (σλ|νμ)
# of the integral `v`, each adding `(pq|rs) P_rs` to `J_pq` and `(pq|rs) P_qs` to `K_pr`.
@inline function _scatter1!(
        J::AbstractMatrix, K::AbstractMatrix, P::AbstractMatrix, v, μ::Int, ν::Int, λ::Int, σ::Int,
        ::Val{doJ}, ::Val{doK},
    ) where {doJ, doK}
    if doJ
        j1, j2 = firstindex(J, 1) - 1, firstindex(J, 2) - 1
        pλσ = _lower(P, λ, σ) * v
        pμν = _lower(P, μ, ν) * v
        J[j1 + μ, j2 + ν] += pλσ
        J[j1 + ν, j2 + μ] += pλσ
        J[j1 + μ, j2 + ν] += pλσ
        J[j1 + ν, j2 + μ] += pλσ
        J[j1 + λ, j2 + σ] += pμν
        J[j1 + σ, j2 + λ] += pμν
        J[j1 + λ, j2 + σ] += pμν
        J[j1 + σ, j2 + λ] += pμν
    end
    if doK
        k1, k2 = firstindex(K, 1) - 1, firstindex(K, 2) - 1
        K[k1 + μ, k2 + λ] += _lower(P, ν, σ) * v
        K[k1 + ν, k2 + λ] += _lower(P, μ, σ) * v
        K[k1 + μ, k2 + σ] += _lower(P, ν, λ) * v
        K[k1 + ν, k2 + σ] += _lower(P, μ, λ) * v
        K[k1 + λ, k2 + μ] += _lower(P, σ, ν) * v
        K[k1 + σ, k2 + μ] += _lower(P, λ, ν) * v
        K[k1 + λ, k2 + ν] += _lower(P, σ, μ) * v
        K[k1 + σ, k2 + ν] += _lower(P, λ, μ) * v
    end
    return nothing
end

# `JKWorkspace{<:T}`, not `JKWorkspace{T}`: the contract's stand-in for `T` cannot satisfy the
# `AbstractFloat` bound of the engine type `JKWorkspace` carries; `ERIWorkspace` has no bound.
@contract AbstractIntegralEngine{T} "Two-electron integrals over a basis set." begin
    jk!(::Tuple{AbstractMatrix{T}}, ::Tuple{AbstractMatrix{T}}, ::JKWorkspace{<:T}, ::Self, ::Tuple{AbstractMatrix{T}})::Nothing => "integral-direct J and K of one density"
    eri_shell_quartet!(::AbstractArray{T, 4}, ::ERIWorkspace{T}, ::Self, ::Int, ::Int, ::Int, ::Int)::AbstractArray{T, 4} => "the ERI block of a shell quartet"
    schwarz_bounds(::Self)::AbstractMatrix{T} => "the Schwarz bounds of the shell pairs"
end

# Checked at precompile time: the engine has every method of the contract and each infers its
# declared return type.
@verify MDEngine{Float64, typeof(boys!)} trim_compat = true
