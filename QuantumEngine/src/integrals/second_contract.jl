# Fixed-density second derivatives of the energy terms of Hartree–Fock: the two-electron energy
# over the shell quartets of an `MDEngine` and over a density-fitting context, the one-electron
# energy and the nuclear repulsion. Every second derivative of an integral is taken by PureTaylor
# through the generic integral kernels, on Taylor shell centers in the coordinates of the atoms that
# move.

# `∂²v/∂u_i∂u_j` of a full-mask second-order Taylor number `v` in `N` variables. The coefficients are
# stored in PureTaylor's order (the value, the `N` first-order terms, then the multi-indices of degree
# 2 in descending lexicographic order), and the stored coefficient of `u_i²` is half the derivative.
@inline function _d2(v::Taylor{N, 2}, i::Int, j::Int) where {N}
    p, q = minmax(i, j)
    k = 1 + N + (p - 1) * N - ((p - 1) * (p - 2)) ÷ 2 + (q - p) + 1
    c = v.c[k]
    return p == q ? 2c : c
end

# `∂v/∂u_i` of a full-mask Taylor number `v`.
@inline _d1(v::Taylor, i::Int) = v.c[1 + i]

# Adds `h` to the entry `(3(a − 1) + k, 3(b − 1) + l)` of `H`, indexed through its axes.
@inline function _addH!(H::AbstractMatrix, a::Int, k::Int, b::Int, l::Int, h)
    H[firstindex(H, 1) + 3(a - 1) + k - 1, firstindex(H, 2) + 3(b - 1) + l - 1] += h
    return nothing
end

# Adds the second derivatives `e` (a Taylor number, or a matrix of them) in the coordinates
# `3(p − 1) + 1:3p` of atom `mv[p]` for `p < k` to `H`; the atom `mv[k]` is fixed, and the energy is
# invariant under a translation of all `k` atoms, so its blocks are minus the sums of the others:
# `h_{p,k} = −Σ_{q<k} h_{pq}` and `h_{k,k} = Σ_{p,q<k} h_{pq}`.
function _add_translated!(H::AbstractMatrix, e, mv::NTuple{4, Int}, k::Int)
    m = k - 1
    for p in 1:m, q in 1:m, kk in 1:3, ll in 1:3
        h = _hess_entry(e, 3(p - 1) + kk, 3(q - 1) + ll)
        _addH!(H, mv[p], kk, mv[q], ll, h)
        _addH!(H, mv[p], kk, mv[k], ll, -h)
        _addH!(H, mv[k], kk, mv[q], ll, -h)
        _addH!(H, mv[k], kk, mv[k], ll, h)
    end
    return nothing
end

_hess_entry(e::Taylor, i::Int, j::Int) = _d2(e, i, j)
_hess_entry(e::Matrix, i::Int, j::Int) = e[i, j]

# Throws unless `H` is square with `3n` rows, `n` at least `natom`.
function _check_H(H::AbstractMatrix, natom::Int)
    m, n = size(H)
    (m == n && iszero(m % 3) && m >= 3natom) ||
        throw(DimensionMismatch(@msg("integrals: H is $(m)×$(n), it must be 3N × 3N with N ≥ $(natom) atoms")))
    return nothing
end

# The largest atom index of the shells of `bs` (and `aux`).
function _top_atom(bs::BasisSet, aux::BasisSet = bs)
    top = 0
    for s in bs.shells
        top = max(top, s.atom)
    end
    for s in aux.shells
        top = max(top, s.atom)
    end
    return top
end

# The Taylor scratch of one shell-quartet (or shell-pair–auxiliary-shell) derivative of element type
# `S`: shell-pair data with room for two shell pairs (slot 1 from entry 0, slot 2 from entry `np`
# and table entry `ne`), one Hermite table per pair of angular momenta, an ERI workspace, the
# screening cuts in `S`, and the pair `(a, b)` whose data slot 1 holds with the atoms `(u, v)` that
# move (`a = 0` for none).
struct _TaylorPairs{S}
    pd::ShellPairData{S}
    ews::Matrix{Array{S, 3}}
    eri::ERIWorkspace{S}
    th::IntegralThresholds{S}
    np::Int
    ne::Int
    bra::Vector{Int}
    _TaylorPairs{S}(pd, ews, eri, th, np, ne, bra) where {S} = new{S}(pd, ews, eri, th, np, ne, bra)
end

# Taylor scratch for shells with `l ≤ lmax` and at most `npmax` primitive pairs per shell pair, with an
# ERI workspace of order `L`, shells up to `lw` and slot level `Lh`, and the cuts of `th`.
function _TaylorPairs{S}(lmax::Int, npmax::Int, L::Int, lw::Int, Lh::Int, th::IntegralThresholds) where {S}
    ne = npmax * 3 * _table_length(lmax, lmax, 0)
    pd = ShellPairData{S}(
        zeros(S, 2npmax), zeros(SVector{3, S}, 2npmax), zeros(S, 2npmax), zeros(S, 2ne), zeros(Int, 2npmax + 1),
        [1:0, 1:0], zeros(S, 0, 0), zeros(S, 2npmax), S[], 0,
    )
    ews = Matrix{Array{S, 3}}(undef, lmax + 1, lmax + 1)
    for la in 0:lmax, lb in 0:lmax
        ews[la + 1, lb + 1] = zeros(S, la + 1, lb + 1, la + lb + 1)
    end
    tS = IntegralThresholds{S}(S(th.schwarz), S(th.density), S(th.primitive), S(th.prefactor), S(th.exponent_cut))
    return _TaylorPairs{S}(pd, ews, _eri_workspace(S, L, lw, Lh), tS, npmax, ne, [0, 0, 0, 0])
end

# The bytes of the arrays of Taylor scratch.
_buffer_bytes(t::_TaylorPairs) =
    sizeof(t.pd.zeta) + sizeof(t.pd.P) + sizeof(t.pd.Kab) + sizeof(t.pd.E) + sizeof(t.pd.E_offset) + sizeof(t.pd.exparg) +
    sum(sizeof, t.ews) + _buffer_bytes(t.eri)

# Writes the data of the primitive pairs of the shells `sa` (center `A`) and `sb` (center `B`) into
# slot `slot` of `t`, as `ShellPairData` builds them with `deriv_order = 0`, the first shell in the
# row index of the tables.
function _fill_pair!(t::_TaylorPairs{S}, slot::Int, sa::Shell, sb::Shell, A::SVector{3, S}, B::SVector{3, S}) where {S}
    pd = t.pd
    la, lb = sa.l, sb.l
    AB = A - B
    R2 = AB[1] * AB[1] + AB[2] * AB[2] + AB[3] * AB[3]
    n = _table_length(la, lb, 0)
    Ew = t.ews[la + 1, lb + 1]
    k0 = slot == 1 ? 0 : t.np
    k = k0
    off = slot == 1 ? 0 : t.ne
    for pa in eachindex(sa.exponents), pb in eachindex(sb.exponents)
        k += 1
        α, β = sa.exponents[pa], sb.exponents[pb]
        ζ = α + β
        pd.zeta[k] = S(ζ)
        # One-center pair: P = A exactly, as `ShellPairData` sets it.
        pd.P[k] = A == B ? A : (α * A + β * B) / ζ
        x = (α * β / ζ) * R2
        pd.exparg[k] = x
        pd.Kab[k] = exp(-x) * sa.coefficients[pa] * sb.coefficients[pb] * primitive_norm(α, la, 0, 0) * primitive_norm(β, lb, 0, 0)
        pd.E_offset[k] = off
        for ax in 1:3
            hermite_E!(Ew, la, lb, S(α), S(β), AB[ax], one(S))
            copyto!(pd.E, off + 1, Ew, 1, n)
            off += n
        end
    end
    pd.prim_range[slot] = (k0 + 1):k
    return nothing
end

# The largest number of primitive pairs of a shell pair of `bs`.
function _max_prim_pairs(bs::BasisSet)
    m = 0
    for s in bs.shells
        m = max(m, length(s.exponents))
    end
    return m * m
end

# The scratch of one worker of `eri_hessian_contract!`: Taylor scratch in the coordinates of one and
# two moving atoms, and the `9 × 9` second derivatives among the three moving atoms of a quartet on
# four.
struct _ERIHessScratch{T}
    t3::_TaylorPairs{_Taylor3{T}}
    t6::_TaylorPairs{_Taylor6{T}}
    hb::Matrix{T}
    _ERIHessScratch{T}(t3, t6, hb) where {T} = new{T}(t3, t6, hb)
end

function _ERIHessScratch{T}(bs::BasisSet{T}, th::IntegralThresholds) where {T}
    lmax = _lmax(bs)
    np = _max_prim_pairs(bs)
    L, Lh = _engine_L(lmax, 0), 2lmax
    return _ERIHessScratch{T}(
        _TaylorPairs{_Taylor3{T}}(lmax, np, L, lmax, Lh, th), _TaylorPairs{_Taylor6{T}}(lmax, np, L, lmax, Lh, th), zeros(T, 9, 9),
    )
end

_buffer_bytes(s::_ERIHessScratch) = _buffer_bytes(s.t3) + _buffer_bytes(s.t6) + sizeof(s.hb)

# The largest cut of the Schwarz and density screens of `eri_hessian_contract!`. A screen bounds the
# integrals, not their second derivatives; at this cut the contribution the screens drop from the
# Hessian of the converged RHF density is 0.13 eps ‖H‖ on a water dimer 6 Å apart/STO-3G and 0.12
# eps ‖H‖ on benzene/6-31G (Frobenius norm), against 8.3e3 and 2.7e3 eps ‖H‖ at 1e-12.
const _HESS_SCREEN = 1.0e-17

# The number of fixed chunks of the quartet loop of `eri_hessian_contract!`, which is also the largest
# number of workers: chunk `v` takes the bra shell pairs `(a, b)` with
# `mod(pair_index(a, b) − 1, _HESS_CHUNKS) + 1 == v`, so that every worker count sums the same
# partial Hessians in the same order.
const _HESS_CHUNKS = 12

# The chunk job of a threaded `eri_hessian_contract!`: the engine, the workers' scratch, the Hessian
# accumulators of the fixed chunks, the density copies and their shell-pair maxima, the screen counts
# of each fixed chunk, the number of densities, the exchange and Coulomb scales and the number of
# workers.
struct _ERIHessJob{T, E}
    eng::E
    scratch::Vector{_ERIHessScratch{T}}
    acc::Vector{Matrix{T}}
    dens::Vector{Matrix{T}}
    pmax::Matrix{T}
    counts::Matrix{Int}
    ndens::Int
    exx::T
    coulomb::T
    nworkers::Int
    _ERIHessJob{T, E}(eng, scratch, acc, dens, pmax, counts, ndens, exx, coulomb, nworkers) where {T, E} =
        new{T, E}(eng, scratch, acc, dens, pmax, counts, ndens, exx, coulomb, nworkers)
end

"""
    ERIHessianWorkspace{T<:AbstractFloat,E}
    ERIHessianWorkspace(eng::MDEngine{T}; nworkers::Int = 1, memory_limit_bytes::Int = 2^31)

Scratch of [`eri_hessian_contract!`](@ref) on the engine `eng`, which it keeps and which every call
must pass again: the shell-pair density maxima, `3N × 3N` Hessian accumulators (`N` the largest atom
index of the basis set) and, for each of the `nworkers` workers, the Taylor scratch of one shell
quartet in the coordinates of one and of two moving atoms (second-order PureTaylor numbers in 3 and 6
variables: two shell pairs' data, the Hermite tables and an ERI workspace each).

A call splits the bra shell pairs `(a, b)` into 12 fixed chunks, chunk `v` taking those with
`mod(pair_index(a, b) − 1, 12) + 1 == v` in the serial quartet order; each chunk is summed into an
accumulator of its own and the accumulators are added in chunk order `1:12`. With `nworkers = w > 1`
worker `c` runs the chunks `v` with `mod(v − 1, w) + 1 == c`, so the result is `==` for every worker
count from 1 to 12. The workers keep their threads until `close(ws)` or until `ws` is garbage
collected. A workspace serves one call at a time.

The Taylor scratch of a worker is about 6 MB, almost all of it the ket blocks of the two ERI
workspaces (at least 2^14 Taylor numbers each); the accumulators take `2 · 9 N² · sizeof(T)` bytes
serially and `12 · 9 N² · sizeof(T)` threaded, and the density copies of a threaded workspace
`2 nao² · sizeof(T)`.

The fields `nschwarz::Int` and `ndensity::Int` are the numbers of unique shell quartets the last call
skipped by the Schwarz and by the density screen.

Throws an `ArgumentError` for `nworkers` outside `1:12`, for buffers above `memory_limit_bytes`, and
for `nworkers` above the threads of the default pool or the threads that open threaded workspaces
keep.
"""
mutable struct ERIHessianWorkspace{T <: AbstractFloat, E <: MDEngine{T}}
    const eng::E
    const nworkers::Int
    const natom::Int
    const pmax::Matrix{T}
    const scratch::Vector{_ERIHessScratch{T}}
    const acc::Vector{Matrix{T}}
    const dens::Vector{Matrix{T}}
    const counts::Matrix{Int}
    const workers::Union{Nothing, ChunkWorkers{_ERIHessJob{T, E}}}
    nschwarz::Int
    ndensity::Int
    @atomic busy::Bool
    ERIHessianWorkspace{T, E}(eng, nworkers, natom, pmax, scratch, acc, dens, counts, workers, nschwarz, ndensity, busy) where {T, E} =
        new{T, E}(eng, nworkers, natom, pmax, scratch, acc, dens, counts, workers, nschwarz, ndensity, busy)
end

function ERIHessianWorkspace(eng::MDEngine{T}; nworkers::Int = 1, memory_limit_bytes::Int = 2^31) where {T <: AbstractFloat}
    1 <= nworkers <= _HESS_CHUNKS ||
        throw(ArgumentError(@msg("integrals: nworkers must be in 1:$(_HESS_CHUNKS), got $(nworkers)")))
    bs = eng.basis
    natom = _top_atom(bs)
    nao = bs.nao
    s1 = _ERIHessScratch{T}(bs, eng.thresholds)
    w = nworkers
    nacc = w > 1 ? _HESS_CHUNKS : 2
    ndens = w > 1 ? 2 : 0
    bytes = w * _buffer_bytes(s1) + nacc * 9 * natom^2 * sizeof(T) + ndens * nao^2 * sizeof(T)
    bytes <= memory_limit_bytes || throw(
        ArgumentError(
            @msg("integrals: ERIHessianWorkspace needs $(bytes) bytes for $(w) workers, above memory_limit_bytes = $(memory_limit_bytes)")
        )
    )
    w > 1 && _check_nworkers(w)
    scratch = [k == 1 ? s1 : _ERIHessScratch{T}(bs, eng.thresholds) for k in 1:w]
    acc = [zeros(T, 3natom, 3natom) for _ in 1:nacc]
    dens = [zeros(T, nao, nao) for _ in 1:ndens]
    E = typeof(eng)
    workers = w > 1 ? ChunkWorkers{_ERIHessJob{T, E}}(w) : nothing
    nsh = length(bs.shells)
    return ERIHessianWorkspace{T, E}(
        eng, w, natom, zeros(T, nsh, nsh), scratch, acc, dens, zeros(Int, 2, _HESS_CHUNKS), workers, 0, 0, false
    )
end

function _acquire_workspace!(ws::ERIHessianWorkspace)
    (@atomicswap ws.busy = true) &&
        throw(ArgumentError("integrals: the ERIHessianWorkspace is in use by another call; a workspace serves one call at a time"))
    return nothing
end

"""
    close(ws::ERIHessianWorkspace) -> nothing

Stop the worker tasks of a threaded `ERIHessianWorkspace` and free their threads; every later call
on `ws` throws an `ArgumentError` from the worker pool. Closing a closed or a serial workspace does
nothing. Throws an `ArgumentError` while a call runs on `ws`.
"""
function Base.close(ws::ERIHessianWorkspace)
    _acquire_workspace!(ws)
    try
        workers = ws.workers
        isnothing(workers) || close(workers)
    finally
        @atomic ws.busy = false
    end
    return nothing
end

"""
    eri_hessian_contract!(H::AbstractMatrix{T}, ws::ERIHessianWorkspace{T}, eng::MDEngine{T},
                          densities::NTuple{N,AbstractMatrix}; exx::Real, coulomb::Real = 1) -> H

Add to `H` (`3N × 3N`, row and column `3(a − 1) + k` the axis `k` of atom `a`, indexed through its
axes) the second derivatives with respect to the nuclear positions of the two-electron energy of
[`eri_gradient_contract!`](@ref) at fixed densities,

    E₂ = coulomb · ½ Σ P_μν P_λσ (μν|λσ) − exx · ¼ Σ P_μλ P_νσ (μν|λσ)            (N = 1, P the total density)
    E₂ = coulomb · ½ Σ P_μν P_λσ (μν|λσ) − exx · ½ Σ_s P^s_μλ P^s_νσ (μν|λσ)       (N = 2, P = P¹ + P²)

and return `H`. Each density is read from its lower triangle. The unique shell quartets are
visited and weighted as `eri_gradient_contract!` visits and weights them, and screened by the
Schwarz screen `Q_ab Q_cd < s` and its density screen, the six shell-pair density maxima times
`Q_ab Q_cd` against `d`, with `s` and `d` the engine's `thresholds.schwarz` and `thresholds.density`
but at most 1e-17; a quartet with its four shells on one atom does not depend on the nuclei and
is skipped.

Each kept quartet is evaluated by [`eri_shell_quartet!`](@ref)'s kernel on second-order PureTaylor
shell centers, its Taylor block contracted with the densities: with `k` the number of distinct atoms
of its shells, in the order of the shells, the last is fixed, the quartet being invariant under a
translation of all of them, which gives the blocks of the fixed atom. The others move: once in 3 or
6 variables for `k = 2, 3`, and for `k = 4` three times in 6 variables, the coordinates of two of the
three at a time, which together give every block among the three.

The screens bound the integrals, not their second derivatives, so their cut is far below the one of
the energy: at the converged RHF density, the screens at 1e-17 drop 0.13 `eps ‖H‖` (Frobenius) on a
water dimer 6 Å apart/STO-3G and 0.12 `eps ‖H‖` on benzene/6-31G, where the default 1e-12 would
drop 8.3e3 and 2.7e3 `eps ‖H‖`.

Throws an `ArgumentError` if `ws` was built for another engine, if there are other than one or two
densities, or while another call runs on `ws`, and a `DimensionMismatch` for a density that is not
`nao × nao` or an `H` that is not `3N × 3N` with `N` at least the largest atom index of the shells.
"""
function eri_hessian_contract!(
        H::AbstractMatrix{T}, ws::ERIHessianWorkspace{T}, eng::MDEngine{T}, densities::NTuple{N, AbstractMatrix};
        exx::Real, coulomb::Real = 1,
    ) where {T <: AbstractFloat, N}
    ws.eng === eng || throw(ArgumentError("integrals: the ERIHessianWorkspace belongs to another engine"))
    1 <= N <= 2 || throw(ArgumentError(@msg("integrals: eri_hessian_contract! takes one or two densities, got $(N)")))
    _check_sizes(densities, "density", eng.basis.nao, 1)
    _check_H(H, ws.natom)
    _acquire_workspace!(ws)
    try
        pm = _density_max!(ws.pmax, eng.basis.shells, densities)
        x, cj = T(exx), T(coulomb)
        w = ws.nworkers
        K = _HESS_CHUNKS
        if w == 1
            S, A = ws.acc[1], ws.acc[2]
            fill!(S, zero(T))
            for v in 1:K
                fill!(A, zero(T))
                ws.counts[1, v], ws.counts[2, v] = _hessian_quartets!(A, ws.scratch[1], eng, densities, pm, x, cj, v, K)
                _add_matrix!(S, A)
            end
        else
            _copy_lower!(ws.dens, densities, 1)
            job = _ERIHessJob{T, typeof(eng)}(eng, ws.scratch, ws.acc, ws.dens, pm, ws.counts, N, x, cj, w)
            run_chunks!(ws.workers::ChunkWorkers, job, 1, w)
            S = ws.acc[1]
            for v in 2:K
                _add_matrix!(S, ws.acc[v])
            end
        end
        _add_block!(H, S)
        ns, nd = 0, 0
        for v in 1:K
            ns += ws.counts[1, v]
            nd += ws.counts[2, v]
        end
        ws.nschwarz, ws.ndensity = ns, nd
    finally
        @atomic ws.busy = false
    end
    return H
end

# S += A, both `m × m`.
function _add_matrix!(S::Matrix, A::Matrix)
    for k in eachindex(S, A)
        S[k] += A[k]
    end
    return S
end

# H[1:m, 1:m] += A (`m × m`), through `H`'s axes.
function _add_block!(H::AbstractMatrix, A::Matrix)
    o1, o2 = firstindex(H, 1) - 1, firstindex(H, 2) - 1
    for j in axes(A, 2), i in axes(A, 1)
        H[o1 + i, o2 + j] += A[i, j]
    end
    return H
end

# Worker `c` of `w` runs the fixed chunks `v` with `mod(v − 1, w) + 1 == c`, each into `acc[v]`.
function chunk!(job::_ERIHessJob{T}, phase::Int, c::Int) where {T}
    s, eng, pm = job.scratch[c], job.eng, job.pmax
    K = _HESS_CHUNKS
    for v in c:job.nworkers:K
        A = job.acc[v]
        fill!(A, zero(T))
        if job.ndens == 1
            ns, nd = _hessian_quartets!(A, s, eng, (job.dens[1],), pm, job.exx, job.coulomb, v, K)
        else
            ns, nd = _hessian_quartets!(A, s, eng, (job.dens[1], job.dens[2]), pm, job.exx, job.coulomb, v, K)
        end
        job.counts[1, v] = ns
        job.counts[2, v] = nd
    end
    return nothing
end

# The quartet loop of `eri_hessian_contract!` over the bra pairs of chunk `chunk` of `w`, adding into
# `H`. Returns the numbers of quartets skipped by the Schwarz and the density screens.
function _hessian_quartets!(
        H::AbstractMatrix, s::_ERIHessScratch{T}, eng::MDEngine{T}, Ps::Tuple, pm::Matrix{T}, x::T, cj::T, chunk::Int, w::Int
    ) where {T}
    shells = eng.basis.shells
    Q = eng.pairs.Q
    th = eng.thresholds
    cut_s, cut_d = min(th.schwarz, T(_HESS_SCREEN)), min(th.density, T(_HESS_SCREEN))
    half = inv(T(2))
    s.t3.bra[1] = 0
    s.t6.bra[1] = 0
    nschwarz = 0
    ndensity = 0
    for a in eachindex(shells), b in 1:a
        mod(pair_index(a, b) - 1, w) + 1 == chunk || continue
        Qab = Q[a, b]
        for c in 1:a, d in 1:(c == a ? b : c)
            q = Qab * Q[c, d]
            if q < cut_s
                nschwarz += 1
                continue
            end
            if q * _pmax(_JKScreen(), pm, a, b, c, d) < cut_d
                ndensity += 1
                continue
            end
            wt = one(T)
            a == b && (wt *= half)
            c == d && (wt *= half)
            (a == c && b == d) && (wt *= half)
            _quartet_hessian!(H, s, eng, Ps, x, cj, a, b, c, d, wt)
        end
    end
    return nschwarz, ndensity
end

# The distinct atoms of `ats` in order of first appearance (padded with 0) and their number.
@inline function _distinct(ats::NTuple{4, Int})
    u1, u2, u3, u4 = ats[1], 0, 0, 0
    k = 1
    for i in 2:4
        x = ats[i]
        (x == u1 || x == u2 || x == u3) && continue
        k += 1
        k == 2 && (u2 = x)
        k == 3 && (u3 = x)
        k == 4 && (u4 = x)
    end
    return (u1, u2, u3, u4), k
end

# The variable offset of `atom` among the moving atoms `mv[1:k − 1]` (`3(p − 1)` for `mv[p]`), or −1
# for the fixed atom `mv[k]`.
@inline function _offset(atom::Int, mv::NTuple{4, Int}, k::Int)
    for p in 1:(k - 1)
        mv[p] == atom && return 3(p - 1)
    end
    return -1
end

# One kept quartet `(ab|cd)` with weight `wt`: its Taylor block in the coordinates of its moving atoms,
# contracted with the densities and added to `H`. With four distinct atoms the blocks of the three
# moving ones come from three evaluations in the coordinates of two of them at a time.
function _quartet_hessian!(
        H::AbstractMatrix, s::_ERIHessScratch{T}, eng::MDEngine{T}, Ps::Tuple, x::T, cj::T, a::Int, b::Int, c::Int, d::Int, wt::T
    ) where {T}
    shells = eng.basis.shells
    mv, k = _distinct((shells[a].atom, shells[b].atom, shells[c].atom, shells[d].atom))
    k == 1 && return nothing
    if k == 2
        _add_translated!(H, _quartet_taylor!(s.t3, eng, Ps, x, cj, a, b, c, d, wt, mv[1], 0), mv, k)
    elseif k == 3
        _add_translated!(H, _quartet_taylor!(s.t6, eng, Ps, x, cj, a, b, c, d, wt, mv[1], mv[2]), mv, k)
    else
        hb = s.hb
        for (p, q) in ((1, 2), (1, 3), (2, 3))
            e = _quartet_taylor!(s.t6, eng, Ps, x, cj, a, b, c, d, wt, mv[p], mv[q])
            for j in 1:3, i in 1:3
                hb[3(p - 1) + i, 3(q - 1) + j] = _d2(e, i, 3 + j)
                hb[3(q - 1) + j, 3(p - 1) + i] = _d2(e, i, 3 + j)
                p == 1 && (hb[3(q - 1) + i, 3(q - 1) + j] = _d2(e, 3 + i, 3 + j))
                q == 2 && (hb[i, j] = _d2(e, i, j))
            end
        end
        _add_translated!(H, hb, mv, k)
    end
    return nothing
end

# The variable offset of a shell on `atom` when the atoms `u` (from offset 0) and `v` (from offset 3)
# move: 0, 3, or −1 for a fixed center.
@inline _offset2(atom::Int, u::Int, v::Int) = atom == u ? 0 : (atom == v ? 3 : -1)

# `Σ wt γ (ab|cd)` over the quartet on Taylor centers in the coordinates of the atoms `u` and `v`
# (`v = 0` for `u` alone).
function _quartet_taylor!(
        t::_TaylorPairs{S}, eng::MDEngine{T}, Ps::Tuple, x::T, cj::T, a::Int, b::Int, c::Int, d::Int, wt::T, u::Int, v::Int
    ) where {S, T}
    shells = eng.basis.shells
    sa, sb, sc, sd = shells[a], shells[b], shells[c], shells[d]
    # Slot 1 holds the bra of the last call; it is refilled only when the bra pair or its moving atoms
    # change.
    if t.bra[1] != a || t.bra[2] != b || t.bra[3] != u || t.bra[4] != v
        _fill_pair!(t, 1, sa, sb, _seed(S, sa.center, _offset2(sa.atom, u, v)), _seed(S, sb.center, _offset2(sb.atom, u, v)))
        t.bra[1], t.bra[2], t.bra[3], t.bra[4] = a, b, u, v
    end
    _fill_pair!(t, 2, sc, sd, _seed(S, sc.center, _offset2(sc.atom, u, v)), _seed(S, sd.center, _offset2(sd.atom, u, v)))
    pd = t.pd
    la, lb, lc, ld = sa.l, sb.l, sc.l, sd.l
    # The general loop, not `_md_block!`: its fifteen generated s/p kernels on Taylor numbers add about
    # 35 s of compilation to the first call and shorten the benzene/6-31G contraction by 1.28x.
    bra, ket = _PairSide(pd, pd.prim_range[1], la, lb, false), _PairSide(pd, pd.prim_range[2], lc, ld, false)
    block = iszero(la + lb + lc + ld) ? _md_block_s!(t.eri, bra, ket, t.th, eng.boys) : _md_block_general!(t.eri, bra, ket, t.th, eng.boys)
    na, nb, nc, nd = ncart(la), ncart(lb), ncart(lc), ncart(ld)
    cs = eng.pairs.comp_scale
    oa, ob, oc, od = sa.ao_offset, sb.ao_offset, sc.ao_offset, sd.ao_offset
    e = zero(S)
    for l in 1:nd, kk in 1:nc, j in 1:nb, i in 1:na
        μ, ν, λ, σ = oa + i, ob + j, oc + kk, od + l
        g = wt * _gamma_entry(Ps, x, cj, μ, ν, λ, σ) * ((cs[μ] * cs[ν]) * (cs[λ] * cs[σ]))
        e += block[i + (j - 1) * na, kk + (l - 1) * nc] * g
    end
    return e
end

"""
    one_electron_hessian_contract!(H::AbstractMatrix{T}, hw::HessianWorkspace{T}, bs::BasisSet{T},
                                   mol::Molecule, P::AbstractMatrix, W::AbstractMatrix) -> H

Add to `H` (`3N × 3N` for the `N` atoms of `mol`, row and column `3(a − 1) + k`, indexed through its
axes) `Σ_μν P_μν ∂²h_μν/∂X∂Y − Σ_μν W_μν ∂²S_μν/∂X∂Y`, with `h = T + V` the core Hamiltonian
(the nuclei of the nuclear attraction move with their atoms) and `S` the overlap, and return `H`.
`P` and `W` are `nao × nao` matrices read through their axes, the total density and the
energy-weighted density.

The block of each pair of atoms `(a, b)`, `a ≤ b`, is computed by the loops of
[`overlap_hessian!`](@ref), [`kinetic_hessian!`](@ref) and [`nuclear_attraction_hessian!`](@ref)
(with the operator derivative), which contract each second-derivative integral with `P` or `W` as
it is formed instead of storing it, so no `nao × nao` matrix is written; the block `(b, a)` is its
transpose.

Throws a `DimensionMismatch` for a `P` or `W` that is not `nao × nao` or an `H` that is not
`3N × 3N`, and an `ArgumentError` for a shell above the workspace's `lmax` or a shell whose atom is
not an atom of `mol`.
"""
function one_electron_hessian_contract!(
        H::AbstractMatrix{T}, hw::HessianWorkspace{T}, bs::BasisSet{T}, mol::Molecule, P::AbstractMatrix, W::AbstractMatrix
    ) where {T <: AbstractFloat}
    na = length(mol.atoms)
    m, n = size(H)
    (m == 3na && n == 3na) || throw(DimensionMismatch(@msg("integrals: H is $(m)×$(n), the molecule needs $(3na)×$(3na)")))
    _check_sizes((P, W), "matrix", bs.nao, 1)
    top = _top_atom(bs)
    top <= na || throw(ArgumentError(@msg("integrals: a shell is on atom $(top), the molecule has $(na) atoms")))
    for s in bs.shells
        s.l <= hw.lmax ||
            throw(ArgumentError(@msg("integrals: the workspace holds l ≤ $(hw.lmax), the basis has a shell with l = $(s.l)")))
    end
    for a1 in 1:na, a2 in a1:na
        mirror = a1 != a2
        _hessian_one_moving!(_overlap_kernel!, _HessianSink(H, W, -one(T), a1, a2, mirror), bs, hw, a1, a2)
        _hessian_one_moving!(_kinetic_kernel!, _HessianSink(H, P, one(T), a1, a2, mirror), bs, hw, a1, a2)
        op1 = _has_operator(mol, a1, true)
        op2 = _has_operator(mol, a2, true)
        sink = _HessianSink(H, P, one(T), a1, a2, mirror)
        if a1 == a2
            _hessian_nuclear!(sink, bs, mol, hw, hw.ws3, a1, a2, op1, op2, false)
        else
            _hessian_nuclear!(sink, bs, mol, hw, hw.ws6, a1, a2, op1, op2, false)
        end
    end
    return H
end

"""
    nuclear_repulsion_hessian!(H::AbstractMatrix{T}, mol::Molecule) -> H

Add to `H` (`3N × 3N`, row and column `3(a − 1) + k`, indexed through its axes) the second
derivatives of [`nuclear_repulsion`](@ref QuantumEngine.System.nuclear_repulsion) with respect to
the nuclear positions, and return `H`: the terms `Z_A Z_B / |R_A − R_B|` of the atoms with `Z > 0`
and `Z_A q_c / |R_A − r_c|` of those nuclei with the point charges, which stay fixed. Each pair term
is differentiated twice by PureTaylor in the three components of `d = R_A − R_B`; the block on each
atom is that Hessian and the block across the two its negative.

Throws a `DimensionMismatch` unless `H` is `3N × 3N`, and an `ArgumentError` when two nuclei
coincide or a nucleus sits on a point charge.
"""
function nuclear_repulsion_hessian!(H::AbstractMatrix{T}, mol::Molecule) where {T <: AbstractFloat}
    atoms = mol.atoms
    n = length(atoms)
    m, k = size(H)
    (m == 3n && k == 3n) || throw(DimensionMismatch(@msg("integrals: H is $(m)×$(k), the molecule needs $(3n)×$(3n)")))
    oa = firstindex(atoms) - 1
    for i in eachindex(atoms)
        Zi = atoms[i].Z
        Zi > 0 || continue
        for j in (i + 1):lastindex(atoms)
            Zj = atoms[j].Z
            Zj > 0 || continue
            d = atoms[i].position - atoms[j].position
            iszero(d) && throw(ArgumentError(@msg("integrals: atoms $(i) and $(j) coincide")))
            _add_pair_hessian!(H, T(Zi * Zj), d, i - oa, j - oa)
        end
        for (c, q) in pairs(mol.point_charges)
            d = atoms[i].position - q.position
            iszero(d) && throw(ArgumentError(@msg("integrals: atom $(i) sits on point charge $(c)")))
            _add_pair_hessian!(H, T(Zi) * T(q.charge), d, i - oa, 0)
        end
    end
    return H
end

# The second derivatives of `q / |d|` in `d`, added to the block of atom `i` and, for `j > 0`, with
# the same sign to the block of atom `j` and the opposite sign across the two.
function _add_pair_hessian!(H::AbstractMatrix{T}, q::T, d, i::Int, j::Int) where {T}
    u = _seed(_Taylor3{T}, SVector{3, T}(T(d[1]), T(d[2]), T(d[3])), 0)
    e = q / sqrt(u[1] * u[1] + u[2] * u[2] + u[3] * u[3])
    for l in 1:3, k in 1:3
        h = _d2(e, k, l)
        _addH!(H, i, k, i, l, h)
        if j > 0
            _addH!(H, j, k, j, l, h)
            _addH!(H, i, k, j, l, -h)
            _addH!(H, j, k, i, l, -h)
        end
    end
    return nothing
end

"""
    RIHessianWorkspace{T<:AbstractFloat}
    RIHessianWorkspace(ctx::RIContext{T}, nocc_max::Integer; memory_limit_bytes::Integer = 2^31)

The buffers of [`ri_hessian_contract!`](@ref) on the context `ctx`, for orbital factors of up to
`nocc_max` columns: Taylor scratch of one shell pair and one auxiliary shell in the coordinates of
one and two moving atoms (second-order PureTaylor numbers in 3 and 6 variables), the Taylor
exponents and coefficients of the auxiliary shells, a three-center ERI workspace and block, the
packed density and its fit `γ`, `d`, the orbital-pair integrals `R` and their fits `D = R V⁻` of two
spin channels (`nocc_max² × naux` each), the two-center weight, the first-order fit residuals `u`
(`naux × 3N`) and `U` of each channel (`nocc_max² × naux × 3N`) with their metric products, and a
`3N × 3N` accumulator, `N` the largest atom index of the two basis sets. The `U` arrays dominate:
`3 nocc_max² naux 3N · sizeof(T)` bytes.

Throws an `ArgumentError` for `nocc_max < 0` and for buffers above `memory_limit_bytes`, naming the
bytes they need.
"""
struct RIHessianWorkspace{T <: AbstractFloat}
    natom::Int
    nao::Int
    naux::Int
    nocc::Int
    t3::_TaylorPairs{_Taylor3{T}}
    t6::_TaylorPairs{_Taylor6{T}}
    th2::IntegralThresholds{_Taylor3{T}}
    ax3::Matrix{Shell{_Taylor3{T}}}
    ax6::Matrix{Shell{_Taylor6{T}}}
    eri::ERIWorkspace{T}
    pp::Vector{T}
    gamma::Vector{T}
    d::Vector{T}
    t::Vector{T}
    S::Matrix{T}
    G::Matrix{T}
    M::Matrix{T}
    Tmp::Matrix{T}
    X::NTuple{2, Matrix{T}}
    R3::NTuple{2, Array{T, 3}}
    R2::NTuple{2, Matrix{T}}
    D3::NTuple{2, Array{T, 3}}
    D2::NTuple{2, Matrix{T}}
    Vm::Matrix{T}
    G2::Matrix{T}
    u::Matrix{T}
    y::Matrix{T}
    yi::Matrix{T}
    U::NTuple{2, Array{T, 3}}
    Z3::Array{T, 3}
    Z2::Matrix{T}
    Hbuf::Matrix{T}
    dB::Array{T, 3}
    dBm::Matrix{T}
    ut::Vector{T}
    Rx::Matrix{T}
end

function RIHessianWorkspace(ctx::RIContext{T}, nocc_max::Integer; memory_limit_bytes::Integer = 2^31) where {T <: AbstractFloat}
    nocc_max >= 0 || throw(ArgumentError(@msg("integrals: nocc_max must be ≥ 0, got $(nocc_max)")))
    eng, aux = ctx.eng, ctx.aux
    bs = eng.basis
    nao, naux, no = bs.nao, aux.nao, Int(nocc_max)
    natom = _top_atom(bs, aux)
    n3 = 3natom
    np = nao * (nao + 1) ÷ 2
    ncl = ncart(_lmax(aux))
    n2 = no * no
    nel = 2np * ncl + nao^2 + 3nao * no + 4n2 * naux + 2naux^2 + 3naux * n3 + 3n2 * naux * n3 + n3^2 + np + 3naux +
        np * ncl * n3 + ncl * n3 + n2
    bytes = widemul(nel, sizeof(T))
    bytes <= memory_limit_bytes || throw(
        ArgumentError(@msg("integrals: RIHessianWorkspace needs $(Int(bytes)) bytes, above memory_limit_bytes = $(Int(memory_limit_bytes))"))
    )
    l, lx = _lmax(bs), _lmax(aux)
    np2 = _max_prim_pairs(bs)
    L, lw, Lh = max(2l + lx, 2lx), max(l, lx), max(2l, lx)
    th = eng.thresholds
    S3, S6 = _Taylor3{T}, _Taylor6{T}
    d2 = IntegralThresholds{T}()
    th2 = IntegralThresholds{S3}(S3(d2.schwarz), S3(d2.density), S3(d2.primitive), S3(d2.prefactor), S3(d2.exponent_cut))
    r3() = zeros(T, no, no, naux)
    R3 = (r3(), r3())
    D3 = (r3(), r3())
    Z3 = zeros(T, n2, naux, n3)
    dB = zeros(T, np, ncl, n3)
    # The auxiliary shells on Taylor centers: fixed (row 1), moving as the first atom (row 2) and, in 6
    # variables, as the second (row 3).
    ax3 = [Shell{S3}(_seed(S3, s.center, o), s.atom, s.l, S3.(s.exponents), S3.(s.coefficients), s.ao_offset) for o in (-1, 0), s in aux.shells]
    ax6 = [Shell{S6}(_seed(S6, s.center, o), s.atom, s.l, S6.(s.exponents), S6.(s.coefficients), s.ao_offset) for o in (-1, 0, 3), s in aux.shells]
    return RIHessianWorkspace{T}(
        natom, nao, naux, no, _TaylorPairs{S3}(l, np2, L, lw, Lh, th), _TaylorPairs{S6}(l, np2, L, lw, Lh, th), th2,
        ax3, ax6, ERIWorkspace(eng, aux), zeros(T, np), zeros(T, naux), zeros(T, naux), zeros(T, naux), zeros(T, np, ncl), zeros(T, np, ncl),
        zeros(T, nao, nao), zeros(T, nao, no), (zeros(T, nao, no), zeros(T, nao, no)), R3, map(x -> reshape(x, n2, naux), R3),
        D3, map(x -> reshape(x, n2, naux), D3), zeros(T, naux, naux), zeros(T, naux, naux), zeros(T, naux, n3), zeros(T, naux, n3),
        zeros(T, naux, n3), (zeros(T, n2, naux, n3), zeros(T, n2, naux, n3)), Z3, reshape(Z3, n2 * naux, n3), zeros(T, n3, n3),
        dB, reshape(dB, np, ncl * n3), zeros(T, ncl * n3), zeros(T, no, no),
    )
end

"""
    ri_hessian_contract!(H::AbstractMatrix{T}, ctx::RIContext{T}, ws::RIHessianWorkspace{T},
                         orbitals::NTuple{N,AbstractMatrix}; exx::Real, coulomb::Real = 1) -> H

Add to `H` (`3N × 3N`, row and column `3(a − 1) + k`, indexed through its axes) the second
derivatives with respect to the nuclear positions of the density-fitted two-electron energy at fixed
orbital factors, and return `H`. The factors `X_s = orbitals[s]` (`nao × n_s`, `n_s ≤ nocc_max`, read
through their axes) give the densities `P = 2 X₁X₁ᵀ` (`N = 1`, closed shell) or `P = X₁X₁ᵀ + X₂X₂ᵀ`
(`N = 2`, one factor per spin), and the energy is the density-fitted one of the
`RIJ`, `RIJK` and `RIK` paths:

    E = coulomb · ½ γᵀ V⁺ γ − exx · c Σ_s Σ_ij R^s_ij V⁻ R^sᵀ_ij,     γ_A = Σ_μν P_μν (μν|A),
    R^s_ij,A = Σ_μν X_μi X_νj (μν|A),   c = 1 (N = 1), ½ (N = 2),

with `V⁺` the pseudo-inverse metric of `ctx` (`inv_metric`) and `V⁻ = Vinvhalf²`; the metric
inverses are differentiated as inverses (the derivative of the projector onto the kept eigenvectors
is not included, as in [`ri_three_center_gradient!`](@ref)). With `d = V⁺γ` and `D = R V⁻`,

    ∂²E/∂x∂y = Σ Γ (μν|A)^{xy} + Σ Γ₂ (A|B)^{xy}
             + coulomb · uˣᵀ V⁺ uʸ − 2 exx c Σ_s Σ_ij Uˣ_ij V⁻ Uʸᵀ_ij,
    uˣ = γˣ − Vˣ d,   Uˣ = Rˣ − D Vˣ,

where `Γ` and `Γ₂` are the weights of the gradient (`coulomb P d_A` less the exchange term
`2 exx c X D_A Xᵀ`, and `−½ coulomb d dᵀ + exx c Σ_s Dᵀ D`). The second derivatives of the
three-center integrals `(μν|A)` and of the two-center `(A|B)` and their first derivatives come from
one PureTaylor evaluation of each shell pair with each auxiliary shell (in the coordinates of its
moving atoms, the last of up to three distinct atoms fixed by translational invariance) and of each
pair of auxiliary shells on different atoms. The three-center values for `γ` and `R` are computed
by [`three_center_block!`](@ref), one auxiliary shell at a time.

`RIJ` is `coulomb = 1, exx = 0` here with the exact exchange of [`eri_hessian_contract!`](@ref)
(`coulomb = 0`); `RIK` is `coulomb = 0` here with the exact Coulomb term; `RIJK` is both here.

Throws an `ArgumentError` for other than one or two factors or a factor with more than `nocc_max`
columns, and a `DimensionMismatch` for a workspace of another context's sizes, a factor without
`nao` rows, or an `H` that is not `3N × 3N` with `N` at least the largest atom index of the shells.
"""
function ri_hessian_contract!(
        H::AbstractMatrix{T}, ctx::RIContext{T}, ws::RIHessianWorkspace{T}, orbitals::NTuple{N, AbstractMatrix};
        exx::Real, coulomb::Real = 1,
    ) where {T <: AbstractFloat, N}
    1 <= N <= 2 || throw(ArgumentError(@msg("integrals: ri_hessian_contract! takes one or two orbital factors, got $(N)")))
    eng, aux = ctx.eng, ctx.aux
    nao = eng.basis.nao
    (ws.nao == nao && ws.naux == aux.nao) || throw(
        DimensionMismatch(@msg("integrals: the RIHessianWorkspace is for $(ws.nao) functions and $(ws.naux) auxiliary ones, the context has $(nao) and $(aux.nao)"))
    )
    _check_H(H, ws.natom)
    for s in 1:N
        m, n = size(orbitals[s])
        m == nao || throw(DimensionMismatch(@msg("integrals: orbital factor $(s) is $(m)×$(n), the basis has $(nao) functions")))
        n <= ws.nocc || throw(ArgumentError(@msg("integrals: orbital factor $(s) has $(n) columns, above nocc_max = $(ws.nocc)")))
    end
    cj, x = T(coulomb), T(exx)
    w = N == 1 ? x : x / 2
    doJ, doK = !iszero(cj), !iszero(x)
    _ri_factors!(ws, orbitals, N == 1 ? T(2) : one(T))
    _ri_fit_values!(ws, ctx, cj, w, doJ, doK, N)
    fill!(ws.u, zero(T))
    foreach(U -> fill!(U, zero(T)), ws.U)
    fill!(ws.Hbuf, zero(T))
    for c in eachindex(aux.shells)
        Gb = _ri_weights!(ws, aux, c, cj, w, doJ, doK, N)
        fill!(ws.dB, zero(T))
        for a in eachindex(eng.basis.shells), b in 1:a
            _ri_triple_hessian!(ws, eng, aux, Gb, a, b, c)
        end
        _ri_first_order!(ws, aux, c, doJ, doK, N)
    end
    for a in eachindex(aux.shells), b in 1:(a - 1)
        _ri_pair_hessian!(ws, aux, a, b, ctx.eng.boys, doJ, doK, N)
    end
    if doJ
        mul!(ws.y, transpose(ctx.metric_vectors), ws.u)
        for j in axes(ws.y, 2), i in axes(ws.y, 1)
            ws.yi[i, j] = ctx.inv_metric[i] * ws.y[i, j]
        end
        mul!(ws.Hbuf, transpose(ws.y), ws.yi, cj, one(T))
    end
    if doK
        for s in 1:N
            U = ws.U[s]
            for k in axes(U, 3)
                mul!(view(ws.Z3, :, :, k), view(U, :, :, k), ctx.Vinvhalf)
            end
            mul!(ws.Hbuf, transpose(ws.Z2), ws.Z2, -2w, one(T))
        end
    end
    _add_block!(H, ws.Hbuf)
    return H
end

# The factors copied into `ws.X` (zero beyond their columns) and the packed total density
# `c Σ_s X_s X_sᵀ`, `2P` off the diagonal (the layout of `ri_coulomb!`).
function _ri_factors!(ws::RIHessianWorkspace{T}, orbitals::Tuple, c::T) where {T}
    fill!(ws.M, zero(T))
    for s in 1:2
        Xs = ws.X[s]
        fill!(Xs, zero(T))
        s <= length(orbitals) || continue
        O = orbitals[s]
        o1, o2 = firstindex(O, 1) - 1, firstindex(O, 2) - 1
        for i in 1:size(O, 2), μ in 1:size(O, 1)
            Xs[μ, i] = T(O[o1 + μ, o2 + i])
        end
        mul!(ws.M, Xs, transpose(Xs), c, one(T))
    end
    p = 0
    for μ in axes(ws.M, 1), ν in 1:μ
        p += 1
        ws.pp[p] = μ == ν ? ws.M[μ, μ] : 2ws.M[μ, ν]
    end
    return nothing
end

# M[μ, ν] = M[ν, μ] = B[pair_index(μ, ν), k].
function _unpack_pairs!(M::Matrix{T}, B::AbstractMatrix{T}, k::Int) where {T}
    p = 0
    for μ in axes(M, 1), ν in 1:μ
        p += 1
        M[μ, ν] = B[p, k]
        M[ν, μ] = B[p, k]
    end
    return M
end

# The columns of the auxiliary shell `c`: its three-center block in `ws.S`, a view of the first
# `ncart(l)` columns, and its function range.
function _ri_columns!(ws::RIHessianWorkspace, ctx_eng::MDEngine, aux::BasisSet, c::Int)
    sc = aux.shells[c]
    nc = ncart(sc.l)
    Sb = view(ws.S, :, 1:nc)
    three_center_block!(Sb, ws.eri, ctx_eng, aux, c:c)
    return Sb, (sc.ao_offset + 1):(sc.ao_offset + nc)
end

# γ = Bᵀ P_packed and d = V⁺γ (J); R = Xᵀ B_A X and D = R V⁻ (K); the two-center weight Γ₂ =
# −½ coulomb d dᵀ + w Σ_s Dᵀ D.
function _ri_fit_values!(ws::RIHessianWorkspace{T}, ctx::RIContext{T}, cj::T, w::T, doJ::Bool, doK::Bool, N::Int) where {T}
    aux = ctx.aux
    for c in eachindex(aux.shells)
        Sb, cols = _ri_columns!(ws, ctx.eng, aux, c)
        doJ && mul!(view(ws.gamma, cols), transpose(Sb), ws.pp)
        doK || continue
        for s in 1:N, (k, A) in enumerate(cols)
            _unpack_pairs!(ws.M, Sb, k)
            mul!(ws.Tmp, ws.M, ws.X[s])
            mul!(view(ws.R3[s], :, :, A), transpose(ws.X[s]), ws.Tmp)
        end
    end
    if doJ
        mul!(ws.t, transpose(ctx.metric_vectors), ws.gamma)
        for k in eachindex(ws.t, ctx.inv_metric)
            ws.t[k] *= ctx.inv_metric[k]
        end
        mul!(ws.d, ctx.metric_vectors, ws.t)
        mul!(ws.G2, ws.d, transpose(ws.d), -cj / 2, zero(T))
    else
        fill!(ws.d, zero(T))
        fill!(ws.G2, zero(T))
    end
    if doK
        mul!(ws.Vm, ctx.Vinvhalf, ctx.Vinvhalf)
        for s in 1:N
            mul!(ws.D2[s], ws.R2[s], ws.Vm)
            mul!(ws.G2, transpose(ws.D2[s]), ws.D2[s], w, one(T))
        end
    end
    return nothing
end

# The weight block `Γ` of the auxiliary shell `c` in `ws.G`, a view of its columns:
# `coulomb P_packed d_A` (J) less `(2 or 4) w (X D_A Xᵀ)_μν` (K).
function _ri_weights!(ws::RIHessianWorkspace{T}, aux::BasisSet, c::Int, cj::T, w::T, doJ::Bool, doK::Bool, N::Int) where {T}
    sc = aux.shells[c]
    nc = ncart(sc.l)
    Gb = view(ws.G, :, 1:nc)
    fill!(Gb, zero(T))
    for k in 1:nc
        A = sc.ao_offset + k
        if doJ
            dA = cj * ws.d[A]
            for p in eachindex(ws.pp)
                Gb[p, k] = ws.pp[p] * dA
            end
        end
        doK || continue
        for s in 1:N
            mul!(ws.Tmp, ws.X[s], view(ws.D3[s], :, :, A))
            mul!(ws.M, ws.Tmp, transpose(ws.X[s]))
            p = 0
            for μ in axes(ws.M, 1), ν in 1:μ
                p += 1
                Gb[p, k] -= (μ == ν ? 2 : 4) * w * ws.M[μ, ν]
            end
        end
    end
    return Gb
end

# The triple of the shell pair `(a, b)`, `a ≥ b`, and the auxiliary shell `c`: its second derivatives
# weighted by `Γ` into `ws.Hbuf` and its first derivatives into `ws.dB`.
function _ri_triple_hessian!(ws::RIHessianWorkspace{T}, eng::MDEngine{T}, aux::BasisSet{T}, Gb::AbstractMatrix{T}, a::Int, b::Int, c::Int) where {T}
    shells = eng.basis.shells
    sc = aux.shells[c]
    mv, k = _distinct((shells[a].atom, shells[b].atom, sc.atom, sc.atom))
    k == 1 && return nothing
    k == 2 && return _ri_triple_taylor!(ws, ws.t3, ws.ax3, eng, aux, Gb, a, b, c, mv, k)
    return _ri_triple_taylor!(ws, ws.t6, ws.ax6, eng, aux, Gb, a, b, c, mv, k)
end

function _ri_triple_taylor!(
        ws::RIHessianWorkspace{T}, t::_TaylorPairs{S}, ax::Matrix{Shell{S}}, eng::MDEngine{T}, aux::BasisSet{T},
        Gb::AbstractMatrix{T}, a::Int, b::Int, c::Int, mv::NTuple{4, Int}, k::Int
    ) where {T, S}
    shells = eng.basis.shells
    sa, sb, sc = shells[a], shells[b], aux.shells[c]
    _fill_pair!(t, 1, sa, sb, _seed(S, sa.center, _offset(sa.atom, mv, k)), _seed(S, sb.center, _offset(sb.atom, mv, k)))
    t.bra[1] = 0
    oc = _offset(sc.atom, mv, k)
    scS = ax[oc < 0 ? 1 : oc ÷ 3 + 2, c]
    pd = t.pd
    la, lb, lc = sa.l, sb.l, sc.l
    block = _md_block!(t.eri, _PairSide(pd, pd.prim_range[1], la, lb, false), _ShellSide(scS), t.th, eng.boys)
    na, nb, nc = ncart(la), ncart(lb), ncart(lc)
    cs, xs = eng.pairs.comp_scale, ws.eri.cscale
    co = _comp_offset(lc)
    oa, ob = sa.ao_offset, sb.ao_offset
    dB = ws.dB
    fx = 3(mv[k] - 1)
    e = zero(S)
    for kk in 1:nc, j in 1:nb, i in 1:na
        μ, ν = oa + i, ob + j
        μ >= ν || continue
        p = pair_index(μ, ν)
        v = block[i + (j - 1) * na, kk] * ((cs[μ] * cs[ν]) * xs[co + kk])
        e += Gb[p, kk] * v
        for q in 1:(k - 1), x in 1:3
            g = _d1(v, 3(q - 1) + x)
            dB[p, kk, 3(mv[q] - 1) + x] += g
            dB[p, kk, fx + x] -= g
        end
    end
    _add_translated!(ws.Hbuf, e, mv, k)
    return nothing
end

# The first derivatives of `γ` (into `ws.u`) and of `R` (into `ws.U`) of the auxiliary shell `c`, from
# its three-center first derivatives in `ws.dB`.
function _ri_first_order!(ws::RIHessianWorkspace{T}, aux::BasisSet{T}, c::Int, doJ::Bool, doK::Bool, N::Int) where {T}
    sc = aux.shells[c]
    nc, o = ncart(sc.l), sc.ao_offset
    ncl = size(ws.dB, 2)
    n3 = size(ws.dB, 3)
    if doJ
        mul!(ws.ut, transpose(ws.dBm), ws.pp)
        for x in 1:n3, kk in 1:nc
            ws.u[o + kk, x] += ws.ut[kk + (x - 1) * ncl]
        end
    end
    doK || return nothing
    no = ws.nocc
    for x in 1:n3, kk in 1:nc
        col = kk + (x - 1) * ncl
        all(iszero, view(ws.dBm, :, col)) && continue
        _unpack_pairs!(ws.M, ws.dBm, col)
        for s in 1:N
            mul!(ws.Tmp, ws.M, ws.X[s])
            mul!(ws.Rx, transpose(ws.X[s]), ws.Tmp)
            U = ws.U[s]
            for j in 1:no, i in 1:no
                U[i + (j - 1) * no, o + kk, x] += ws.Rx[i, j]
            end
        end
    end
    return nothing
end

# The auxiliary shells `a > b` on different atoms: the second derivatives of `(A|B)` weighted by `Γ₂`
# into `ws.Hbuf`, and the terms `−Vˣ d` of `u` and `−D Vˣ` of `U`.
function _ri_pair_hessian!(ws::RIHessianWorkspace{T}, aux::BasisSet{T}, a::Int, b::Int, boys::F, doJ::Bool, doK::Bool, N::Int) where {T, F}
    sa, sb = aux.shells[a], aux.shells[b]
    sa.atom == sb.atom && return nothing
    S = _Taylor3{T}
    block = _md_block!(ws.t3.eri, _ShellSide(ws.ax3[2, a]), _ShellSide(ws.ax3[1, b]), ws.th2, boys)
    xs = ws.eri.cscale
    ca, cb = _comp_offset(sa.l), _comp_offset(sb.l)
    xa0, xb0 = 3(sa.atom - 1), 3(sb.atom - 1)
    e = zero(S)
    for j in 1:ncart(sb.l), i in 1:ncart(sa.l)
        A, B = sa.ao_offset + i, sb.ao_offset + j
        v = block[i, j] * (xs[ca + i] * xs[cb + j])
        e += (ws.G2[A, B] + ws.G2[B, A]) * v
        for x in 1:3
            g = _d1(v, x)
            xa, xb = xa0 + x, xb0 + x
            if doJ
                ws.u[A, xa] -= g * ws.d[B]
                ws.u[A, xb] += g * ws.d[B]
                ws.u[B, xa] -= g * ws.d[A]
                ws.u[B, xb] += g * ws.d[A]
            end
            doK || continue
            for s in 1:N
                U, D = ws.U[s], ws.D2[s]
                for r in axes(D, 1)
                    U[r, A, xa] -= g * D[r, B]
                    U[r, A, xb] += g * D[r, B]
                    U[r, B, xa] -= g * D[r, A]
                    U[r, B, xb] += g * D[r, A]
                end
            end
        end
    end
    _add_translated!(ws.Hbuf, e, (sa.atom, sb.atom, 0, 0), 2)
    return nothing
end
