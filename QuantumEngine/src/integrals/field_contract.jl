# The nuclear derivatives of the two-electron energy's second field derivatives at fixed densities,
# for the six pairs of field components in one pass over the derivative quartets.

# Density slots per spin channel in the workspace copy: 1 is `P0`, `1 + k` is `P1_k`, `4 + p` is
# `P2_p`; channel `s` starts at slot `10 (s − 1)`.
const _FIELD_SLOTS = 10

# The field components `(i, j)`, `i ≤ j`, of the six pairs `p`.
const _FIELD_PAIRS = ((1, 1), (1, 2), (1, 3), (2, 2), (2, 3), (3, 3))

# One chunk's scratch: the derivative scratch with `gam` and `H` sized for six weight sets (its `V`
# and `U` are unused), the ket sums `V` (`ldb × ncd`) and `W` (three blocks of `nhab × ncd`), and
# the sums `acc` of one quartet: the bra-center, bra-translation and ket-center terms, each `3 × 6`.
struct _FieldScratch{T}
    s::_DerivScratch{T}
    V::Vector{T}
    W::Vector{T}
    acc::Vector{T}
    _FieldScratch{T}(s, V, W, acc) where {T} = new{T}(s, V, W, acc)
end

function _field_scratch(::Type{T}, lmax::Int, nket::Int) where {T}
    b = _deriv_scratch(T, 4lmax + 1, lmax, 2lmax + 1, nket)
    nh = _hermite_level(2lmax + 2)
    nc = ncart(lmax)^2
    s = _DerivScratch{T}(b.eri, zeros(T, 6 * nc * nc), b.bra, zeros(T, 4 * nh * nc * 6), b.ket, T[], T[], b.hshift)
    return _FieldScratch{T}(s, zeros(T, nh * nc), zeros(T, 3 * nh * nc), zeros(T, 54))
end

# The job of one call: the engine, each worker's scratch, each chunk's accumulator `accG[v][atom, k, p]`, the
# symmetric density copy `dens[slot, μ, ν]`, the shell-pair density maxima, the exchange fraction and
# Coulomb factor, the number of spin channels and the number of workers.
struct _FieldJob{T, E}
    eng::E
    scr::Vector{_FieldScratch{T}}
    accG::Vector{Array{T, 3}}
    dens::Array{T, 3}
    pmax::Matrix{T}
    exx::T
    coulomb::T
    nch::Int
    nworkers::Int
    _FieldJob{T, E}(eng, scr, accG, dens, pmax, exx, coulomb, nch, nworkers) where {T, E} =
        new{T, E}(eng, scr, accG, dens, pmax, exx, coulomb, nch, nworkers)
end

"""
    FieldGradientWorkspace{T<:AbstractFloat,E}
    FieldGradientWorkspace(eng::MDEngine{T}; nworkers::Int = 1) -> FieldGradientWorkspace{T}

Scratch of [`field_gradient_contract!`](@ref) on the engine `eng`, which it keeps and which every
call must pass again. For each worker it holds the derivative scratch of
[`ERIGradientWorkspace`](@ref) with the weight and bra-product arrays six times as long, the
ket sums of the four ket blocks; for each of the $(_HESS_CHUNKS) chunks of a call an accumulator `natom × 3 × 6`; once, a copy of the densities
(`20 nao² sizeof(T)` bytes) and the shell-pair density maxima.

A call runs on `w = min(nworkers, $(_HESS_CHUNKS))` workers, `w − 1` tasks that the constructor starts and the calling task. The shell pairs are
divided into $(_HESS_CHUNKS) fixed chunks, each with its own accumulator, summed in chunk order, so results are `==` for every worker
count. Each task keeps its thread until `close(ws)` or until `ws` is garbage collected. A workspace serves one call at a time.

Throws an `ArgumentError` unless `eng` was built with `deriv_order = 1`, for `nworkers < 1`, for
`nworkers` above `Threads.nthreads(:default)`, and when the open threaded workspaces keep the
threads the workers need.
"""
mutable struct FieldGradientWorkspace{T <: AbstractFloat, E <: MDEngine{T}}
    const eng::E
    const nworkers::Int
    const natom::Int
    const scr::Vector{_FieldScratch{T}}
    const accG::Vector{Array{T, 3}}
    const dens::Array{T, 3}
    const pmax::Matrix{T}
    const workers::Union{Nothing, ChunkWorkers{_FieldJob{T, E}}}
    @atomic busy::Bool
    FieldGradientWorkspace{T, E}(eng, nworkers, natom, scr, accG, dens, pmax, workers, busy) where {T, E} =
        new{T, E}(eng, nworkers, natom, scr, accG, dens, pmax, workers, busy)
end

function FieldGradientWorkspace(eng::MDEngine{T}; nworkers::Int = 1) where {T <: AbstractFloat}
    eng.pairs.deriv_order == 1 ||
        throw(ArgumentError("integrals: field gradients need an MDEngine built with deriv_order = 1"))
    nworkers >= 1 || throw(ArgumentError(@msg("integrals: nworkers must be ≥ 1, got $(nworkers)")))
    nworkers > 1 && _check_nworkers(nworkers)
    w = min(nworkers, _HESS_CHUNKS)
    shells = eng.basis.shells
    lmax = _lmax(eng.basis)
    nket = 0
    for (i, j) in shell_pairs(eng.basis)
        li, lj = shells[i].l, shells[j].l
        np = length(shells[i].exponents) * length(shells[j].exponents)
        nket = max(nket, 4 * _hermite_level(li + lj + 2) * ncart(li) * ncart(lj) * np)
    end
    natom = 0
    for s in shells
        natom = max(natom, s.atom)
    end
    nao = eng.basis.nao
    nsh = length(shells)
    E = typeof(eng)
    scr = _FieldScratch{T}[]
    accG = Array{T, 3}[]
    for _ in 1:w
        push!(scr, _field_scratch(T, lmax, nket))
    end
    for _ in 1:_HESS_CHUNKS
        push!(accG, zeros(T, natom, 3, 6))
    end
    workers = w > 1 ? ChunkWorkers{_FieldJob{T, E}}(w) : nothing
    return FieldGradientWorkspace{T, E}(
        eng, w, natom, scr, accG, zeros(T, 2 * _FIELD_SLOTS, nao, nao), zeros(T, nsh, nsh), workers, false
    )
end

function _acquire_field!(ws::FieldGradientWorkspace)
    (@atomicswap ws.busy = true) &&
        throw(ArgumentError("integrals: the FieldGradientWorkspace is in use by another call; a workspace serves one call at a time"))
    return nothing
end

_release_field!(ws::FieldGradientWorkspace) = (@atomic ws.busy = false; nothing)

"""
    close(ws::FieldGradientWorkspace) -> nothing

Stop the worker tasks of a threaded `FieldGradientWorkspace` and free their threads; every later
call on `ws` throws an `ArgumentError` from the worker pool. Closing a closed or a serial
workspace does nothing. Throws an `ArgumentError` while a call runs on `ws`.
"""
function Base.close(ws::FieldGradientWorkspace)
    _acquire_field!(ws)
    try
        workers = ws.workers
        isnothing(workers) || close(workers)
    finally
        _release_field!(ws)
    end
    return nothing
end

# `P_μν` of the lower triangle of a matrix, or of slice `k` of a stack, through the arrays' own axes.
@inline _field_at(P::AbstractMatrix, μ::Int, ν::Int, ::Int) = _lower(P, μ, ν)
@inline function _field_at(P::AbstractArray{<:Any, 3}, μ::Int, ν::Int, k::Int)
    i, j = μ >= ν ? (μ, ν) : (ν, μ)
    return P[firstindex(P, 1) - 1 + i, firstindex(P, 2) - 1 + j, firstindex(P, 3) - 1 + k]
end

# dens[slot, μ, ν] = P_μν (slice `k`), symmetric, from the lower triangle.
function _field_fill!(dens::Array{T, 3}, P, k::Int, slot::Int) where {T}
    n = size(dens, 2)
    for ν in 1:n, μ in 1:n
        dens[slot, μ, ν] = T(_field_at(P, μ, ν, k))
    end
    return dens
end

_field_load!(::Array{T, 3}, ::Tuple{}, ::Tuple{}, ::Tuple{}, ::Int) where {T} = nothing
function _field_load!(dens::Array{T, 3}, P0::Tuple, P1::Tuple, P2::Tuple, o::Int) where {T}
    _field_fill!(dens, first(P0), 1, o + 1)
    for k in 1:3
        _field_fill!(dens, first(P1), k, o + 1 + k)
    end
    for p in 1:6
        _field_fill!(dens, first(P2), p, o + 4 + p)
    end
    return _field_load!(dens, Base.tail(P0), Base.tail(P1), Base.tail(P2), o + _FIELD_SLOTS)
end

# Throws unless every array of `Ps` has the size `want`; `n` numbers the channel in the message.
_field_check!(::Tuple{}, name::String, want::Tuple, n::Int) = nothing
function _field_check!(Ps::Tuple, name::String, want::Tuple, n::Int)
    P = first(Ps)
    size(P) == want ||
        throw(DimensionMismatch(@msg("integrals: $(name) of channel $(n) is $(string(size(P))), the basis needs $(string(want))")))
    return _field_check!(Base.tail(Ps), name, want, n + 1)
end

# pm[a, b] = max over the slots of the sum over channels of the largest |dens| in the block of the
# shell pair (a, b): a quartet is kept when it is kept for the densities of any one of the six sets.
function _field_pmax!(pm::Matrix{T}, shells::Vector, dens::Array{T, 3}, nch::Int) where {T}
    for b in eachindex(shells), a in b:lastindex(shells)
        sa, sb = shells[a], shells[b]
        best = zero(T)
        for slot in 1:_FIELD_SLOTS
            tot = zero(T)
            for s in 0:(nch - 1)
                m = zero(T)
                for j in 1:ncart(sb.l), i in 1:ncart(sa.l)
                    m = max(m, abs(dens[slot + _FIELD_SLOTS * s, sa.ao_offset + i, sb.ao_offset + j]))
                end
                tot += m
            end
            best = max(best, tot)
        end
        pm[a, b] = pm[b, a] = best
    end
    return pm
end

# The weight of one four-index entry for the bilinear form of the densities in slots `a` and `b`:
# `4 j (A_μν B_λσ + B_μν A_λσ) − x (A_μλ B_νσ + B_μλ A_νσ + A_μσ B_νλ + B_μσ A_νλ)`, with the Coulomb
# part from the sum over channels and the exchange part from each channel, `x` already multiplied by
# 2 for two channels. For `a == b` it is twice `_gamma_entry`'s form of the same density.
@inline function _field_entry(
        D::Array{T, 3}, a::Int, b::Int, ::Val{N}, x::T, j::T, μ::Int, ν::Int, λ::Int, σ::Int
    ) where {T, N}
    amn = bmn = als = bls = ex = zero(T)
    for s in 0:(N - 1)
        oa, ob = a + _FIELD_SLOTS * s, b + _FIELD_SLOTS * s
        amn += D[oa, μ, ν]
        bmn += D[ob, μ, ν]
        als += D[oa, λ, σ]
        bls += D[ob, λ, σ]
        ex += D[oa, μ, λ] * D[ob, ν, σ] + D[ob, μ, λ] * D[oa, ν, σ] + D[oa, μ, σ] * D[ob, ν, λ] + D[ob, μ, σ] * D[oa, ν, λ]
    end
    return 4j * (amn * bls + bmn * als) - x * ex
end

# The ket sums of a primitive quartet, which do not depend on the weights: `V[h, c] = Σ R[h + h′]
# K0[h′, c]` for `h ≤ ldb` over the plain ket block at offset `ko` of `s.ket`, and `W_k[h, c]` the
# same for the three ket derivative blocks over `h ≤ nhab`, `h′ ≤ ldk`.
function _field_ket_sums!(sc::_FieldScratch{T}, ldb::Int, nhab::Int, ko::Int, ldk::Int, nhcd::Int, ncd::Int) where {T}
    s = sc.s
    V, W, K, R, hsum = sc.V, sc.W, s.ket, s.eri.R, s.eri.hsum
    for i in 1:(ldb * ncd)
        V[i] = zero(T)
    end
    for i in 1:(3 * nhab * ncd)
        W[i] = zero(T)
    end
    kb = ldk * ncd
    wb = nhab * ncd
    for c in 1:ncd
        vo = (c - 1) * ldb
        wo = (c - 1) * nhab
        uo = ko + (c - 1) * ldk
        for h2 in 1:nhcd
            e = K[uo + h2]
            iszero(e) && continue
            for h1 in 1:ldb
                V[vo + h1] += R[hsum[h1, h2]] * e
            end
        end
        for h2 in 1:ldk
            ex, ey, ez = K[uo + kb + h2], K[uo + 2kb + h2], K[uo + 3kb + h2]
            (iszero(ex) && iszero(ey) && iszero(ez)) && continue
            for h1 in 1:nhab
                r = R[hsum[h1, h2]]
                W[wo + h1] += r * ex
                W[wb + wo + h1] += r * ey
                W[2wb + wo + h1] += r * ez
            end
        end
    end
    return sc
end

# Adds `pref` times the bra-center, bra-translation and ket-center sums of the six pairs of a
# primitive quartet to `acc` (`acc[3 (p − 1) + k]`, `18 + …`, `36 + …`): with `H` the bra products of
# column `c + (p − 1) ncd`, `dA_k = Σ H_{1+k}[h, c] V[h, c]` over `h ≤ ldb`, `dP_k = Σ H_1[h, c]
# V[h + 1_k, c]` and `dC_k = Σ H_1[h, c] W_k[h, c]` over `h ≤ nh`.
function _field_terms!(acc::Vector{T}, sc::_FieldScratch{T}, ldb::Int, nh::Int, ncd::Int, pref::T) where {T}
    s = sc.s
    H, hs, V, W = s.H, s.hshift, sc.V, sc.W
    blk = ldb * 6 * ncd
    wb = nh * ncd
    for p in 1:6
        ax = ay = az = px = py = pz = cx = cy = cz = zero(T)
        for c in 1:ncd
            ho = (c + (p - 1) * ncd - 1) * ldb
            vo = (c - 1) * ldb
            wo = (c - 1) * nh
            for h in 1:ldb
                v = V[vo + h]
                ax += H[blk + ho + h] * v
                ay += H[2blk + ho + h] * v
                az += H[3blk + ho + h] * v
            end
            for h in 1:nh
                x = H[ho + h]
                px += x * V[vo + hs[h, 1]]
                py += x * V[vo + hs[h, 2]]
                pz += x * V[vo + hs[h, 3]]
                cx += x * W[wo + h]
                cy += x * W[wb + wo + h]
                cz += x * W[2wb + wo + h]
            end
        end
        o = 3 * (p - 1)
        acc[o + 1] += pref * ax
        acc[o + 2] += pref * ay
        acc[o + 3] += pref * az
        acc[18 + o + 1] += pref * px
        acc[18 + o + 2] += pref * py
        acc[18 + o + 3] += pref * pz
        acc[36 + o + 1] += pref * cx
        acc[36 + o + 2] += pref * cy
        acc[36 + o + 3] += pref * cz
    end
    return acc
end

# The derivative sums of the unique shell quartet `(ab|cd)` (`a ≥ b`, `c ≥ d`) with weight `w`, into
# `sc.acc` (see `_field_terms!`): the bra-center `dA`, the bra-translation `dP` and the ket-center
# `dC` of each pair; the centers of `b` and `d` take `dP − dA` and `−dP − dC`.
function _field_quartet!(
        sc::_FieldScratch{T}, eng::MDEngine{T}, D::Array{T, 3}, v::Val{N}, x::T, cj::T, a::Int, b::Int, c::Int, d::Int, w::T
    ) where {T, N}
    s = sc.s
    shells = eng.basis.shells
    pd = eng.pairs
    th = eng.thresholds
    sa, sb, sk, sd = shells[a], shells[b], shells[c], shells[d]
    la, lb, lc, ld = sa.l, sb.l, sk.l, sd.l
    na, nb, nc, nd = ncart(la), ncart(lb), ncart(lc), ncart(ld)
    nab, ncd = na * nb, nc * nd
    cs = pd.comp_scale
    oa, ob, oc, od = sa.ao_offset, sb.ao_offset, sk.ao_offset, sd.ao_offset
    g = s.gam
    for p in 1:6
        i1, i2 = _FIELD_PAIRS[p]
        go = (p - 1) * ncd * nab
        for l in 1:nd, k in 1:nc, j in 1:nb, i in 1:na
            μ, ν, λ, σ = oa + i, ob + j, oc + k, od + l
            f = _field_entry(D, 4 + p, 1, v, x, cj, μ, ν, λ, σ) + _field_entry(D, 1 + i1, 1 + i2, v, x, cj, μ, ν, λ, σ)
            g[go + i + (j - 1) * na + (k + (l - 1) * nc - 1) * nab] = w * f * ((cs[μ] * cs[ν]) * (cs[λ] * cs[σ]))
        end
    end
    Lab, Lcd = la + lb, lc + ld
    L = Lab + Lcd
    nhab, nhcd = _hermite_level(Lab + 1), _hermite_level(Lcd + 1)
    ldb, ldk = _hermite_level(Lab + 2), _hermite_level(Lcd + 2)
    rab = pd.prim_range[pair_index(a, b)]
    rcd = pd.prim_range[pair_index(c, d)]
    kstep = 4 * ldk * ncd
    for kcd in rcd
        γ = _first_exponent(sk, sd, kcd, first(rcd))
        _dpair_block!(s.ket, (kcd - first(rcd)) * kstep, ldk, s, pd, kcd, lc, ld, 2γ, true)
    end
    c0 = 2 * T(π)^2 * sqrt(T(π))
    acc = sc.acc
    fill!(acc, zero(T))
    for kab in rab
        p = pd.zeta[kab]
        built = false
        for kcd in rcd
            pd.exparg[kab] + pd.exparg[kcd] > th.exponent_cut && continue
            q = pd.zeta[kcd]
            pref = c0 / (p * q * sqrt(p + q)) * pd.Kab[kab] * pd.Kab[kcd]
            abs(pref) < th.prefactor && continue
            if !built
                α = _first_exponent(sa, sb, kab, first(rab))
                _dpair_block!(s.bra, 0, ldb, s, pd, kab, la, lb, 2α, false)
                _bra_products!(s, ldb, nab, 6ncd, 4)
                built = true
            end
            hermite_R!(s.eri.R, s.eri.F, L + 1, p * q / (p + q), pd.P[kab] - pd.P[kcd], eng.boys)
            _field_ket_sums!(sc, ldb, nhab, (kcd - first(rcd)) * kstep, ldk, nhcd, ncd)
            _field_terms!(acc, sc, ldb, nhab, ncd, pref)
        end
    end
    return sc
end

function chunk!(job::_FieldJob{T}, phase::Int, c::Int) where {T}
    for v in c:job.nworkers:_HESS_CHUNKS
        fill!(job.accG[v], zero(T))
        job.nch == 1 ? _field_loop!(job, Val(1), job.scr[c], v) : _field_loop!(job, Val(2), job.scr[c], v)
    end
    return nothing
end

# The shell quartets of chunk `c` (the shell pairs `(a, b)` with `pair_index(a, b) ≡ c` modulo
# `_HESS_CHUNKS`), visited, weighted and screened as `eri_gradient_contract!` does, into `accG[c]`.
function _field_loop!(job::_FieldJob{T}, v::Val{N}, sc::_FieldScratch{T}, chunk::Int) where {T, N}
    eng = job.eng
    shells = eng.basis.shells
    Q = eng.pairs.Q
    th = eng.thresholds
    pm = job.pmax
    A = job.accG[chunk]
    x = N == 1 ? job.exx : 2 * job.exx
    half = inv(T(2))
    acc = sc.acc
    for a in eachindex(shells), b in 1:a
        mod(pair_index(a, b) - 1, _HESS_CHUNKS) + 1 == chunk || continue
        Qab = Q[a, b]
        for c in 1:a, d in 1:(c == a ? b : c)
            q = Qab * Q[c, d]
            q < th.schwarz && continue
            q * _pmax(_JKScreen(), pm, a, b, c, d) < th.density && continue
            at = shells[a].atom
            (shells[b].atom == at && shells[c].atom == at && shells[d].atom == at) && continue
            wt = one(T)
            a == b && (wt *= half)
            c == d && (wt *= half)
            (a == c && b == d) && (wt *= half)
            _field_quartet!(sc, eng, job.dens, v, x, job.coulomb, a, b, c, d, wt)
            atb, atc, atd = shells[b].atom, shells[c].atom, shells[d].atom
            for p in 1:6, k in 1:3
                o = 3 * (p - 1) + k
                dA, dP, dC = acc[o], acc[18 + o], acc[36 + o]
                A[at, k, p] += dA
                A[atb, k, p] += dP - dA
                A[atc, k, p] += dC
                A[atd, k, p] += -dP - dC
            end
        end
    end
    return nothing
end

"""
    field_gradient_contract!(G::AbstractArray{T,3}, ws::FieldGradientWorkspace{T}, eng::MDEngine{T},
                             P0::NTuple{N}, P1::NTuple{N}, P2::NTuple{N}; exx::Real, coulomb::Real = 1) -> G

Add to `G[atom, k, ij]` (indexed through `G`'s axes: one row per atom, three columns and six
pairs) the derivative along axis `k` of `b(P2_ij, P0) + b(P1_i, P1_j)` at fixed densities, for the
pairs `(i, j)` of field components in the order `(1,1), (1,2), (1,3), (2,2), (2,3), (3,3)`, and
return `G`. With the two-electron energy as a quadratic form in the densities,

    Q[P] = coulomb · ½ Σ P_μν P_λσ (μν|λσ) − exx · ¼ Σ P_μλ P_νσ (μν|λσ)             (N = 1, P the total density)
    Q[P] = coulomb · ½ Σ P_μν P_λσ (μν|λσ) − exx · ½ Σ_s P^s_μλ P^s_νσ (μν|λσ)       (N = 2, P = P¹ + P²)

`b(A, B) = Q[A + B] − Q[A] − Q[B]` is its bilinear form, so `b(P, P) = 2 Q[P]` and the sum is
what `eri_gradient_contract!` gives for `Q`, combined by the polarization identity, in a single
pass over the derivative quartets instead of up to 36.

`P0` (`nao × nao`), `P1` (`nao × nao × 3`) and `P2` (`nao × nao × 6`) hold one array per spin
channel (one for the total density, or α and β), symmetric, each read from its lower triangle
through its own axes. The shell quartets, their weights, the Schwarz screen and the skip of a
quartet on one atom are those of [`eri_gradient_contract!`](@ref). The density screen uses, for each
shell pair, the largest `|P|` of its block over the slots of one set (summed over the channels),
maximized over `P0`, `P1` and `P2`, so a quartet is kept when it is kept for any of the six sums.

The six weight sets share the Hermite sums over the ket: each primitive quartet forms the ket
sums with the plain block and with the three derivative blocks once, and the bra products for all
six sets together. The result is the same, to the last bit, for every number of workers of `ws`.

Throws an `ArgumentError` if `ws` was built for another engine, there are other than one or two
channels, or `ws` is threaded and closed or in use by another call; a `DimensionMismatch` for a
density of another size or a `G` with other than three columns, six pairs and a row for each atom
of the basis.
"""
function field_gradient_contract!(
        G::AbstractArray{T, 3}, ws::FieldGradientWorkspace{T}, eng::MDEngine{T}, P0::NTuple{N, AbstractMatrix},
        P1::NTuple{N, AbstractArray{<:Any, 3}}, P2::NTuple{N, AbstractArray{<:Any, 3}}; exx::Real, coulomb::Real = 1
    ) where {T <: AbstractFloat, N}
    ws.eng === eng || throw(ArgumentError("integrals: the FieldGradientWorkspace belongs to another engine"))
    1 <= N <= 2 || throw(ArgumentError(@msg("integrals: field_gradient_contract! takes one or two spin channels, got $(N)")))
    nao = eng.basis.nao
    _field_check!(P0, "P0", (nao, nao), 1)
    _field_check!(P1, "P1", (nao, nao, 3), 1)
    _field_check!(P2, "P2", (nao, nao, 6), 1)
    (size(G, 1) >= ws.natom && size(G, 2) == 3 && size(G, 3) == 6) ||
        throw(DimensionMismatch(@msg("integrals: G is $(size(G, 1))×$(size(G, 2))×$(size(G, 3)), it needs at least $(ws.natom)×3×6 for the atoms of the basis")))
    _acquire_field!(ws)
    try
        _field_load!(ws.dens, P0, P1, P2, 0)
        _field_pmax!(ws.pmax, eng.basis.shells, ws.dens, N)
        w = ws.nworkers
        job = _FieldJob{T, typeof(eng)}(eng, ws.scr, ws.accG, ws.dens, ws.pmax, T(exx), T(coulomb), N, w)
        if w == 1
            chunk!(job, 1, 1)
        else
            run_chunks!(ws.workers::ChunkWorkers{_FieldJob{T, typeof(eng)}}, job, 1, w)
        end
        o1, o2, o3 = firstindex(G, 1) - 1, firstindex(G, 2) - 1, firstindex(G, 3) - 1
        for p in 1:6, k in 1:3, at in 1:ws.natom
            tot = zero(T)
            for c in 1:_HESS_CHUNKS
                tot += ws.accG[c][at, k, p]
            end
            G[o1 + at, o2 + k, o3 + p] += tot
        end
    finally
        _release_field!(ws)
    end
    return G
end
