# The in-core 8-fold packed store of the electron-repulsion integrals of an `MDEngine`, and the
# Coulomb and exchange matrices it gives.

"""
    PackedERI{T<:AbstractFloat}
    PackedERI(eng::MDEngine{T}; memory_limit_bytes::Int) -> PackedERI{T}

The electron-repulsion integrals `(μν|λσ)` of the engine's basis set (`nao` functions), stored
once per 8-fold permutational class in `eri`: with the function pairs `ij = μ(μ − 1)/2 + ν`
(`μ ≥ ν`) and `kl = λ(λ − 1)/2 + σ` (`λ ≥ σ`), the integral with `ij ≥ kl` is at
`ij(ij − 1)/2 + kl`, for `npair = nao(nao + 1)/2` pairs and `npair(npair + 1)/2` entries.

The store holds the integrals that [`jk!`](@ref) on the engine keeps before its density screen:
those of the unique shell quartets with `Q_ab Q_cd ≥ thresholds.schwarz`
([`schwarz_bounds`](@ref)) and with `|(μν|λσ)| ≥ thresholds.primitive`; every other entry is
zero. The engine's exponent and prefactor cuts act inside [`eri_shell_quartet!`](@ref), which
computes the integrals with the engine's own `ERIWorkspace`.

Throws an `ArgumentError` naming both byte counts when the `npair(npair + 1)/2 · sizeof(T)` bytes
of the store exceed `memory_limit_bytes`; nothing is allocated before this check.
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

function PackedERI(eng::MDEngine{T}; memory_limit_bytes::Int) where {T <: AbstractFloat}
    nao = eng.basis.nao
    npair = nao * (nao + 1) ÷ 2
    _check_packed_eri(T, nao, memory_limit_bytes)
    eri = zeros(T, npair * (npair + 1) ÷ 2)
    shells = eng.basis.shells
    lmax = 0
    for s in shells
        lmax = max(lmax, s.l)
    end
    m = ncart(lmax)
    block = zeros(T, m, m, m, m)
    ws = eng.workspaces[1]
    Q = eng.pairs.Q
    th = eng.thresholds
    for a in eachindex(shells), b in 1:a, c in 1:a, d in 1:(c == a ? b : c)
        Q[a, b] * Q[c, d] < th.schwarz && continue
        sa, sb, sc, sd = shells[a], shells[b], shells[c], shells[d]
        na, nb, nc, nd = ncart(sa.l), ncart(sb.l), ncart(sc.l), ncart(sd.l)
        buf = view(block, 1:na, 1:nb, 1:nc, 1:nd)
        eri_shell_quartet!(buf, ws, eng, a, b, c, d)
        oa, ob, oc, od = sa.ao_offset, sb.ao_offset, sc.ao_offset, sd.ao_offset
        # Within a quartet with equal shells, the elements that are permutations of one another
        # hold one integral: only the one with i ≥ j, k ≥ l and ij ≥ kl is stored.
        for l in 1:nd, k in 1:nc, j in 1:nb, i in 1:na
            (a == b && i < j) && continue
            (c == d && k < l) && continue
            ij, kl = _pair(oa + i, ob + j), _pair(oc + k, od + l)
            (a == c && b == d && ij < kl) && continue
            I = buf[i, j, k, l]
            abs(I) < th.primitive && continue
            eri[_packed_index(max(ij, kl), min(ij, kl))] = I
        end
    end
    return PackedERI{T}(nao, eri)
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

# The canonical integrals in storage order: `(μ, ν)` with `ν ≤ μ` is the pair `ij`, and `(λ, σ)`
# runs over the pairs `kl ≤ ij` in order, so the position `p` advances by one per integral.
function _packed_jk!(Js::Tuple, Ks::Tuple, store::PackedERI{T}, Ps::Tuple, ::Val{doK}) where {T, doK}
    eri = store.eri
    nao = store.nao
    half = inv(T(2))
    p = 0
    for μ in 1:nao, ν in 1:μ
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
    end
    return nothing
end
