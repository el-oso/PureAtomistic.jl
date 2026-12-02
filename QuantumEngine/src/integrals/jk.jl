# Integral-direct Coulomb and exchange matrices over the unique shell quartets of an `MDEngine`,
# and the contract of the two-electron integral engines.

"""
    JKWorkspace{T<:AbstractFloat,E}
    JKWorkspace(eng::MDEngine{T}) -> JKWorkspace{T}

Scratch of [`jk!`](@ref), [`coulomb!`](@ref) and [`exchange!`](@ref) on the engine `eng`, which
it keeps and which every call must pass again: an [`ERIWorkspace`](@ref) of its own (the engine
is never mutated), the shell-pair density maxima `pmax` (`nshell × nshell`), and the quartet
block buffer `block` (`ncart(lmax)^4`), of which each shell quartet uses a one-based view of its
own size.

The fields `nschwarz::Int` and `ndensity::Int` are diagnostics: the numbers of unique shell
quartets the last call of `jk!`, `coulomb!` or `exchange!` skipped by the Schwarz screen and by
the density screen.
"""
mutable struct JKWorkspace{T <: AbstractFloat, E <: MDEngine{T}}
    const eng::E
    const eri::ERIWorkspace{T}
    const pmax::Matrix{T}
    const block::Array{T, 4}
    nschwarz::Int
    ndensity::Int
    JKWorkspace{T, E}(eng, eri, pmax, block, nschwarz, ndensity) where {T, E} =
        new{T, E}(eng, eri, pmax, block, nschwarz, ndensity)
end

function JKWorkspace(eng::MDEngine{T}) where {T <: AbstractFloat}
    shells = eng.basis.shells
    lmax = 0
    for s in shells
        lmax = max(lmax, s.l)
    end
    n = ncart(lmax)
    nsh = length(shells)
    return JKWorkspace{T, typeof(eng)}(
        eng, ERIWorkspace(eng.workspaces[1].L, T), zeros(T, nsh, nsh), zeros(T, n, n, n, n), 0, 0
    )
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
`ws.ndensity`.

Throws an `ArgumentError` if `ws` was built for another engine, if there are other than one or
two densities, or if the tuples are not matrices of matched lengths, and a `DimensionMismatch`
for a density, J or (with `want_K`) K matrix that is not `nao × nao`.
"""
function jk!(
        J::NTuple{N, AbstractMatrix}, K::NTuple{N, AbstractMatrix}, ws::JKWorkspace, eng::MDEngine,
        densities::NTuple{N, AbstractMatrix}; want_K::Bool = true,
    ) where {N}
    _check_workspace(ws, eng)
    1 <= N <= 2 || throw(ArgumentError(lazy"integrals: jk! takes one or two densities, got $(N)"))
    nao = eng.basis.nao
    _check_sizes(densities, "density", nao, 1)
    _check_sizes(J, "J", nao, 1)
    want_K && _check_sizes(K, "K", nao, 1)
    _zero!(J)
    if want_K
        _zero!(K)
        _direct!(J, K, ws, eng, densities, _JKScreen(), Val(true), Val(true))
    else
        _direct!(J, K, ws, eng, densities, _JKScreen(), Val(true), Val(false))
    end
    return nothing
end

# Tuples of other lengths or element types, so that the engine contract's `jk!(::NTuple, …)` has
# a method; it only reports the mismatch.
jk!(J::NTuple, K::NTuple, ws::JKWorkspace, eng::MDEngine, densities::NTuple; want_K::Bool = true) =
    throw(ArgumentError("integrals: jk! takes tuples of matrices, as many in J and in K as densities"))

"""
    coulomb!(J::AbstractMatrix, ws::JKWorkspace, eng::MDEngine, P::AbstractMatrix) -> nothing

Overwrite `J` with the Coulomb matrix of `P` alone, as [`jk!`](@ref) computes it (the same
quartet loop, Schwarz screen, weights and integral skip, `P` read from its lower triangle), with
the J-only density screen: `Q_ab Q_cd P_max < thresholds.density` with `P_max = max(P_ab, P_cd)`.
No exchange term is formed. Throws as `jk!` does.
"""
function coulomb!(J::AbstractMatrix, ws::JKWorkspace, eng::MDEngine, P::AbstractMatrix)
    _check_workspace(ws, eng)
    nao = eng.basis.nao
    _check_sizes((P,), "density", nao, 1)
    _check_sizes((J,), "J", nao, 1)
    fill!(J, zero(eltype(J)))
    _direct!((J,), (J,), ws, eng, (P,), _CoulombScreen(), Val(true), Val(false))
    return nothing
end

"""
    exchange!(K::AbstractMatrix, ws::JKWorkspace, eng::MDEngine, P::AbstractMatrix) -> nothing

Overwrite `K` with the exchange matrix of `P` alone, as [`jk!`](@ref) computes it (the same
quartet loop, Schwarz screen, weights and integral skip, `P` read from its lower triangle), with
the K-only density screen: `Q_ab Q_cd P_max < thresholds.density` with
`P_max = max(P_ac, P_ad, P_bc, P_bd)`. No Coulomb term is formed. Throws as `jk!` does.
"""
function exchange!(K::AbstractMatrix, ws::JKWorkspace, eng::MDEngine, P::AbstractMatrix)
    _check_workspace(ws, eng)
    nao = eng.basis.nao
    _check_sizes((P,), "density", nao, 1)
    _check_sizes((K,), "K", nao, 1)
    fill!(K, zero(eltype(K)))
    _direct!((K,), (K,), ws, eng, (P,), _ExchangeScreen(), Val(false), Val(true))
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
        throw(DimensionMismatch(lazy"integrals: $(name) $(n) is $(m)×$(k), the basis has $(nao) functions"))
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

# The quartet loop shared by the three entries: `screen` picks the density screen, `doJ` and
# `doK` the terms scattered into `Js` and `Ks`, one pair per density of `Ps`.
function _direct!(
        Js::Tuple, Ks::Tuple, ws::JKWorkspace{T}, eng::MDEngine{T}, Ps::Tuple, screen,
        ::Val{doJ}, ::Val{doK},
    ) where {T, doJ, doK}
    shells = eng.basis.shells
    Q = eng.pairs.Q
    th = eng.thresholds
    pm = _density_max!(ws.pmax, shells, Ps)
    half = inv(T(2))
    nschwarz = 0
    ndensity = 0
    for a in eachindex(shells), b in 1:a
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
                w = one(T)
                a == b && (w *= half)
                c == d && (w *= half)
                (a == c && b == d) && (w *= half)
                na, nb, nc, nd = ncart(sa.l), ncart(sb.l), ncart(sc.l), ncart(sd.l)
                buf = view(ws.block, 1:na, 1:nb, 1:nc, 1:nd)
                eri_shell_quartet!(buf, ws.eri, eng, a, b, c, d)
                oa, ob, oc, od = sa.ao_offset, sb.ao_offset, sc.ao_offset, sd.ao_offset
                for l in 1:nd, k in 1:nc, j in 1:nb, i in 1:na
                    I = buf[i, j, k, l]
                    abs(I) < th.primitive && continue
                    _scatter!(Js, Ks, Ps, w * I, oa + i, ob + j, oc + k, od + l, Val(doJ), Val(doK))
                end
            end
        end
    end
    ws.nschwarz = nschwarz
    ws.ndensity = ndensity
    return nothing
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

@contract AbstractIntegralEngine "Two-electron integrals over a basis set." begin
    jk!(::NTuple, ::NTuple, ::JKWorkspace, ::Self, ::NTuple)::Nothing => "integral-direct J and K of one or two densities"
    eri_shell_quartet!(::AbstractArray, ::ERIWorkspace, ::Self, ::Int, ::Int, ::Int, ::Int)::AbstractArray => "the ERI block of a shell quartet"
    schwarz_bounds(::Self)::AbstractMatrix => "the Schwarz bounds of the shell pairs"
end

# Checked at precompile time: the engine has every method of the contract and each infers its
# declared return type.
@verify MDEngine{Float64, typeof(boys!)} trim_compat = true
