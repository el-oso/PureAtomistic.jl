# Exact three-index MO factors of the four-center integrals.

"""
    exact_mo_integrals(eri::PackedERI{T}, C::AbstractMatrix, nocc::Integer, nvir::Integer;
                       frozen = FrozenCore(0), memory_limit_bytes::Int) -> MOIntegrals{T, Array{T,3}}

The [`MOIntegrals`](@ref) of all three blocks whose products are the four-center integrals themselves,
`(pq|rs) = Σ_P B^P_pq B^P_rs`, without an auxiliary basis. The integrals `(μν|λσ)` over the `np = nao(nao +
1)/2` function pairs form a symmetric positive semidefinite `np × np` matrix `V diag(λ) Vᵀ`; the factors
are `V_{μν,P} √λ_P`, transformed to the orbitals `C` as [`ri_mo_integrals`](@ref) transforms the fitted
ones. Eigenvalues at or below `eps(T) · np · λ_max`, the rounding level of the matrix, are dropped, the
negative ones included, so the last dimension is the numerical rank.

`C`, `nocc`, `nvir` and `frozen` are those of `ri_mo_integrals`, with its errors. Throws an
`ArgumentError` naming both byte counts when the diagonalization, `4 np²` numbers, needs more than
`memory_limit_bytes`; the cost is `O(np³)`, so this is a reference for small molecules.
"""
function exact_mo_integrals(
        eri::PackedERI{T}, C::AbstractMatrix, nocc::Integer, nvir::Integer; frozen::FrozenCore = FrozenCore(0), memory_limit_bytes::Int,
    ) where {T}
    nao = eri.nao
    np = nao * (nao + 1) ÷ 2
    _check_bytes("the exact factorization", widemul(4 * sizeof(T), widemul(np, np)), memory_limit_bytes)
    Co, Cv = _split_orbitals(T, C, Int(nocc), Int(nvir), frozen)
    size(C, 1) == nao || throw(DimensionMismatch(@msg("correlation: C has $(size(C, 1)) rows, the integrals $(nao) functions")))
    M = Matrix{T}(undef, np, np)
    for kl in 1:np, ij in kl:np
        M[ij, kl] = eri.eri[ij * (ij - 1) ÷ 2 + kl]
    end
    λ, V = LAPACK.syevd!('V', 'L', M)
    cut = eps(T) * np * (isempty(λ) ? zero(T) : λ[end])
    first_kept = searchsortedlast(λ, cut) + 1
    naux = np - first_kept + 1
    no, nv = size(Co, 2), size(Cv, 2)
    ov, oo, vv = Array{T, 3}(undef, nv, no, naux), Array{T, 3}(undef, no, no, naux), Array{T, 3}(undef, nv, nv, naux)
    B, Yo, Yv = Matrix{T}(undef, nao, nao), Matrix{T}(undef, nao, no), Matrix{T}(undef, nao, nv)
    for P in 1:naux
        col = first_kept + P - 1
        s = sqrt(λ[col])
        ij = 0
        for μ in 1:nao, ν in 1:μ
            ij += 1
            B[μ, ν] = B[ν, μ] = s * V[ij, col]
        end
        mul!(Yo, B, Co)
        mul!(Yv, B, Cv)
        mul!(view(ov, :, :, P), transpose(Cv), Yo)
        mul!(view(oo, :, :, P), transpose(Co), Yo)
        mul!(view(vv, :, :, P), transpose(Cv), Yv)
    end
    return MOIntegrals{T, Array{T, 3}}(ov, oo, vv)
end

"""
    mo_integrals(scf::SCFResult, bs::BasisSet, aux::BasisSet; integrals::Symbol = :fitted, blocks = (:ov,), frozen = FrozenCore(0),
                 memory_limit_bytes = 8 GiB) -> MOIntegrals

The three-index integrals over the orbitals of `scf` that every method of this module takes: one [`MOIntegrals`](@ref) for a restricted result, the
tuple of both spins for an unrestricted one. `integrals = :fitted` is [`ri_mo_integrals`](@ref) in the auxiliary basis `aux`; `:exact` is
[`exact_mo_integrals`](@ref), which does not read `aux` and always fills the three blocks.

Throws an `ArgumentError` for another value of `integrals` and for a restricted open-shell result, and the errors of the two functions.
"""
function mo_integrals(
        scf::SCFResult{RestrictedReference, 1, T}, bs::BasisSet{T}, aux::BasisSet{T}; integrals::Symbol = :fitted, blocks::Tuple = (:ov,),
        frozen::FrozenCore = FrozenCore(0), memory_limit_bytes::Int = CORRELATION_MEMORY_LIMIT,
    ) where {T}
    return _mo_integrals(scf.mo_coefficients, (scf.n_alpha,), bs, aux, integrals, blocks, frozen, memory_limit_bytes)[1]
end
mo_integrals(
    scf::SCFResult{UnrestrictedReference, 2, T}, bs::BasisSet{T}, aux::BasisSet{T}; integrals::Symbol = :fitted, blocks::Tuple = (:ov,),
    frozen::FrozenCore = FrozenCore(0), memory_limit_bytes::Int = CORRELATION_MEMORY_LIMIT,
) where {T} = _mo_integrals(scf.mo_coefficients, (scf.n_alpha, scf.n_beta), bs, aux, integrals, blocks, frozen, memory_limit_bytes)
mo_integrals(::SCFResult{RestrictedOpenReference}, ::BasisSet, ::BasisSet; kwargs...) = _no_restricted_open("the MO integrals")

# Both branches return `MOIntegrals{T, Array{T, 3}}` per spin.
function _mo_integrals(
        C::NTuple{N, Matrix{T}}, no::NTuple{N, Int}, bs::BasisSet{T}, aux::BasisSet{T}, integrals::Symbol, blocks::Tuple, frozen::FrozenCore, memory_limit_bytes::Int,
    ) where {N, T}
    if integrals === :fitted
        ctx = RIContext(bs, aux; memory_limit_bytes, max_occupied = 0)
        return ntuple(s -> ri_mo_integrals(ctx, C[s], no[s], size(C[s], 2) - no[s]; blocks, frozen), Val(N))
    elseif integrals === :exact
        eri = PackedERI(MDEngine(bs); memory_limit_bytes)
        return ntuple(s -> exact_mo_integrals(eri, C[s], no[s], size(C[s], 2) - no[s]; frozen, memory_limit_bytes), Val(N))
    end
    throw(ArgumentError(@msg("correlation: integrals must be :fitted or :exact, got :$(integrals)")))
end
