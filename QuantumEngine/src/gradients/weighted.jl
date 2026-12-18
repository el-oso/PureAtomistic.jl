"""
    energy_weighted_density!(W::AbstractMatrix{T}, X::Matrix{T}, C::AbstractMatrix, ε::AbstractVector,
                             occ::AbstractVector, n::Integer) -> W

Overwrite `W` with the energy-weighted density `W = Σ_i n_i ε_i C_i C_iᵀ` of one set of orbitals
(the columns `C_i` of `C`, with energies `ε` and occupations `occ`) and return `W`. The occupied
columns (`n_i ≠ 0`) are copied through the axes of `C` into the scratch `X`, once scaled by
`n_i ε_i` and once as they are, and `W` is one `mul!` of the two blocks; so `view` and `OffsetArray`
inputs give results `==` to those of `Array` inputs. `X` needs `nao` rows and at least twice as
many columns as there are occupied orbitals (`nao × 2nmo` always suffices).

`n` is the electron count the occupations must sum to: `n_alpha` or `n_beta` of an unrestricted
result, `n_alpha + n_beta` of a restricted one. Fractional (smeared) occupations are weighted as
given.

Throws an `ArgumentError` when the sum of the `nmo` occupations is more than `2 γ_(nmo+1) n` away from
`n`, `γ_k = k eps(T) / (1 − k eps(T))` (the occupations of `SCF.occupations!` meet it), and a
`DimensionMismatch` unless `ε` and `occ` have the column axis of `C`, `W` is `nao × nao` with
1-based axes and `X` is large enough.
"""
function energy_weighted_density!(
        W::AbstractMatrix{T}, X::Matrix{T}, C::AbstractMatrix, ε::AbstractVector, occ::AbstractVector, n::Integer
    ) where {T <: AbstractFloat}
    Base.require_one_based_indexing(W)
    rows, cols = axes(C)
    nao = length(rows)
    (axes(ε, 1) == cols && axes(occ, 1) == cols) ||
        throw(DimensionMismatch(@msg("gradients: ε and occ must have the column axis of C, $(length(cols)) orbitals")))
    size(W) == (nao, nao) ||
        throw(DimensionMismatch(@msg("gradients: W must be $(nao) × $(nao), got $(size(W, 1)) × $(size(W, 2))")))
    s = zero(T)
    k = 0
    for i in cols
        s += T(occ[i])
        k += !iszero(occ[i])
    end
    # With m = nmo, SCF occupations miss n by the rounding of the sum that sets their step (γ_m n),
    # of the m step updates (eps n / 2) and of this sum (γ_m n): 2 γ_m n + eps n / 2 ≤ 2 γ_(m+1) n.
    m1 = length(cols) + 1
    abs(s - n) <= 2 * (m1 * eps(T) / (1 - m1 * eps(T))) * n ||
        throw(ArgumentError(@msg("gradients: the occupations sum to $(Float64(s)), not the electron count $(n)")))
    (size(X, 1) == nao && size(X, 2) >= 2k) ||
        throw(DimensionMismatch(@msg("gradients: X must be $(nao) × at least $(2k) for $(k) occupied orbitals, got $(size(X, 1)) × $(size(X, 2))")))
    j = 0
    for i in cols
        iszero(occ[i]) && continue
        j += 1
        w = T(occ[i]) * T(ε[i])
        for (r, μ) in enumerate(rows)
            c = T(C[μ, i])
            X[r, j] = w * c
            X[r, k + j] = c
        end
    end
    mul!(W, view(X, :, 1:k), transpose(view(X, :, (k + 1):(2k))))
    return W
end
