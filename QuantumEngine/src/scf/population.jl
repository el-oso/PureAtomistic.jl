# Spin properties of a converged run.

"""
    spin_contamination(r::SCFResult{UnrestrictedReference}, S) -> T

The spin contamination `⟨S²⟩ − S(S+1)` of the unrestricted result `r`, `S` its overlap matrix and
`S(S+1)` that of the spin `(n_α − n_β)/2`. With `⟨S²⟩ = S(S+1) + n_β − Σ_ij |(C_αᵀ S C_β)_ij|²`, the
sum over the occupied α orbitals `i` and the occupied β orbitals `j` (the columns of occupation 1),
it is `n_β − Σ_ij |(C_αᵀ S C_β)_ij|²`: zero when every occupied β orbital lies in the space of the
occupied α orbitals, and positive otherwise. `S` is read through its axes and converted to `T`.

Throws a `DimensionMismatch` when `S` is not `nao × nao`, an `ArgumentError` when the occupations
are not 0 or 1 with `n_α` ones (α) and `n_β` ones (β), and a `NumericalError` when `S` has an entry
that is not finite in `T`.
"""
function spin_contamination(r::SCFResult{UnrestrictedReference, 2, T}, S::AbstractMatrix) where {T}
    Cα, Cβ = r.mo_coefficients
    oα, oβ = r.occupations
    n = size(Cα, 1)
    size(S) == (n, n) ||
        throw(DimensionMismatch(@msg("scf: spin_contamination needs S of size $(n) × $(n), got $(size(S, 1)) × $(size(S, 2))")))
    (_unit_occupations(oα, r.n_alpha) && _unit_occupations(oβ, r.n_beta)) || throw(
        ArgumentError(@msg("scf: spin_contamination needs occupations of 0 or 1 with $(r.n_alpha) α and $(r.n_beta) β electrons"))
    )
    Sm = Matrix{T}(undef, n, n)
    finite = true
    for (k, x) in zip(eachindex(Sm), S)
        y = T(x)
        finite &= isfinite(y)
        Sm[k] = y
    end
    finite || throw(NumericalError("spin_contamination needs a finite S"))
    O = transpose(Cα[:, findall(isone, oα)]) * (Sm * Cβ[:, findall(isone, oβ)])
    s = zero(T)
    for x in O
        s += x * x
    end
    return T(r.n_beta) - s
end

# Whether every occupation is 0 or 1, with `n` of them 1.
_unit_occupations(occ::Vector{T}, n::Int) where {T} = all(x -> iszero(x) || isone(x), occ) && count(isone, occ) == n
