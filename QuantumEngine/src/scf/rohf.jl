"""
    RestrictedOpenReference()

A restricted open-shell reference: one set of orbitals `C` whose columns are `n_c = n_β` closed
(doubly occupied), `n_o = n_α − n_β` open (one α electron each) and the rest virtual, and two
densities `P_α = C_{c∪o} C_{c∪o}ᵀ` and `P_β = C_c C_cᵀ`. The energy is the unrestricted energy
expression of these two densities, so [`fock!`](@ref) with two channels and `(C, C)` gives its
`F_α` and `F_β`; [`rohf_fock!`](@ref) forms the effective Fock operator. [`nspin`](@ref) is 2.
"""
struct RestrictedOpenReference <: AbstractReference end

nspin(::RestrictedOpenReference) = 2

"""
    rohf_fock!(FR, R, Fα, Fβ, C, SC, nc::Int, no::Int, can::NTuple{3,T}, ws::EigenWorkspace{T}) -> FR

The restricted open-shell effective Fock operator of the orbitals `C` (`n_c = nc` closed, `n_o = no`
open, the rest virtual) from the Fock matrices `Fα` and `Fβ` of their two densities. With
`F̃_σ = Cᵀ F_σ C` and `F̃_c = ½(F̃_α + F̃_β)`, `R` (in the orthonormal basis of the orbitals) has the
blocks

| block | c | o | v |
|---|---|---|---|
| c | `A_cc F̃_α + B_cc F̃_β` | `F̃_β` | `F̃_c` |
| o | `F̃_β` | `A_oo F̃_α + B_oo F̃_β` | `F̃_α` |
| v | `F̃_c` | `F̃_α` | `A_vv F̃_α + B_vv F̃_β` |

with `can = (A_cc, A_oo, A_vv)` and `B = 1 − A`, and `FR = (SC) R (SC)ᵀ`, `SC = S C`, is the operator
in the AO basis whose Roothaan solve gives the next orbitals. The off-diagonal blocks are the
derivative of the energy along the rotation of two orbitals of different spaces, from
`dE = Σ_σ tr(F_σ dP_σ)`: a closed–open rotation moves only β density, an open–virtual rotation
only α density, a closed–virtual rotation both. With `C_k` rotated into `C_k − t C_l` and `C_l`
into `C_l + t C_k` (`k` in the earlier space), `dE/dt = −2 R[k, l]` for closed–open and
open–virtual pairs and `−4 R[k, l]` for closed–virtual pairs. They vanish at convergence, so the
converged energy does not depend on `can`, which sets the orbital energies of the diagonal blocks
(the canonicalization). The default of [`SCFOptions`](@ref), `A = B = ½` in all three blocks, is
that of M. F. Guest and V. R. Saunders, Mol. Phys. 28, 819 (1974); the method is C. C. J.
Roothaan's, Rev. Mod. Phys. 32, 179 (1960).

The inputs are copied through their axes into `ws.A`, `ws.B` and `ws.V` for the four matrix
products; `R` holds `F̃_α` while `F̃_β` is formed, and `R` and `FR` are written through their axes.
`R` and `FR` are not exactly symmetric (each product rounds on its own); the Roothaan solve reads
the lower triangle of `FR`. `ws.A`, `ws.B`, `ws.V` are overwritten. Allocates nothing.

Throws a `DimensionMismatch` when a matrix is not `ws.n × ws.n`, an `ArgumentError` when
`nc < 0`, `no < 0` or `nc + no > ws.n`, or when `Base.mightalias` finds `R` or `FR` sharing memory
with `ws.A`, `ws.B` or `ws.V`, or `R` sharing memory with `Fβ`, `C`, `SC` or `FR`, and a
`NumericalError` when an input matrix has a non-finite entry. Every check runs before any output is
written.
"""
function rohf_fock!(
        FR::AbstractMatrix{T}, R::AbstractMatrix{T}, Fα::AbstractMatrix{T}, Fβ::AbstractMatrix{T},
        C::AbstractMatrix{T}, SC::AbstractMatrix{T}, nc::Int, no::Int, can::NTuple{3, T}, ws::EigenWorkspace{T},
    ) where {T}
    n = ws.n
    f = "rohf_fock!"
    _check_square(FR, n, f, "FR")
    _check_square(R, n, f, "R")
    _check_square(Fα, n, f, "Fα")
    _check_square(Fβ, n, f, "Fβ")
    _check_square(C, n, f, "C")
    _check_square(SC, n, f, "SC")
    _check_spaces(nc, no, n, f)
    (_shares_ws(R, ws) || _shares_ws(FR, ws)) &&
        throw(ArgumentError("scf: rohf_fock! needs R and FR that share no memory with ws.A, ws.B, ws.V"))
    (Base.mightalias(R, Fβ) || Base.mightalias(R, C) || Base.mightalias(R, SC) || Base.mightalias(R, FR)) &&
        throw(ArgumentError("scf: rohf_fock! needs an R that shares no memory with Fβ, C, SC or FR"))
    (_all_finite(Fα) && _all_finite(Fβ) && _all_finite(C) && _all_finite(SC)) ||
        throw(NumericalError(@msg("rohf_fock! needs a finite Fα, Fβ, C and SC")))
    iszero(n) && return FR
    A, B, V = ws.A, ws.B, ws.V
    _copy_in!(V, C)
    _copy_in!(B, Fα)
    mul!(A, B, V)
    mul!(B, transpose(V), A)
    _copy_out!(R, B)
    _copy_in!(B, Fβ)
    mul!(A, B, V)
    mul!(B, transpose(V), A)
    _rohf_blocks!(R, B, nc, no, can)
    _copy_in!(V, SC)
    _copy_in!(B, R)
    mul!(A, V, B)
    mul!(B, A, transpose(V))
    _copy_out!(FR, B)
    return FR
end

"""
    rohf_gradient!(E, R, nc::Int, no::Int) -> E

The antisymmetrized off-diagonal blocks of the effective Fock matrix `R` of [`rohf_fock!`](@ref)
into `E`: with the spaces ordered closed, open, virtual, `E[k, l] = R[k, l]` and `E[l, k] = −R[k, l]`
for `k` in an earlier space than `l`, and zero in the diagonal blocks, so `E` is exactly
antisymmetric. It is the energy gradient with respect to the orbital rotations (up to the factors
of [`rohf_fock!`](@ref)) in the orthonormal basis of the orbitals, and zero at convergence. Both
matrices are indexed through their axes. Allocates nothing.

Throws a `DimensionMismatch` when `E` and `R` are not square of one size, an `ArgumentError` when
`nc < 0`, `no < 0` or `nc + no` exceeds that size, or when `Base.mightalias` finds `E` and `R`
sharing memory.
"""
function rohf_gradient!(E::AbstractMatrix{T}, R::AbstractMatrix{T}, nc::Int, no::Int) where {T}
    n = size(R, 1)
    _check_square(R, n, "rohf_gradient!", "R")
    _check_square(E, n, "rohf_gradient!", "E")
    _check_spaces(nc, no, n, "rohf_gradient!")
    Base.mightalias(E, R) && throw(ArgumentError("scf: rohf_gradient! needs E and R that share no memory"))
    e0, f0 = first(axes(E, 1)) - 1, first(axes(E, 2)) - 1
    r0, c0 = first(axes(R, 1)) - 1, first(axes(R, 2)) - 1
    for l in 1:n
        sl = _rohf_space(l, nc, no)
        for k in 1:n
            sk = _rohf_space(k, nc, no)
            E[e0 + k, f0 + l] = sk < sl ? R[r0 + k, c0 + l] : (sk > sl ? -R[r0 + l, c0 + k] : zero(T))
        end
    end
    return E
end

"""
    _rohf_diis_error!(E, e, Shalf, C, A, tmp) -> E

The orbital gradient `e` of [`rohf_gradient!`](@ref) in the orthonormal AO basis, `E = A e Aᵀ` with
`A = S^{1/2} C` (`Shalf = S^{1/2}`, so `Aᵀ A = Cᵀ S C = I` and `‖E‖_F = ‖e‖_F`). `e` is expressed in
the orbitals of its own iteration, whose signs and degenerate mixtures an eigensolver chooses
freely; `E` does not depend on that choice, so errors of different iterations share one basis and
their inner products are those DIIS needs. `A` and `tmp` are scratch; all six matrices are
`n × n` and none shares memory with another. Allocates nothing.
"""
function _rohf_diis_error!(
        E::Matrix{T}, e::Matrix{T}, Shalf::Matrix{T}, C::Matrix{T}, A::Matrix{T}, tmp::Matrix{T},
    ) where {T}
    mul!(A, Shalf, C)
    mul!(tmp, A, e)
    mul!(E, tmp, transpose(A))
    return E
end

"""
    energy_weighted_density!(W, C::NTuple{N}, F::NTuple{N}, occ::NTuple{N}, ws::EigenWorkspace{T}) -> W

The energy-weighted density `W = Σ_σ C_σ sym(diag(occ_σ) C_σᵀ F_σ C_σ) C_σᵀ`, `sym(M) = ½(M + Mᵀ)`,
for `N = 1` (a restricted result: `C`, `F` and the occupations 2 or 0 of one channel) or `N = 2`
(α and β: an unrestricted result, or a restricted open-shell one with `C = (C, C)`, where it is
`C sym(Σ_σ diag(occ_σ) Cᵀ F_σ C) Cᵀ`). It is the Lagrangian of `dE = Σ_σ tr(F_σ dP_σ)` under the
orthonormality of the orbitals, the term of the energy gradient that multiplies the overlap
derivative. Where `Cᵀ F_σ C = diag(ε_σ)`, as for the orbitals of a Roothaan solve of `F_σ`, it is
`Σ_σ Σ_i occ_σ[i] ε_σ[i] C_σ[:, i] C_σ[:, i]ᵀ`; for a restricted open-shell result `Cᵀ F_σ C` is
not diagonal and the full form is needed.

The inputs are copied through their axes into `ws.A`, `ws.B` and `ws.V` for the four matrix
products of each channel; each channel's lower triangle is added into `W` and mirrored, so `W` is
exactly symmetric, and `W` is written through its axes. `ws.A`, `ws.B`, `ws.V` are overwritten.
Allocates nothing.

Throws an `ArgumentError` for other than one or two channels, or when `Base.mightalias` finds `W`
sharing memory with `ws.A`, `ws.B`, `ws.V` or an input; a `DimensionMismatch` when `W`, a `C[σ]` or
an `F[σ]` is not `ws.n × ws.n` or an `occ[σ]` does not have length `ws.n`; and a `NumericalError`
when an input has a non-finite entry. Every check runs before `W` is written.
"""
function energy_weighted_density!(
        W::AbstractMatrix{T}, C::NTuple{N, AbstractMatrix{T}}, F::NTuple{N, AbstractMatrix{T}},
        occ::NTuple{N, AbstractVector{T}}, ws::EigenWorkspace{T},
    ) where {N, T}
    1 <= N <= 2 || throw(ArgumentError(@msg("scf: energy_weighted_density! takes one or two channels, got $(N)")))
    n = ws.n
    f = "energy_weighted_density!"
    _check_square(W, n, f, "W")
    _shares_ws(W, ws) &&
        throw(ArgumentError("scf: energy_weighted_density! needs a W that shares no memory with ws.A, ws.B, ws.V"))
    finite = true
    for σ in 1:N
        _check_square(C[σ], n, f, σ == 1 ? "C[1]" : "C[2]")
        _check_square(F[σ], n, f, σ == 1 ? "F[1]" : "F[2]")
        length(occ[σ]) == n ||
            throw(DimensionMismatch(@msg("scf: energy_weighted_density! needs occ[$(σ)] of length $(n), got $(length(occ[σ]))")))
        (Base.mightalias(W, C[σ]) || Base.mightalias(W, F[σ]) || Base.mightalias(W, occ[σ])) &&
            throw(ArgumentError("scf: energy_weighted_density! needs a W that shares no memory with C, F or occ"))
        finite &= _all_finite(C[σ]) & _all_finite(F[σ]) & all(isfinite, occ[σ])
    end
    finite || throw(NumericalError(@msg("energy_weighted_density! needs a finite C, F and occ")))
    iszero(n) && return W
    A, B, V = ws.A, ws.B, ws.V
    r0, c0 = first(axes(W, 1)) - 1, first(axes(W, 2)) - 1
    for σ in 1:N
        _copy_in!(V, C[σ])
        _copy_in!(B, F[σ])
        mul!(A, B, V)
        mul!(B, transpose(V), A)
        o, o0 = occ[σ], firstindex(occ[σ]) - 1
        for j in 1:n, i in 1:n
            A[i, j] = (o[o0 + i] * B[i, j] + o[o0 + j] * B[j, i]) / 2
        end
        mul!(B, V, A)
        mul!(A, B, transpose(V))
        for j in 1:n, i in j:n
            w = σ == 1 ? A[i, j] : W[r0 + i, c0 + j] + A[i, j]
            W[r0 + i, c0 + j] = w
            W[r0 + j, c0 + i] = w
        end
    end
    return W
end

function _check_spaces(nc::Int, no::Int, n::Int, f::String)
    (nc >= 0 && no >= 0 && nc + no <= n) ||
        throw(ArgumentError(@msg("scf: $(f) needs nc ≥ 0, no ≥ 0 and nc + no ≤ $(n), got nc = $(nc), no = $(no)")))
    return nothing
end

# The space of orbital k: 1 closed, 2 open, 3 virtual.
_rohf_space(k::Int, nc::Int, no::Int) = k <= nc ? 1 : (k <= nc + no ? 2 : 3)

# `R` (holding F̃_α) overwritten by the effective Fock matrix, block by block, with `Fb` = F̃_β.
function _rohf_blocks!(R::AbstractMatrix{T}, Fb::Matrix{T}, nc::Int, no::Int, can::NTuple{3, T}) where {T}
    r0, c0 = first(axes(R, 1)) - 1, first(axes(R, 2)) - 1
    for j in axes(Fb, 2)
        sj = _rohf_space(j, nc, no)
        for i in axes(Fb, 1)
            si = _rohf_space(i, nc, no)
            R[r0 + i, c0 + j] = _rohf_entry(R[r0 + i, c0 + j], Fb[i, j], si, sj, can)
        end
    end
    return nothing
end

# The entry of the block (si, sj) from F̃_α = a and F̃_β = b.
@inline function _rohf_entry(a::T, b::T, si::Int, sj::Int, can::NTuple{3, T}) where {T}
    if si == sj
        A = can[si]
        return A * a + (1 - A) * b
    end
    lo, hi = minmax(si, sj)
    # Closed–open: only β density moves; open–virtual: only α; closed–virtual: both.
    lo == 1 && hi == 2 && return b
    lo == 2 && return a
    return (a + b) / 2
end

# The densities of a restricted open-shell result are those of an unrestricted one.
total_density(r::SCFResult{RestrictedOpenReference}) = r.density[1] + r.density[2]
alpha_density(r::SCFResult{RestrictedOpenReference}) = copy(r.density[1])
beta_density(r::SCFResult{RestrictedOpenReference}) = copy(r.density[2])
