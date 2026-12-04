"""
    DefaultGuess()

The default starting guess: [`GWHGuess`](@ref) for a restricted reference, [`CoreGuess`](@ref) with
the β column-0 scaling `beta_break` for an unrestricted one.
"""
struct DefaultGuess end

"""
    GWHGuess()

The generalized Wolfsberg–Helmholz guess for every spin channel: the orbitals of the matrix built
from the core Hamiltonian by [`gwh_guess!`](@ref).
"""
struct GWHGuess end

"""
    CoreGuess()

The core-Hamiltonian guess for every spin channel: the orbitals of the core Hamiltonian, from
[`core_guess!`](@ref).
"""
struct CoreGuess end

"""
    DensityGuess{N, T}(P::NTuple{N}, C::NTuple{N}, occ::NTuple{N})
    DensityGuess(P, C, occ)

A starting guess from given densities `P`, orbital coefficients `C` and occupations `occ`, one per
spin channel (`N` = 1 restricted, 2 unrestricted), as a checkpoint restart passes them. The arrays
are stored as `Matrix{T}` and `Vector{T}`; each `P` and `C` is `n × n` and each `occ` has length `n`,
for one `n`; arrays that already have those types are stored as given, not copied. The second form
takes `T` from the first density. An `N` other than 1 or 2, tuples whose lengths are not `N`, a `T`
that is not an `AbstractFloat`, and an array whose element type is not `T` or whose axes do not start
at 1 throw an `ArgumentError`; sizes that do not match throw a `DimensionMismatch`.
"""
struct DensityGuess{N, T}
    P::NTuple{N, Matrix{T}}
    C::NTuple{N, Matrix{T}}
    occ::NTuple{N, Vector{T}}
    function DensityGuess{N, T}(P, C, occ) where {N, T}
        N in (1, 2) || throw(ArgumentError(@msg("scf: DensityGuess holds 1 or 2 spin channels, got $(N)")))
        length(P) == length(C) == length(occ) == N || throw(
            ArgumentError(@msg("scf: DensityGuess{$(N)} needs $(N) of each of P, C and occ, got $(length(P)), $(length(C)) and $(length(occ))")),
        )
        T <: AbstractFloat || throw(ArgumentError(@msg("scf: DensityGuess needs a floating-point element type, got $(nameof(T))")))
        _check_guess_arrays(P, T, "P")
        _check_guess_arrays(C, T, "C")
        _check_guess_arrays(occ, T, "occ")
        g = new{N, T}(P, C, occ)
        n = size(g.P[1], 1)
        for s in 1:N
            size(g.P[s]) == (n, n) && size(g.C[s]) == (n, n) && length(g.occ[s]) == n ||
                throw(DimensionMismatch(@msg("scf: DensityGuess needs every P and C of size ($(n), $(n)) and every occ of length $(n)")))
        end
        return g
    end
end

function DensityGuess(P::NTuple{N, AbstractMatrix}, C::NTuple{N, AbstractMatrix}, occ::NTuple{N, AbstractVector}) where {N}
    N >= 1 || throw(ArgumentError(@msg("scf: DensityGuess holds 1 or 2 spin channels, got $(N)")))
    return DensityGuess{N, eltype(P[1])}(P, C, occ)
end

function _check_guess_arrays(t::Tuple, ::Type{T}, name::String) where {T}
    map(x -> _check_guess_array(x, T, name), t)
    return nothing
end

function _check_guess_array(x::AbstractArray, ::Type{T}, name::String) where {T}
    eltype(x) === T ||
        throw(ArgumentError(@msg("scf: DensityGuess $(name) must hold $(nameof(T)) arrays, got $(nameof(eltype(x)))")))
    all(a -> first(a) == 1, axes(x)) || throw(ArgumentError(@msg("scf: DensityGuess $(name) must have 1-based axes")))
    return nothing
end

# The factor of the generalized Wolfsberg–Helmholz off-diagonal elements.
const GWH_K = 1.75

# The generalized Wolfsberg–Helmholz matrix into `Hg`: `H[i, i]` on the diagonal and
# `1.75 S[i, j] (H[i, i] + H[j, j]) / 2` off it. Every array is indexed through its axes.
function _gwh_matrix!(Hg::AbstractMatrix{T}, H::AbstractMatrix{T}, S::AbstractMatrix{T}) where {T}
    n = size(H, 1)
    rg, cg = first(axes(Hg, 1)) - 1, first(axes(Hg, 2)) - 1
    rh, ch = first(axes(H, 1)) - 1, first(axes(H, 2)) - 1
    rs, cs = first(axes(S, 1)) - 1, first(axes(S, 2)) - 1
    k = T(GWH_K)
    for j in 1:n
        hj = H[rh + j, ch + j]
        for i in 1:n
            Hg[rg + i, cg + j] = i == j ? hj : k * S[rs + i, cs + j] * (H[rh + i, ch + i] + hj) / 2
        end
    end
    return Hg
end

"""
    gwh_guess!(C, ε, H, S, X, ws::EigenWorkspace{T}) -> C

The generalized Wolfsberg–Helmholz guess: the matrix with `H[i, i]` on the diagonal and
`1.75 S[i, j] (H[i, i] + H[j, j]) / 2` off it, built in `ws.B` from the core Hamiltonian `H` and the
overlap `S`, then solved by [`roothaan!`](@ref) with the orthogonalizer `X` into the orbitals `C` and
energies `ε`. Allocates nothing.

Throws a `DimensionMismatch` when `H` or `S` is not `ws.n × ws.n`, an `ArgumentError` when
`Base.mightalias` finds `H`, `S` or `X` sharing memory with `ws.B` (which holds the GWH matrix), and
the errors of `roothaan!`.
"""
function gwh_guess!(
        C::AbstractMatrix{T}, ε::AbstractVector{T}, H::AbstractMatrix{T}, S::AbstractMatrix{T},
        X::AbstractMatrix{T}, ws::EigenWorkspace{T},
    ) where {T}
    _check_square(H, ws.n, "gwh_guess!", "H")
    _check_square(S, ws.n, "gwh_guess!", "S")
    (Base.mightalias(H, ws.B) || Base.mightalias(S, ws.B) || Base.mightalias(X, ws.B)) &&
        throw(ArgumentError("scf: gwh_guess! needs H, S and X that do not share memory with ws.B"))
    _gwh_matrix!(ws.B, H, S)
    return roothaan!(C, ε, ws.B, X, ws)
end

"""
    core_guess!(C, ε, H, X, ws::EigenWorkspace{T}; beta_break = one(T)) -> C

The core-Hamiltonian guess: [`roothaan!`](@ref) on the core Hamiltonian `H` with the orthogonalizer
`X`, then column 1 of `C` multiplied by `beta_break` (the β channel of an unrestricted reference
with unequal α and β counts takes the options' `beta_break`; 1 leaves the orbitals as solved).
Allocates nothing.

Throws the errors of `roothaan!`.
"""
function core_guess!(
        C::AbstractMatrix{T}, ε::AbstractVector{T}, H::AbstractMatrix{T}, X::AbstractMatrix{T},
        ws::EigenWorkspace{T}; beta_break::Real = one(T),
    ) where {T}
    roothaan!(C, ε, H, X, ws)
    iszero(ws.n) && return C
    b = T(beta_break)
    c1 = first(axes(C, 2))
    for i in axes(C, 1)
        C[i, c1] *= b
    end
    return C
end
