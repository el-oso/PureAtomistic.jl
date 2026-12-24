"""
    DefaultGuess()

The default starting guess. A restricted run starts from the superposition of atomic densities, `SADGuess()`, where it is
defined for the molecule: no element above Kr, and on every atom the functions that its ground-state configuration
occupies. Any other run starts from [`GWHGuess`](@ref). From the GWH guess the SCF of a large closed-shell molecule can
diverge (`docs/src/scf.md`, "The default guess"); from the core guess aufbau can put an open-shell molecule in a
symmetry-constrained saddle point of the UHF energy ("Unrestricted runs").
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

# The starting guess of a state as one concrete type: the kind selects the arm of `_start_state!`
# (state.jl), and the kind's own data is held by the vectors, empty for the kinds that have none.
# Each guess type a state took as its own type would make every function that holds the state's
# construction compile once more.
@enum GuessKind::Int8 DEFAULT_GUESS GWH_GUESS CORE_GUESS SAD_GUESS DENSITY_GUESS SPHERICAL_GUESS

"""
    StartGuess{N, T}

The starting guess of a run with `N` spin channels in `T`, as a value: its `kind` and, for
`SAD_GUESS`, the per-atom `charges` and `spins` of a [`SADGuess`](@ref), for `DENSITY_GUESS` its
[`DensityGuess`](@ref) as the only element of `density`. `SPHERICAL_GUESS` is the occupation rule of
an atomic run of a `SADGuess`, held by the state itself. The guess keyword of [`SCFState`](@ref)
takes any of the guess types or a `StartGuess`.
"""
struct StartGuess{N, T}
    kind::GuessKind
    charges::Vector{Int}
    spins::Vector{Int}
    density::Vector{DensityGuess{N, T}}
end
StartGuess{N, T}(kind::GuessKind) where {N, T} = StartGuess{N, T}(kind, Int[], Int[], DensityGuess{N, T}[])

_start_guess(::DefaultGuess, ref::AbstractReference, ::Type{T}) where {T} = StartGuess{nspin(ref), T}(DEFAULT_GUESS)
_start_guess(::GWHGuess, ref::AbstractReference, ::Type{T}) where {T} = StartGuess{nspin(ref), T}(GWH_GUESS)
_start_guess(::CoreGuess, ref::AbstractReference, ::Type{T}) where {T} = StartGuess{nspin(ref), T}(CORE_GUESS)
_start_guess(g::DensityGuess{M, T}, ::AbstractReference, ::Type{T}) where {M, T} =
    StartGuess{M, T}(DENSITY_GUESS, Int[], Int[], [g])
function _start_guess(g::DensityGuess{M}, ::AbstractReference, ::Type{T}) where {M, T}
    d = DensityGuess{M, T}(map(x -> Matrix{T}(x), g.P), map(x -> Matrix{T}(x), g.C), map(x -> Vector{T}(x), g.occ))
    return StartGuess{M, T}(DENSITY_GUESS, Int[], Int[], [d])
end
_start_guess(g::StartGuess{N, T}, ::AbstractReference, ::Type{T}) where {N, T} = g
_start_guess(::StartGuess{N, S}, ::AbstractReference, ::Type{T}) where {N, S, T} =
    throw(ArgumentError(@msg("scf: a StartGuess of element type $(string(S)) for a run in $(string(T))")))

# The checks of a `StartGuess`: a `DENSITY_GUESS` holds exactly one density, checked as a
# `DensityGuess`; the `SPHERICAL_GUESS` occupation rule belongs to the atomic runs of a `SADGuess`
# and is never a guess a caller gives.
function _check_guess(g::StartGuess, ref::AbstractReference, n::Int)
    if g.kind === DENSITY_GUESS
        length(g.density) == 1 ||
            throw(ArgumentError(@msg("scf: a StartGuess of kind DENSITY_GUESS needs one DensityGuess in density, got $(length(g.density))")))
        return _check_guess(g.density[1], ref, n)
    end
    g.kind === SPHERICAL_GUESS &&
        throw(ArgumentError(@msg("scf: a StartGuess of kind SPHERICAL_GUESS is the occupation rule of the atomic runs of a SADGuess, not a guess to give")))
    _check_guess_spins(g, ref)
    return nothing
end
_check_guess_spins(::StartGuess{N}, ref::AbstractReference) where {N} =
    N == nspin(ref) ||
    throw(ArgumentError(@msg("scf: a StartGuess of $(N) spin channels for a reference of $(nspin(ref))")))
_check_guess_atoms(g::StartGuess, ref::AbstractReference, mol::Molecule) =
    g.kind === SAD_GUESS ? _check_guess_atoms(SADGuess(g.charges, g.spins), ref, mol) : nothing
