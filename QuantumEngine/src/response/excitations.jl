# The options and the results of an excited-state calculation.

"""
    TDOptions{T}(; nstates = 10, method = :tda, triplets = false, tol = max(1e-6, √eps(T)),
                 max_iter = 100, solver = :davidson)

The options of an excited-state calculation: the number of states `nstates`; the `method`, `:tda`
(the Tamm–Dancoff approximation; configuration interaction singles on a Hartree–Fock result), `:rpa`
(the full linear response) or `:spin_flip`; `triplets`, the triplet instead of the singlet states of a
restricted result; the residual norm `tol` at which a state is converged; the number `max_iter` of
iterations; and the `solver`, `:davidson`, `:dense` (the whole matrix) or `:auto` (`:dense` when the
space is not larger than the first subspace of the iteration).

Throws an `ArgumentError` for `nstates` or `max_iter` below 1, a `tol` that is not finite and positive,
and a `method` or `solver` of another name.
"""
struct TDOptions{T <: AbstractFloat}
    nstates::Int
    method::Symbol
    triplets::Bool
    tol::T
    max_iter::Int
    solver::Symbol
    function TDOptions{T}(;
            nstates::Integer = 10, method::Symbol = :tda, triplets::Bool = false, tol::Real = max(T(1.0e-6), sqrt(eps(T))),
            max_iter::Integer = 100, solver::Symbol = :davidson,
        ) where {T <: AbstractFloat}
        nstates >= 1 || throw(ArgumentError(@msg("response: nstates must be ≥ 1, got $(nstates)")))
        method in (:tda, :rpa, :spin_flip) ||
            throw(ArgumentError(@msg("response: method must be :tda, :rpa or :spin_flip, got :$(method)")))
        (isfinite(tol) && tol > 0) || throw(ArgumentError(@msg("response: tol must be finite and positive, got $(Float64(tol))")))
        max_iter >= 1 || throw(ArgumentError(@msg("response: max_iter must be ≥ 1, got $(max_iter)")))
        solver in (:davidson, :dense, :auto) ||
            throw(ArgumentError(@msg("response: solver must be :davidson, :dense or :auto, got :$(solver)")))
        return new{T}(nstates, method, triplets, tol, max_iter, solver)
    end
end
TDOptions(; kw...) = TDOptions{Float64}(; kw...)

"""
    Excitation{T, N}(energy, amplitudes_X, amplitudes_Y, oscillator_strength, rotatory_strength, transition_dipole, spin)

One excited state: its excitation `energy` (Ha); the excitation amplitudes `amplitudes_X`, one
`n_virtual × n_occupied` matrix per spin block, and the de-excitation amplitudes `amplitudes_Y` of the
full linear response, `nothing` in the Tamm–Dancoff approximation; the `oscillator_strength`; the
`rotatory_strength` in atomic units, in the length form with the origin at zero; the
`transition_dipole` `⟨0|r|n⟩` (bohr); and the `spin` of the state: `:singlet` or `:triplet` of a
restricted result (`N = 1`, the amplitudes normalized to `‖X‖² − ‖Y‖² = 1`), `:unrestricted` (`N = 2`, α and
β, the two blocks normalized together) or `:spin_flip` (`N = 2`, the first block from the α occupied to the β virtual
orbitals, the second empty). The orbitals are those of the self-consistent field result in their order, the occupied
and the virtual ones counted apart. Throws an `ArgumentError` for a `spin` that does not belong to `N` blocks.
"""
struct Excitation{T <: AbstractFloat, N}
    energy::T
    amplitudes_X::NTuple{N, Matrix{T}}
    amplitudes_Y::Union{Nothing, NTuple{N, Matrix{T}}}
    oscillator_strength::T
    rotatory_strength::T
    transition_dipole::SVector{3, T}
    spin::Symbol
    function Excitation{T, N}(energy, amplitudes_X, amplitudes_Y, oscillator_strength, rotatory_strength, transition_dipole, spin::Symbol) where {T <: AbstractFloat, N}
        (N == 1 ? spin in (:singlet, :triplet) : spin in (:unrestricted, :spin_flip)) ||
            throw(ArgumentError(@msg("response: a state of $(N) spin blocks cannot be :$(spin)")))
        return new{T, N}(energy, amplitudes_X, amplitudes_Y, oscillator_strength, rotatory_strength, transition_dipole, spin)
    end
end

# The occupied orbitals of channel `σ` of `scf` (occupation 2 restricted, 1 unrestricted), and the
# virtual ones, each in the order of the result.
function _occupied(scf::SCFResult{R, N, T}, σ::Int) where {R, N, T}
    g = N == 1 ? 2 : 1
    return scf.mo_coefficients[σ][:, findall(x -> x == g, scf.occupations[σ])]
end
_virtual(scf::SCFResult, σ::Int) = scf.mo_coefficients[σ][:, findall(iszero, scf.occupations[σ])]
