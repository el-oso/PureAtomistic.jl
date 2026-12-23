# The options and the results of an excited-state calculation.

"""
    TDOptions{T}(; nstates = 10, method = :tda, triplets = false, tol = max(1e-6, √eps(T)),
                 max_iter = 100, solver = :davidson, spin_flip_exchange = nothing)

The options of an excited-state calculation: the number of states `nstates`; the `method`, `:tda`
(the Tamm–Dancoff approximation; configuration interaction singles on a Hartree–Fock result), `:rpa`
(the full linear response) or `:spin_flip`; `triplets`, the triplet instead of the singlet states of a
restricted result; the residual norm `tol` at which a state is converged; the number `max_iter` of
iterations; and the `solver`, `:davidson`, `:dense` (the whole matrix) or `:auto` (`:dense` when the
space is not larger than the first subspace of the iteration); and `spin_flip_exchange`, the fraction of exact exchange of the spin-flip
matrix (`nothing`: that of the functional).

Throws an `ArgumentError` for `nstates` or `max_iter` below 1, a `tol` that is not finite and positive,
a `method` or `solver` of another name, and a `spin_flip_exchange` that is not finite.
"""
struct TDOptions{T <: AbstractFloat}
    nstates::Int
    method::Symbol
    triplets::Bool
    tol::T
    max_iter::Int
    solver::Symbol
    spin_flip_exchange::Union{Nothing, T}
    function TDOptions{T}(;
            nstates::Integer = 10, method::Symbol = :tda, triplets::Bool = false, tol::Real = max(T(1.0e-6), sqrt(eps(T))),
            max_iter::Integer = 100, solver::Symbol = :davidson, spin_flip_exchange::Union{Nothing, Real} = nothing,
        ) where {T <: AbstractFloat}
        nstates >= 1 || throw(ArgumentError(@msg("response: nstates must be ≥ 1, got $(nstates)")))
        method in (:tda, :rpa, :spin_flip) ||
            throw(ArgumentError(@msg("response: method must be :tda, :rpa or :spin_flip, got :$(method)")))
        (isfinite(tol) && tol > 0) || throw(ArgumentError(@msg("response: tol must be finite and positive, got $(Float64(tol))")))
        max_iter >= 1 || throw(ArgumentError(@msg("response: max_iter must be ≥ 1, got $(max_iter)")))
        solver in (:davidson, :dense, :auto) ||
            throw(ArgumentError(@msg("response: solver must be :davidson, :dense or :auto, got :$(solver)")))
        isnothing(spin_flip_exchange) || isfinite(spin_flip_exchange) ||
            throw(ArgumentError("response: spin_flip_exchange must be finite"))
        return new{T}(nstates, method, triplets, tol, max_iter, solver, spin_flip_exchange)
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

"""
    tddft(scf::SCFResult{R, N, T}, builder, mol, bs::BasisSet{T}; options = TDOptions{T}(), nworkers = 1,
          memory_limit_bytes = 2^31, logger = Logger(devnull, devnull; verbosity = Silent)) -> Vector{Excitation{T, N}}

The lowest excited states of the converged restricted or unrestricted Hartree–Fock or Kohn–Sham result `scf` of `mol` in the
basis `bs`, ascending in energy, with the Fock builder `builder` of its run (close a threaded one first, see [`ResponseOperator`](@ref)).

In the Tamm–Dancoff approximation (`options.method = :tda`) the excitation energies are the eigenvalues `ω` of
`A_ia,jb = δ_ij δ_ab (ε_a − ε_i) + 2(ia|jb) − c_x (ij|ab) + 2(ia|f_xc|jb)` (a singlet of a restricted result; `c_x` the
exact-exchange fraction, `f_xc` the full kernel of the functional), without the `2(ia|jb)` and with the kernel of a spin density for
a triplet, and of the matrix over both spins for an unrestricted result. With `c_x = 1` and no functional this is
configuration interaction singles. `solver = :davidson` applies the matrix to trial
vectors ([`davidson`](@ref QuantumEngine.SCF.davidson), at most `max_iter` products per state); `:dense` builds and diagonalizes it, and is
refused above `memory_limit_bytes`.

The full linear response (`options.method = :rpa`) adds the de-excitation amplitudes `Y`: `(A − B)(A + B)(X + Y) = ω² (X + Y)` with
`B_ia,jb = 2(ia|jb) − c_x (ib|ja) + 2(ia|f_xc|jb)`, solved in one real subspace for `X + Y` and `X − Y`, normalized to
`‖X‖² − ‖Y‖² = 1`. The electric moment then takes `X + Y` and the magnetic one `X − Y`. It needs a stable result: a matrix `A + B` or
`A − B` with an eigenvalue that is not positive throws a `NumericalError` that names the instability.

Spin flip (`options.method = :spin_flip`) takes an unrestricted result of more α than β electrons to the states of one α electron
moved to a β orbital: `A_ia,jb = δ_ij δ_ab (ε_a^β − ε_i^α) − c_x (ij|ab)`, `c_x` the functional's fraction or
`options.spin_flip_exchange`. Its energies are relative to the reference and can be negative or zero, its strengths are zero, and
[`spin_square`](@ref) gives `⟨S²⟩`.

Each state has the transition dipole `μ_n = √2 Σ_ia X_ia ⟨i|r|a⟩` (the plain sum over both spins for an unrestricted
result), the oscillator strength `f = ⅔ ω |μ_n|²` and the rotatory strength in the length form
`R = (1/2c) μ_n · (√2 Σ_ia X_ia ⟨i|r × ∇|a⟩)` in atomic units, `Im(⟨0|μ̂|n⟩ · ⟨n|m̂|0⟩)` with `μ̂ = −r` and `m̂ = (i/2c) r × ∇`; the origin is zero, and for
approximate wave functions `R` depends on it. For a triplet `μ_n`, `f` and `R` are zero.

When the space holds fewer states than `options.nstates`, all of them are returned and `logger` warns. One root more than asked for is
converged, which shows whether the states end inside a degenerate set; `logger` warns when
the states end inside a degenerate set: the next energy lies within ten times the error of the last one.

Throws a `NumericalError` when a state is not converged or, for `:rpa`, the result is unstable, an `ArgumentError` for `triplets` with an unrestricted
result and for a dense matrix above the memory limit, an `ArgumentError` for `:spin_flip` on another reference than a high-spin one or with a functional without exact
exchange and no `spin_flip_exchange`, and the errors of
[`ResponseOperator`](@ref).
"""
function tddft(
        scf::SCFResult{R, N, T}, builder::AbstractFockBuilder{T}, mol::Molecule, bs::BasisSet{T}; options::TDOptions{T} = TDOptions{T}(),
        nworkers::Int = 1, memory_limit_bytes::Int = 2^31, logger::Logger = Logger(devnull, devnull; verbosity = Silent),
    ) where {R, N, T}
    options.method === :spin_flip && return _spin_flip(scf, builder, options, nworkers, memory_limit_bytes, logger)::Vector{Excitation{T, N}}
    options.triplets && N == 2 &&
        throw(ArgumentError("response: triplets are the states of a restricted result; an unrestricted one gives its states of both spins together"))
    m = _space_dimension(scf)
    n, nroots, dense = _state_counts(options, m, logger)
    iszero(m) && return Excitation{T, N}[]
    rpa = options.method === :rpa
    dense && _check_dense(T, m, rpa ? 6 : 3, memory_limit_bytes)
    op = ResponseOperator(scf, builder, mol, bs; triplet = options.triplets, nmax = min(m, rpa ? max(2nroots, nroots + 6) : nroots + 6), nworkers, memory_limit_bytes)
    # Each state as `X + Y` and `X − Y`; both are `X` in the Tamm–Dancoff approximation.
    ω, S, D = try
        rpa ? _response_states(op, nroots, dense, options) : _lowest_states(op, nroots, dense, options)
    finally
        close(op)
    end
    _warn_degenerate(ω, n, options, logger)
    spin = N == 2 ? :unrestricted : options.triplets ? :triplet : :singlet
    moments = _transition_moments(scf, bs)
    return [_state(op.rws, ω[k], view(S, :, k), view(D, :, k), rpa, moments, spin) for k in 1:n]
end

# The number of states in a space of dimension `m`, the number of roots to solve for and whether the solver is
# the dense one. One root more than the states shows a degenerate set cut at the end; `:auto` takes the
# dense solver when the seeds of the iteration would span the space.
function _state_counts(o::TDOptions, m::Int, logger::Logger)
    n = min(o.nstates, m)
    n < o.nstates && log_warning(logger, @msg("response: $(o.nstates) states were asked for, the space holds $(m)"))
    nroots = min(n + 1, m)
    return n, nroots, o.solver === :dense || (o.solver === :auto && m <= nroots + 6)
end

# Warns when root `n + 1` lies within ten times the error of root `n`.
function _warn_degenerate(ω::Vector{T}, n::Int, o::TDOptions{T}, logger::Logger) where {T}
    length(ω) > n || return nothing
    error = max(o.tol^2 / max(abs(ω[n]), o.tol), 32 * eps(T) * abs(ω[n]))
    ω[n + 1] - ω[n] <= 10 * error &&
        log_warning(logger, @msg("response: state $(n) belongs to a degenerate set that goes on beyond the $(n) states asked for"))
    return nothing
end

function _state(rws::ResponseWorkspace, ω::T, s::AbstractVector{T}, d::AbstractVector{T}, rpa::Bool, moments, spin::Symbol) where {T}
    rpa || return _excitation(ω, _amplitudes(rws, s), nothing, moments, spin)
    return _excitation(ω, _amplitudes(rws, (s .+ d) ./ 2), _amplitudes(rws, (s .- d) ./ 2), moments, spin)
end

# The `n` lowest states of the full linear response.
_response_states(op::ResponseOperator, n::Int, dense::Bool, o::TDOptions) =
    dense ? _dense_paired(op, n) : _paired_davidson(op, n, o.tol, 2 * (n + 6) + 2n * o.max_iter)

# The number of occupied–virtual pairs of the result.
_space_dimension(scf::SCFResult) = sum(occ -> count(iszero, occ) * (length(occ) - count(iszero, occ)), scf.occupations)

# The `n` lowest eigenpairs of the Tamm–Dancoff matrix.
function _lowest_states(op, n::Int, dense::Bool, o::TDOptions{T}) where {T}
    m = length(op.diagonal)
    if dense
        A = products!(zeros(T, m, m), op, Matrix{T}(I, m, m))
        E = eigen(Symmetric((A .+ transpose(A)) ./ 2), 1:n)
        return E.values, E.vectors, E.vectors
    end
    ω, X, _, _ = davidson(op, op.diagonal, n; tol = o.tol, max_products = 2 * (n + 6) + n * o.max_iter)
    return ω, X, X
end

function _check_dense(::Type{T}, m::Int, matrices::Int, memory_limit_bytes::Int) where {T}
    need = Int128(matrices) * m * m * sizeof(T)
    need <= memory_limit_bytes ||
        throw(ArgumentError(@msg("response: the dense solver needs $(string(need)) bytes for a space of dimension $(m), above memory_limit_bytes = $(memory_limit_bytes); use solver = :davidson")))
    return nothing
end

# The vector `x` as one `n_v × n_o` matrix per spin.
function _amplitudes(rws::ResponseWorkspace{T, N}, x::AbstractVector{T}) where {T, N}
    n = map(length, rws.v.Δε)
    return ntuple(σ -> reshape(x[(σ == 1 ? 1 : n[1] + 1):(σ == 1 ? n[1] : n[1] + n[σ])], size(rws.v.Δε[σ])), Val(N))
end

# The virtual–occupied blocks of the dipole `⟨a|r|i⟩` and of `⟨i|r × ∇|a⟩` (row `a`, column `i`), origin zero.
struct _TransitionMoments{T <: AbstractFloat, N}
    r::NTuple{N, NTuple{3, Matrix{T}}}
    l::NTuple{N, NTuple{3, Matrix{T}}}
end
function _transition_moments(scf::SCFResult{R, N, T}, bs::BasisSet{T}) where {R, N, T}
    D, L = dipole(bs), angular_momentum(bs; origin = zero(SVector{3, T}))
    Co, Cv = ntuple(σ -> _occupied(scf, σ), Val(N)), ntuple(σ -> _virtual(scf, σ), Val(N))
    r = ntuple(σ -> map(d -> transpose(Cv[σ]) * d * Co[σ], D), Val(N))
    l = ntuple(σ -> map(d -> transpose(Cv[σ]) * transpose(d) * Co[σ], L), Val(N))
    return _TransitionMoments{T, N}(r, l)
end

# The speed of light in atomic units, `c ħ / (E_h a₀)`.
const C_AU = SPEED_OF_LIGHT * PLANCK_H / (2π) / (HARTREE_TO_JOULE * BOHR_TO_METER)

"""
    ROTATORY_CGS

The rotatory strength of one atomic unit, `(e a₀)²`, in 10⁻⁴⁰ erg esu cm Gauss⁻¹: `10⁴` times the square of the atomic
unit of dipole moment in debye.
"""
const ROTATORY_CGS = 1.0e4 * AU_TO_DEBYE^2

# The state of energy `ω`. The electric moment takes `X + Y` and the magnetic one `X − Y`.
function _excitation(ω::T, X::NTuple{N, Matrix{T}}, Y::Union{Nothing, NTuple{N, Matrix{T}}}, m::_TransitionMoments{T, N}, spin::Symbol) where {T, N}
    μ = l = zero(SVector{3, T})
    if spin !== :triplet
        g = N == 1 ? sqrt(T(2)) : one(T)
        for σ in 1:N
            P = isnothing(Y) ? X[σ] : X[σ] .+ Y[σ]
            Q = isnothing(Y) ? X[σ] : X[σ] .- Y[σ]
            μ += g * SVector{3, T}(dot(P, m.r[σ][1]), dot(P, m.r[σ][2]), dot(P, m.r[σ][3]))
            l += g * SVector{3, T}(dot(Q, m.l[σ][1]), dot(Q, m.l[σ][2]), dot(Q, m.l[σ][3]))
        end
    end
    return Excitation{T, N}(ω, X, Y, 2 * ω * dot(μ, μ) / 3, dot(μ, l) / (2 * T(C_AU)), μ, spin)
end
