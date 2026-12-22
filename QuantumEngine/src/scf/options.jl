"""
    SCFOptions{T}(; max_iterations = 50, energy_tol = nothing, commutator_tol = nothing,
                  density_tol = nothing, converge_all = true, diis = :cdiis, diis_subspace = 6,
                  diis_start = (3, 2), damping = 0, level_shift = 0, auto_stabilize = true,
                  robust = false, diis_reset_threshold = 0.1, beta_break = 0.99, smearing = :none,
                  smearing_width = 0, nworkers = 1, memory_limit_bytes = 512_000_000, lenient = false,
                  rohf_canonicalization = (0.5, 0.5, 0.5), newton_below = 0)
    SCFOptions(; kw...)   # SCFOptions{Float64}

The options of a self-consistent field run in the floating-point type `T`, `Float64` or `Float32`
(the types with tolerance floors; any other `T` throws).

- `max_iterations`: the most iterations a run takes (≥ 1). DIIS near convergence acts in a cold start from the
  25th iteration on, so a smaller value leaves it out; the run then throws `SCFNotConverged` where a
  slowly converging one would have gone on.
- `energy_tol`, `commutator_tol`, `density_tol`: the convergence thresholds on `|ΔE|` (Ha), on
  `‖FPS − SPF‖` and on `max|ΔP|`, each positive. For `Float64` an omitted one takes its default:
  `energy_tol = 1e-6`, `commutator_tol = min(100 energy_tol, 1e-5)` and
  `density_tol = min(10 energy_tol, 1e-5)`, and `auto_tolerances` is `false`. For any other `T`
  either all three are given, and used as given, or none is: then `auto_tolerances` is `true`,
  the stored values are zero, and each threshold is defined as `FLOOR_MULTIPLE` times its floor
  (see [`energy_floor`](@ref)). `auto_tolerances = true` with `Float64` or with a nonzero stored
  value throws.
- `converge_all`: a run converges when all three criteria hold.
- `diis`: `:cdiis`, `:none`, `:ediis` or `:adiis`.
- `diis_subspace` (≥ 2): the most Fock matrices DIIS keeps; `diis_start`: the first iteration (0-based) at
  which DIIS extrapolates, for a restricted and an unrestricted reference (each ≥ 0); a restart from a
  `DensityGuess` near its solution counts from 3 (see [`scf_step!`](@ref)).
- `damping` in `[0, 1)`: the weight of the previous Fock matrix; `level_shift` (≥ 0, Ha): the
  shift of the virtual orbitals.
- `auto_stabilize`, `robust`: the stabilizer and the robust start.
- `diis_reset_threshold` (> 0): the stabilizer's trigger on a relative energy jump, applied as
  `min(diis_reset_threshold, 0.01)`, so values above 0.01, the default 0.1 among them, act as 0.01.
- `beta_break`: the β column-0 scaling of the core guess of an unrestricted reference; 1 disables it.
- `smearing`: `:none`, `:fermi_dirac` or `:gaussian`; `smearing_width` (Ha, finite, ≥ 0, and > 0
  when `smearing` is not `:none`): `k_B T` for Fermi–Dirac, σ for Gaussian.
- `nworkers` (≥ 1): the workers of every pool a run opens; `memory_limit_bytes` (≥ 0): the limit of
  each in-memory store.
- `lenient`: a nearly linearly dependent basis is a logged warning instead of an error.
- `rohf_canonicalization`: `(A_cc, A_oo, A_vv)`, three finite numbers, the weights of `F̃_α` in the
  closed, open and virtual diagonal blocks of the restricted open-shell effective Fock matrix (the
  weight of `F̃_β` is `1 − A`; see [`rohf_fock!`](@ref)). They set the orbital energies, not the
  converged energy; the default `(½, ½, ½)` is the Guest–Saunders choice.
- `newton_below` (finite, ≥ 0): `0` leaves the run to the Roothaan–DIIS iteration. A positive value
  switches an unrestricted or restricted open-shell Hartree–Fock run, from the first iteration whose
  commutator norm (`‖FPS − SPF‖`; for a restricted open-shell run the norm of `rohf_gradient!`) is
  below it on, to Newton–CG steps on the orbitals (see [`resume_scf`](@ref)); the switch stays on.

An invalid value throws an `ArgumentError` whose message starts with `scf:`.
"""
struct SCFOptions{T <: AbstractFloat}
    max_iterations::Int
    energy_tol::T
    commutator_tol::T
    density_tol::T
    auto_tolerances::Bool
    converge_all::Bool
    diis::Symbol
    diis_subspace::Int
    diis_start::NTuple{2, Int}
    damping::T
    level_shift::T
    auto_stabilize::Bool
    robust::Bool
    diis_reset_threshold::T
    beta_break::T
    smearing::Symbol
    smearing_width::T
    nworkers::Int
    memory_limit_bytes::Int
    lenient::Bool
    rohf_canonicalization::NTuple{3, T}
    newton_below::T
    function SCFOptions{T}(
            max_iterations, energy_tol, commutator_tol, density_tol, auto_tolerances, converge_all, diis,
            diis_subspace, diis_start, damping, level_shift, auto_stabilize, robust, diis_reset_threshold,
            beta_break, smearing, smearing_width, nworkers, memory_limit_bytes, lenient, rohf_canonicalization,
            newton_below,
        ) where {T <: AbstractFloat}
        o = new(
            max_iterations, energy_tol, commutator_tol, density_tol, auto_tolerances, converge_all, diis,
            diis_subspace, diis_start, damping, level_shift, auto_stabilize, robust, diis_reset_threshold,
            beta_break, smearing, smearing_width, nworkers, memory_limit_bytes, lenient, rohf_canonicalization,
            newton_below,
        )
        _validate(o)
        return o
    end
end

SCFOptions(; kw...) = SCFOptions{Float64}(; kw...)

function SCFOptions{T}(;
        max_iterations = 50, energy_tol = nothing, commutator_tol = nothing, density_tol = nothing,
        converge_all = true, diis = :cdiis, diis_subspace = 6, diis_start = (3, 2), damping = 0,
        level_shift = 0, auto_stabilize = true, robust = false, diis_reset_threshold = 0.1,
        beta_break = 0.99, smearing = :none, smearing_width = 0, nworkers = 1,
        memory_limit_bytes = 512_000_000, lenient = false, rohf_canonicalization = (0.5, 0.5, 0.5),
        newton_below = 0,
    ) where {T <: AbstractFloat}
    e, c, d, auto = _tolerances(T, energy_tol, commutator_tol, density_tol)
    return SCFOptions{T}(
        max_iterations, e, c, d, auto, converge_all, diis, diis_subspace, diis_start, damping,
        level_shift, auto_stabilize, robust, diis_reset_threshold, beta_break, smearing,
        smearing_width, nworkers, memory_limit_bytes, lenient, _canonicalization(T, rohf_canonicalization),
        T(newton_below),
    )
end

# The three thresholds and `auto_tolerances` from the given ones (`nothing` when omitted). The
# Float64 defaults `min(100 e, 1e-5)` and `min(10 e, 1e-5)` compare `e` with the cap divided by the
# factor: the product `10 * 1e-6` rounds to 9.999999999999999e-6, below the cap, so the default
# `e = 1e-6` would not give `density_tol = 1e-5`.
function _tolerances(::Type{T}, e, c, d) where {T <: AbstractFloat}
    if T === Float64
        ev = e === nothing ? 1.0e-6 : Float64(e)
        cv = c === nothing ? (ev >= 1.0e-7 ? 1.0e-5 : 100 * ev) : Float64(c)
        dv = d === nothing ? (ev >= 1.0e-6 ? 1.0e-5 : 10 * ev) : Float64(d)
        return (T(ev), T(cv), T(dv), false)
    end
    e === nothing && c === nothing && d === nothing && return (zero(T), zero(T), zero(T), true)
    (e === nothing || c === nothing || d === nothing) &&
        throw(ArgumentError(@msg("scf: give all three tolerances or none for $(nameof(T))")))
    return (T(e), T(c), T(d), false)
end

# The canonicalization weights in T; anything but a tuple of three throws.
function _canonicalization(::Type{T}, c) where {T}
    (c isa Tuple && length(c) == 3) ||
        throw(ArgumentError("scf: rohf_canonicalization must be a tuple of three numbers (A_cc, A_oo, A_vv)"))
    return (T(c[1]), T(c[2]), T(c[3]))
end

function _check_positive(x::AbstractFloat, name::String)
    x > 0 || throw(ArgumentError(@msg("scf: $(name) must be positive, got $(Float64(x))")))
    return nothing
end

function _validate(o::SCFOptions{T}) where {T}
    _has_floors(T) || throw(ArgumentError(@msg("scf: SCFOptions needs Float64 or Float32, which have tolerance floors, got $(nameof(T))")))
    o.max_iterations >= 1 || throw(ArgumentError(@msg("scf: max_iterations must be ≥ 1, got $(o.max_iterations)")))
    if o.auto_tolerances
        T === Float64 && throw(ArgumentError("scf: auto_tolerances is for types other than Float64"))
        iszero(o.energy_tol) && iszero(o.commutator_tol) && iszero(o.density_tol) ||
            throw(ArgumentError("scf: auto_tolerances stores zero tolerances"))
    else
        _check_positive(o.energy_tol, "energy_tol")
        _check_positive(o.commutator_tol, "commutator_tol")
        _check_positive(o.density_tol, "density_tol")
    end
    o.diis in (:cdiis, :none, :ediis, :adiis) ||
        throw(ArgumentError(@msg("scf: unknown diis method :$(o.diis) (expected :cdiis, :none, :ediis or :adiis)")))
    o.diis_subspace >= 2 || throw(ArgumentError(@msg("scf: diis_subspace must be ≥ 2, got $(o.diis_subspace)")))
    s1, s2 = o.diis_start
    (s1 >= 0 && s2 >= 0) || throw(ArgumentError(@msg("scf: diis_start entries must be ≥ 0, got ($(s1), $(s2))")))
    0 <= o.damping < 1 || throw(ArgumentError(@msg("scf: damping must be in [0, 1), got $(Float64(o.damping))")))
    o.level_shift >= 0 || throw(ArgumentError(@msg("scf: level_shift must be ≥ 0, got $(Float64(o.level_shift))")))
    _check_positive(o.diis_reset_threshold, "diis_reset_threshold")
    o.smearing in (:none, :fermi_dirac, :gaussian) ||
        throw(ArgumentError(@msg("scf: unknown smearing method :$(o.smearing) (expected :none, :fermi_dirac or :gaussian)")))
    o.smearing_width >= 0 ||
        throw(ArgumentError(@msg("scf: smearing_width must be ≥ 0, got $(Float64(o.smearing_width))")))
    isfinite(o.smearing_width) ||
        throw(ArgumentError(@msg("scf: smearing_width must be finite, got $(Float64(o.smearing_width))")))
    (o.smearing === :none || o.smearing_width > 0) ||
        throw(ArgumentError(@msg("scf: smearing_width must be positive when smearing = $(o.smearing)")))
    o.nworkers >= 1 || throw(ArgumentError(@msg("scf: nworkers must be ≥ 1, got $(o.nworkers)")))
    o.memory_limit_bytes >= 0 ||
        throw(ArgumentError(@msg("scf: memory_limit_bytes must be ≥ 0, got $(o.memory_limit_bytes)")))
    a, b, c = o.rohf_canonicalization
    (isfinite(a) && isfinite(b) && isfinite(c)) || throw(
        ArgumentError(@msg("scf: rohf_canonicalization must be finite, got ($(Float64(a)), $(Float64(b)), $(Float64(c)))"))
    )
    (isfinite(o.newton_below) && o.newton_below >= 0) ||
        throw(ArgumentError(@msg("scf: newton_below must be finite and ≥ 0, got $(Float64(o.newton_below))")))
    return nothing
end

"""
    FLOOR_MULTIPLE = 10

With `auto_tolerances`, each convergence threshold is defined as `FLOOR_MULTIPLE` times the floor
of its criterion.
"""
const FLOOR_MULTIPLE = 10

# The types with floor constants.
const _FloorType = Union{Float64, Float32}
_has_floors(::Type{T}) where {T} = T <: _FloorType

# The constants of the three floors in T. The commutator and density constants are multiplied by
# the basis size n. A method whose body is a literal compiles to no code and records no coverage
# count, so the methods read named constants. The Float64 energy and density constants lie above
# twice the iteration noise measured at convergence on water (docs/src/scf.md, "Iteration noise
# against the floors"); a smaller one lets a threshold below that noise pass the floor check.
const _ENERGY_FLOOR_C64 = 32
const _ENERGY_FLOOR_C32 = 8
const _COMMUTATOR_FLOOR_C = 4
const _DENSITY_FLOOR_C64 = 16
const _DENSITY_FLOOR_C32 = 4
energy_floor_c(::Type{Float64}) = _ENERGY_FLOOR_C64
energy_floor_c(::Type{Float32}) = _ENERGY_FLOOR_C32
commutator_floor_c(::Type{<:_FloorType}) = _COMMUTATOR_FLOOR_C
density_floor_c(::Type{Float64}) = _DENSITY_FLOOR_C64
density_floor_c(::Type{Float32}) = _DENSITY_FLOOR_C32

"""
    energy_floor(T, E) -> T

The smallest energy threshold a run in `T` resolves, `c(T) eps(T) |E|` with
`c(T) = energy_floor_c(T)`, from the energy `E`. `Float64` and `Float32` have floor constants.
"""
energy_floor(::Type{T}, E) where {T <: AbstractFloat} = T(energy_floor_c(T)) * eps(T) * abs(T(E))

"""
    commutator_floor(T, n, nF, nP, nS) -> T

The smallest commutator threshold a run in `T` resolves, `c(T) n eps(T) nF nP nS` with
`c(T) = commutator_floor_c(T)`, from the basis size `n` and the Frobenius norms `nF = ‖F‖_F`,
`nP = ‖P‖_F` and `nS = ‖S‖_F`.
"""
function commutator_floor(::Type{T}, n::Integer, nF, nP, nS) where {T <: AbstractFloat}
    return T(commutator_floor_c(T) * n) * eps(T) * T(nF) * T(nP) * T(nS)
end

"""
    density_floor(T, n, maxP) -> T

The smallest density threshold a run in `T` resolves, `c(T) n eps(T) |maxP|` with
`c(T) = density_floor_c(T)`, from the basis size `n` and the largest density entry `maxP`.
"""
density_floor(::Type{T}, n::Integer, maxP) where {T <: AbstractFloat} = T(density_floor_c(T) * n) * eps(T) * abs(T(maxP))

"""
    overlap_tol(T, n, λmax; tol = 1.0e-10) -> T

The eigenvalue threshold of the overlap matrix of a basis of size `n` whose largest eigenvalue is
`λmax`: `max(tol, n eps(T) λmax)`, the larger of the requested threshold and the backward error of a
symmetric eigensolve in `T`.
"""
overlap_tol(::Type{T}, n::Integer, λmax; tol::Real = 1.0e-10) where {T <: AbstractFloat} = max(T(tol), T(n) * eps(T) * T(λmax))

# `o` with another worker count and memory limit; every other field is kept.
function _with_resources(o::SCFOptions{T}, nworkers::Int, memory_limit_bytes::Int) where {T}
    (nworkers == o.nworkers && memory_limit_bytes == o.memory_limit_bytes) && return o
    vals = map(f -> f === :nworkers ? nworkers : f === :memory_limit_bytes ? memory_limit_bytes : getfield(o, f), fieldnames(SCFOptions{T}))
    return SCFOptions{T}(vals...)
end
