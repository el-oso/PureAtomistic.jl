"""
    OptimizationOptions{T}(; max_steps = 100, grad_tol = 4.5e-4, rms_grad_tol = 3e-4,
                           energy_tol = 1e-6, step_tol = 1.8e-3, require_all = true)

The stopping rule of a minimization: at most `max_steps` steps, and the tolerances of
[`converged`](@ref) on the largest gradient component (`grad_tol`) and its root mean square
(`rms_grad_tol`), the energy change (`energy_tol`) and the largest coordinate change (`step_tol`).
With `require_all = true` every criterion must hold; with `false` the oracle's rule applies.
Throws an `ArgumentError` for `max_steps < 1` and for a tolerance that is not positive.
"""
Base.@kwdef struct OptimizationOptions{T <: AbstractFloat}
    max_steps::Int = 100
    grad_tol::T = 4.5e-4
    rms_grad_tol::T = 3.0e-4
    energy_tol::T = 1.0e-6
    step_tol::T = 1.8e-3
    require_all::Bool = true
    function OptimizationOptions{T}(max_steps, grad_tol, rms_grad_tol, energy_tol, step_tol, require_all) where {T}
        max_steps >= 1 || throw(ArgumentError(@msg("geometry: max_steps must be at least 1, got $(max_steps)")))
        _check_tolerance("grad_tol", grad_tol)
        _check_tolerance("rms_grad_tol", rms_grad_tol)
        _check_tolerance("energy_tol", energy_tol)
        _check_tolerance("step_tol", step_tol)
        return new{T}(max_steps, grad_tol, rms_grad_tol, energy_tol, step_tol, require_all)
    end
end

# A tolerance must be positive; NaN fails the comparison and is rejected as well.
function _check_tolerance(name::String, x)
    x > 0 || throw(ArgumentError(@msg("geometry: $(name) must be positive, got $(Float64(x))")))
    return nothing
end

"""
    OptimizationState{T}(X, E, G, step, ΔE, dx_max)
    OptimizationState(X, E, G)

The state of a minimization after `step` evaluations: the geometry `X` (`3 × natom`, bohr), its
energy `E` and gradient `G` (Ha/bohr, `3 × natom`), the energy change `ΔE` and the largest
coordinate change `dx_max` (bohr) of the last step. The short form is the first evaluation:
`step = 1` and no change. Throws a `DimensionMismatch` unless `X` and `G` are `3 × natom`.
"""
mutable struct OptimizationState{T <: AbstractFloat}
    X::Matrix{T}
    E::T
    G::Matrix{T}
    step::Int
    ΔE::T
    dx_max::T
    function OptimizationState{T}(X, E, G, step, ΔE, dx_max) where {T}
        size(X, 1) == 3 && size(G) == size(X) ||
            throw(DimensionMismatch(@msg("geometry: X and G must both be 3 × natom, got $(size(X, 1)) × $(size(X, 2)) and $(size(G, 1)) × $(size(G, 2))")))
        return new{T}(X, E, G, step, ΔE, dx_max)
    end
end

OptimizationState(X::AbstractMatrix{T}, E, G::AbstractMatrix) where {T <: AbstractFloat} =
    OptimizationState{T}(X, E, G, 1, zero(T), zero(T))

"""
    OptimizationResult{T}(converged, reason, energy, geometry, steps, evaluations, energies, gnorms)

The outcome of a minimization: whether it `converged`, the `reason` it stopped (`:converged` or
`:max_steps`), the final `energy` and `geometry` (`3 × natom`, bohr), the number of `steps` and of
evaluator calls (`evaluations`), and the energy and gradient norm after each step.
"""
struct OptimizationResult{T <: AbstractFloat}
    converged::Bool
    reason::Symbol
    energy::T
    geometry::Matrix{T}
    steps::Int
    evaluations::Int
    energies::Vector{T}
    gnorms::Vector{T}
    OptimizationResult{T}(converged, reason, energy, geometry, steps, evaluations, energies, gnorms) where {T} =
        new{T}(converged, reason, energy, geometry, steps, evaluations, energies, gnorms)
end

# The largest and the root mean square gradient component of `s`.
function _gradient_norms(s::OptimizationState{T}) where {T}
    g_max = maximum(abs, s.G; init = zero(T))
    g_rms = isempty(s.G) ? zero(T) : sqrt(sum(abs2, s.G) / length(s.G))
    return g_max, g_rms
end

# The oracle's gradient clause: both norms below `grad_tol`.
function _gradient_met(o::OptimizationOptions{T}, s::OptimizationState{T}) where {T}
    g_max, g_rms = _gradient_norms(s)
    return g_max < o.grad_tol && g_rms < o.grad_tol
end

"""
    converged(options::OptimizationOptions, state::OptimizationState) -> Bool

Whether `state` meets the stopping rule of `options`, with `g_max` the largest and `g_rms` the root
mean square of the gradient components. With `require_all`: `g_max < grad_tol`,
`g_rms < rms_grad_tol`, `step == 1 || |ΔE| < energy_tol` and `dx_max < step_tol`. Without it, the
oracle's rule: `(g_max < grad_tol && g_rms < grad_tol) || (step > 2 && |ΔE| < energy_tol)`, whose
energy clause starts at the third evaluation (the oracle counts steps from 0).
"""
function converged(o::OptimizationOptions{T}, s::OptimizationState{T}) where {T}
    g_max, g_rms = _gradient_norms(s)
    if o.require_all
        return g_max < o.grad_tol && g_rms < o.rms_grad_tol && (s.step == 1 || abs(s.ΔE) < o.energy_tol) &&
            s.dx_max < o.step_tol
    end
    return _gradient_met(o, s) || (s.step > 2 && abs(s.ΔE) < o.energy_tol)
end

"""
    step!(optimizer, state::OptimizationState)

Advance `state` by one step of `optimizer`. Part of the contract of [`AbstractOptimizer`](@ref).
"""
function step! end

"""
    AbstractOptimizer

The supertype of the optimizers of [`Geometry`](@ref QuantumEngine.Geometry). A subtype satisfies
the contract by methods of `step!(optimizer, state)`, which advances an
[`OptimizationState`](@ref) by one step, and `converged(optimizer, state)::Bool`, its own test of
the state. `@verify` checks the contract.
"""
abstract type AbstractOptimizer end

@contract AbstractOptimizer "An optimizer of a molecular geometry." begin
    step!(::Self, ::OptimizationState) => "advance the state by one step"
    converged(::Self, ::OptimizationState)::Bool => "whether the state meets the optimizer's own stopping rule"
end

"""
    write_opt_line(io, step, E, gnorm)

Write the oracle's log line `[OPT] Step {:3}: E = {:17.10} |grad| = {:.3e}` of step `step`, energy
`E` and gradient norm `gnorm`, with the oracle's exponent spelling (`1.411e-1`), and a line feed.
"""
function write_opt_line(io::Base.IO, step::Integer, E::Real, gnorm::Real)
    write(io, "[OPT] Step ")
    write(io, fmt_int(step, 3))
    write(io, ": E = ")
    write(io, fmt_fixed(E, 17, 10))
    write(io, " |grad| = ")
    write(io, fmt_exp(gnorm, 3))
    write(io, '\n')
    return nothing
end

"""
    write_trajectory_frame(io, mol::Molecule, X::AbstractMatrix, E::Real)

Write one xyz frame of the atoms of `mol` at the positions `X` (`3 × natom`, bohr), with the comment
`E = <energy>`. Throws a `DimensionMismatch` unless `X` is `3 × natom`.
"""
function write_trajectory_frame(io::Base.IO, mol::Molecule{T}, X::AbstractMatrix, E::Real) where {T}
    write_xyz(io, _moved_atoms(mol, X); comment = "E = " * string(E))
    return nothing
end

# The atoms of `mol` at the positions `X` (`3 × natom`, bohr), read through the axes of `X` and of
# the atoms.
function _moved_atoms(mol::Molecule{T}, X::AbstractMatrix) where {T}
    atoms = mol.atoms
    n = length(atoms)
    size(X) == (3, n) ||
        throw(DimensionMismatch(@msg("geometry: X must be 3 × $(n) for $(n) atoms, got $(size(X, 1)) × $(size(X, 2))")))
    r0 = firstindex(X, 1)
    c0 = firstindex(X, 2)
    oa = firstindex(atoms)
    return [
        Atom{T}(
            atoms[oa + c - 1].Z, atoms[oa + c - 1].symbol,
            SVector{3, T}(X[r0, c0 + c - 1], X[r0 + 1, c0 + c - 1], X[r0 + 2, c0 + c - 1]),
            atoms[oa + c - 1].ghost, atoms[oa + c - 1].mass,
        ) for c in 1:n
    ]
end

# `mol` with its atoms moved to `X`; the charge, multiplicity and point charges are kept.
_with_positions(mol::Molecule, X::AbstractMatrix) =
    Molecule(_moved_atoms(mol, X); charge = mol.charge, multiplicity = mol.multiplicity, point_charges = mol.point_charges)
