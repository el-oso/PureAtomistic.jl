"""
    BerendsenThermostat(T, τ; removed_dof = 3)

Weak coupling to a bath at temperature `T` (K) with coupling time `τ` (fs) of H. J. C. Berendsen et al.,
J. Chem. Phys. 81, 3684 (1984). The step is a step of the simulation's integrator, after which every
velocity is multiplied by `λ` with

    λ² = 1 + (h/τ) (K̄ / K - 1),   K̄ = N_f k_B T / 2,

so the kinetic energy `K` moves by the fraction `h/τ` of its distance to `K̄`, the first-order solution of
`dK/dt = (K̄ - K)/τ`. `N_f = 3n - removed_dof`, as for [`BussiThermostat`](@ref).

It relaxes a system to `T` but does not sample the canonical distribution: the fluctuations of `K` are too
small. Use [`BussiThermostat`](@ref) or [`NoseHooverChain`](@ref) for averages. `τ = Inf` leaves the
velocities unchanged, bit for bit. A step throws when `N_f < 1`, when the kinetic energy is zero, and when
`λ²` is not positive, which needs `τ` at most the time step.
"""
struct BerendsenThermostat <: AbstractThermostat
    temp::Float64
    tau::Float64
    removed_dof::Int
    function BerendsenThermostat(temp::Real, tau::Real; removed_dof::Integer = 3)
        (isfinite(temp) && temp >= 0) ||
            throw(ArgumentError(lazy"pureatomistic: the temperature must be non-negative and finite, got $temp"))
        tau > 0 || throw(ArgumentError(lazy"pureatomistic: the coupling time must be positive, got $tau"))
        removed_dof >= 0 ||
            throw(ArgumentError(lazy"pureatomistic: removed_dof must not be negative, got $removed_dof"))
        return new(Float64(temp), Float64(tau), Int(removed_dof))
    end
end

function thermostat_step!(
        th::BerendsenThermostat, sys::System, potential::AbstractPotential, dt::Real,
        rng::Random.AbstractRNG, integrate!
    )::Nothing
    integrate!(sys, potential)
    nf = 3 * natoms(sys) - th.removed_dof
    nf >= 1 || throw(ArgumentError(lazy"pureatomistic: the Berendsen thermostat needs at least one degree of freedom, got $nf"))
    K = Float64(kinetic_energy(sys))
    K > 0 || throw(ArgumentError("pureatomistic: the Berendsen thermostat cannot rescale velocities with zero kinetic energy"))
    λ² = 1 + dt / th.tau * (nf * KB_EV_PER_K * th.temp / 2 / K - 1)
    λ² > 0 || throw(ArgumentError(lazy"pureatomistic: the Berendsen thermostat needs a coupling time longer than the time step, got $(th.tau) fs for a step of $dt fs"))
    _scale_velocities!(sys, sqrt(λ²))
    return nothing
end

# The step moves the positions only through `integrate!`, which carries the hook.
thermostat_step!(
    th::BerendsenThermostat, sys::System, potential::AbstractPotential, dt::Real,
    rng::Random.AbstractRNG, integrate!, after_drift!
)::Nothing = thermostat_step!(th, sys, potential, dt, rng, integrate!)
