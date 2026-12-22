# The three weights of the fourth-order composition of a symmetric second-order step (Yoshida, Suzuki):
# w₁ = w₃ = 1/(2 - 2^(1/3)), w₂ = 1 - 2w₁.
const _YOSHIDA_W1 = 1 / (2 - cbrt(2.0))
const _YOSHIDA_WEIGHTS = (_YOSHIDA_W1, 1 - 2 * _YOSHIDA_W1, _YOSHIDA_W1)

"""
    NoseHooverChain(T, τ, state; removed_dof = 3, substeps = 1, weights)

The Nosé–Hoover chain at temperature `T` (K) with coupling time `τ` (fs), in the explicit reversible
form of G. J. Martyna, M. E. Tuckerman, D. J. Tobias and M. L. Klein, Mol. Phys. 87, 1117 (1996). The
step is a half-step of the chain, a step of the simulation's integrator, and another half-step of the
chain (their eq. (33)).

The chain of `M` thermostats lives in the caller's `state`, a `Vector{Float64}` of length `2M`, `M ≥ 2`:
the positions `ξ₁ … ξ_M`, then their velocities `v₁ … v_M` in 1/fs, all zero at the start of a run. The
steps update it in place, so a chain belongs to one simulation, and a copy of `state` with the
positions and velocities of the atoms is a restart. With `N_f = 3n - removed_dof` degrees of freedom the
thermostat masses are `Q₁ = N_f k_B T τ²` and `Q_k = k_B T τ²`.

A half-step of length `t = h/2` applies, `substeps` times and for each weight `w` of `weights` (their
eqs. (29) and (35)), with `δ = w t / substeps`:

    v_M ← v_M + (δ/2) G_M,   v_k ← a (a v_k + (δ/2) G_k),  a = exp(-δ v_{k+1} / 4),  k = M-1 … 1,
    s ← s exp(-δ v₁),   ξ_k ← ξ_k + δ v_k,
    v_k ← a (a v_k + (δ/2) G_k),  k = 1 … M-1,   v_M ← v_M + (δ/2) G_M,

where `G₁ = (2 s² K - N_f k_B T) / Q₁` and `G_k = (Q_{k-1} v_{k-1}² - k_B T) / Q_k` are taken from the
current values, and then multiplies every velocity by `s` once. The default `weights` are
`w₁ = w₃ = 1/(2 - 2^(1/3))` and `w₂ = 1 - 2w₁`; any tuple whose sum is 1 is accepted. The update is
time-reversible, and [`extended_energy`](@ref) with the total energy of the system is its conserved
quantity.

The default `removed_dof` removes the center-of-mass momentum, which rescaling conserves when it is zero.
A step throws when `N_f < 1`. The thermostat draws no random numbers. A single harmonic oscillator is not
sampled ergodically by short chains.
"""
struct NoseHooverChain{N} <: AbstractThermostat
    temp::Float64
    tau::Float64
    state::Vector{Float64}
    removed_dof::Int
    substeps::Int
    weights::NTuple{N, Float64}
    function NoseHooverChain(
            temp::Real, tau::Real, state::Vector{Float64}; removed_dof::Integer = 3, substeps::Integer = 1,
            weights::NTuple{N, Real} = _YOSHIDA_WEIGHTS,
        ) where {N}
        (isfinite(temp) && temp > 0) ||
            throw(ArgumentError(lazy"pureatomistic: the temperature of a Nosé–Hoover chain must be positive and finite, got $temp"))
        (isfinite(tau) && tau > 0) ||
            throw(ArgumentError(lazy"pureatomistic: the coupling time of a Nosé–Hoover chain must be positive and finite, got $tau"))
        (iseven(length(state)) && length(state) >= 4) ||
            throw(ArgumentError(lazy"pureatomistic: the state of a Nosé–Hoover chain needs an even length of at least 4, got $(length(state))"))
        all(isfinite, state) || throw(ArgumentError("pureatomistic: the state of a Nosé–Hoover chain must be finite"))
        removed_dof >= 0 ||
            throw(ArgumentError(lazy"pureatomistic: removed_dof must not be negative, got $removed_dof"))
        substeps >= 1 || throw(ArgumentError(lazy"pureatomistic: substeps must be at least 1, got $substeps"))
        w = map(Float64, weights)
        total = sum(w)
        abs(total - 1) <= 8 * eps() * sum(abs, w) ||
            throw(ArgumentError(lazy"pureatomistic: the weights of a Nosé–Hoover chain must sum to 1, got $total"))
        return new{N}(Float64(temp), Float64(tau), state, Int(removed_dof), Int(substeps), w)
    end
end

function thermostat_step!(
        th::NoseHooverChain, sys::System, potential::AbstractPotential, dt::Real,
        rng::Random.AbstractRNG, integrate!
    )::Nothing
    _chain_half_step!(th, sys, dt / 2)
    integrate!(sys, potential)
    _chain_half_step!(th, sys, dt / 2)
    return nothing
end

# The step moves the positions only through `integrate!`, which carries the hook.
thermostat_step!(
    th::NoseHooverChain, sys::System, potential::AbstractPotential, dt::Real,
    rng::Random.AbstractRNG, integrate!, after_drift!
)::Nothing = thermostat_step!(th, sys, potential, dt, rng, integrate!)

function _chain_half_step!(th::NoseHooverChain, sys::System, t::Real)
    nf = _chain_dof(th, sys)
    s = _chain_scale!(th.state, 2 * Float64(kinetic_energy(sys)), nf, KB_EV_PER_K * th.temp, th.tau, Float64(t), th.substeps, th.weights)
    _scale_velocities!(sys, s)
    return nothing
end

function _chain_dof(th::NoseHooverChain, sys::System)
    nf = 3 * natoms(sys) - th.removed_dof
    nf >= 1 || throw(ArgumentError(lazy"pureatomistic: the Nosé–Hoover chain needs at least one degree of freedom, got $nf"))
    return nf
end

# Advance the chain `state` by the time `t` for a system of twice the kinetic energy `K2` (eV) and return
# the factor `s` of the velocities. Positions in `state[1:M]`, velocities in `state[M+1:2M]`.
function _chain_scale!(state::Vector{Float64}, K2::Float64, nf::Int, kT::Float64, tau::Float64, t::Float64, substeps::Int, weights::NTuple{N, Float64}) where {N}
    M = length(state) ÷ 2
    Q = kT * tau^2
    s = 1.0
    for _ in 1:substeps, w in weights
        δ = w * t / substeps
        state[2M] += δ / 2 * _chain_force(state, M, M, K2, s, nf, kT, Q)
        for k in (M - 1):-1:1
            _chain_kick!(state, k, M, δ, _chain_force(state, k, M, K2, s, nf, kT, Q))
        end
        s *= exp(-δ * state[M + 1])
        for k in 1:M
            state[k] += δ * state[M + k]
        end
        for k in 1:(M - 1)
            _chain_kick!(state, k, M, δ, _chain_force(state, k, M, K2, s, nf, kT, Q))
        end
        state[2M] += δ / 2 * _chain_force(state, M, M, K2, s, nf, kT, Q)
    end
    return s
end

# The acceleration G_k of thermostat `k`; the first has the mass `nf Q`, the others `Q`.
function _chain_force(state::Vector{Float64}, k::Int, M::Int, K2::Float64, s::Float64, nf::Int, kT::Float64, Q::Float64)
    k == 1 && return (s^2 * K2 - nf * kT) / (nf * Q)
    below = k == 2 ? nf * Q : Q
    return (below * state[M + k - 1]^2 - kT) / Q
end

# v_k ← a (a v_k + (δ/2) G) with a = exp(-δ v_{k+1} / 4).
function _chain_kick!(state::Vector{Float64}, k::Int, M::Int, δ::Float64, G::Float64)
    a = exp(-δ / 4 * state[M + k + 1])
    state[M + k] = a * (a * state[M + k] + δ / 2 * G)
    return nothing
end

function _scale_velocities!(sys::System{T}, s::Real) where {T}
    V = sys.velocities
    f = T(s)
    for a in axes(V, 2), k in axes(V, 1)
        V[k, a] *= f
    end
    return nothing
end

"""
    extended_energy(thermostat::NoseHooverChain, sys) -> Float64

The energy of the chain in eV, `Σ_k Q_k v_k² / 2 + N_f k_B T ξ₁ + k_B T Σ_{k ≥ 2} ξ_k` (eq. (2) of the paper
of [`NoseHooverChain`](@ref)). Its sum with the kinetic and potential energy of `sys` is the conserved
quantity of the thermostatted dynamics.
"""
function extended_energy(th::NoseHooverChain, sys::System)
    nf = _chain_dof(th, sys)
    kT = KB_EV_PER_K * th.temp
    Q = kT * th.tau^2
    M = length(th.state) ÷ 2
    e = nf * (Q * th.state[M + 1]^2 / 2 + kT * th.state[1])
    for k in 2:M
        e += Q * th.state[M + k]^2 / 2 + kT * th.state[k]
    end
    return e
end
