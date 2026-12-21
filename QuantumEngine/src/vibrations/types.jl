"""
    HessianResult{T}

The nuclear Hessian of an evaluator and what was computed with it. `hessian` is the symmetric
`3N × 3N` matrix of second derivatives in Ha/bohr², coordinate `3(a − 1) + k` for atom `a`, axis
`k`; `energy` and `gradient` (`3 × N`, Ha/bohr) are the evaluator's at the reference geometry;
`apt` is the atomic polar tensor `∂μ_k/∂X_j` (`3 × 3N`, units of e), `0 × 0` when the evaluator
returns no dipole; `residual` and `iterations` are the final relative residual and the iteration
count of the response solve (0 on the generic path); `route` names the method (`:generic_ad`, or
the self-consistent field route).
"""
struct HessianResult{T <: Real}
    hessian::Symmetric{T, Matrix{T}}
    energy::T
    gradient::Matrix{T}
    apt::Matrix{T}
    residual::T
    iterations::Int
    route::Symbol
    HessianResult{T}(hessian, energy, gradient, apt, residual, iterations, route) where {T} =
        new{T}(hessian, energy, gradient, apt, residual, iterations, route)
end

HessianResult(hessian::AbstractMatrix, energy, gradient, apt, residual, iterations, route) =
    HessianResult{float(eltype(hessian))}(hessian, energy, gradient, apt, residual, iterations, route)

"""
    VibrationalAnalysis{T}

The harmonic analysis of a Hessian. `frequencies_cm` are in cm⁻¹, ascending, negative for an
imaginary mode; the columns of `modes` (`3N × nmodes`) are the orthonormal mass-weighted modes;
`reduced_masses` and `masses` (per atom) are in amu; `linear` records the rotor test; `tr_eigenvalues`
are the eigenvalues of the projected Hessian inside the span of the rigid motions; and
`projected_hessian` is the mass-weighted Hessian after the projection, in Ha/(bohr² amu).
"""
struct VibrationalAnalysis{T <: Real}
    frequencies_cm::Vector{T}
    modes::Matrix{T}
    reduced_masses::Vector{T}
    masses::Vector{T}
    linear::Bool
    tr_eigenvalues::Vector{T}
    projected_hessian::Symmetric{T, Matrix{T}}
    VibrationalAnalysis{T}(frequencies_cm, modes, reduced_masses, masses, linear, tr_eigenvalues, projected_hessian) where {T} =
        new{T}(frequencies_cm, modes, reduced_masses, masses, linear, tr_eigenvalues, projected_hessian)
end

VibrationalAnalysis(frequencies_cm::AbstractVector, modes, reduced_masses, masses, linear, tr_eigenvalues, projected_hessian) =
    VibrationalAnalysis{float(eltype(frequencies_cm))}(frequencies_cm, modes, reduced_masses, masses, linear, tr_eigenvalues, projected_hessian)

"""
    Thermochemistry{T}

Ideal-gas rigid-rotor harmonic-oscillator thermochemistry at `temperature` (K) and `pressure` (Pa):
the zero-point energy `zpe`, the internal energy `U`, the enthalpy `H` and the Gibbs energy `G`
in Ha, and the entropies `S` in J/(mol K) as a named tuple of the translational, rotational,
vibrational and electronic parts and their `total`.
"""
struct Thermochemistry{T <: Real}
    temperature::T
    pressure::T
    zpe::T
    U::T
    H::T
    G::T
    S::NamedTuple{(:trans, :rot, :vib, :elec, :total), NTuple{5, T}}
    Thermochemistry{T}(temperature, pressure, zpe, U, H, G, S) where {T} = new{T}(temperature, pressure, zpe, U, H, G, S)
end

Thermochemistry(temperature, pressure, zpe, U, H, G, S::NamedTuple) =
    Thermochemistry{float(promote_type(typeof(zpe), typeof(U), typeof(H), typeof(G)))}(temperature, pressure, zpe, U, H, G, S)
