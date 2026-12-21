# Ideal-gas rigid-rotor harmonic-oscillator thermochemistry.

"""
    thermochemistry(va::VibrationalAnalysis, mol, E_elec; temperature = 298.15, P_atm = 1.0,
                    symmetry_number = 1.0, min_frequency = 1.0) -> Thermochemistry{T}
    thermochemistry(frequencies::AbstractVector, mol, E_elec; average_masses = false,
                    linear_tol = sqrt(eps(T)), kw...) -> Thermochemistry{T}

The ideal-gas rigid-rotor harmonic-oscillator thermochemistry of one mole of `mol` at
`temperature` (K) and `P_atm` (atm, 101325 Pa each), on top of the electronic energy `E_elec`
(Ha). The first form takes the masses and the rotor test from `va`; the second takes the
frequencies (cm⁻¹) alone, the masses from [`masses`](@ref) (`average_masses = true`: the standard
atomic weights) and the rotor test `_islinear` with `linear_tol`.

The terms, with `k`, `h`, `R` and `N_A` from `Units`:
- translation (Sackur–Tetrode), `S = R (3/2 ln(2π M k T / h²) + ln(kT/P) + 5/2)`, `U = 3/2 RT`, with
  `M` the total mass;
- rotation: a linear molecule `S = R (ln(8π² I k T / (σ h²)) + 1)`, `U = RT`, with `I` the largest
  principal moment; a nonlinear one `S = R (½ ln(π (8π² kT/h²)³ I_A I_B I_C) − ln σ + 3/2)`,
  `U = 3/2 RT`; a single atom does not rotate; `σ` is `symmetry_number`;
- vibration: each mode with `ν > min_frequency` (so imaginary modes and the residual rigid motions
  are left out) adds `hν/2` to the zero-point energy, `R (x/(eˣ − 1) − ln(1 − e⁻ˣ))` to the
  entropy and `R θ/(eˣ − 1)` to the thermal energy, `θ = hν/k`, `x = θ/T`;
- electronic: `S = R ln(multiplicity)`, the multiplicity of `mol`;

and `U = E_elec + ZPE + U_thermal/(N_A E_h)`, `H = U + RT/(N_A E_h)`, `G = H − T S/(N_A E_h)`.
Energies are in Ha, entropies in J/(mol K), the pressure of the result in Pa. A non-positive
`temperature`, `P_atm` or `symmetry_number`, a negative `min_frequency`, or an analysis `va` that
keeps the rigid motions (`project = false`) throws an `ArgumentError`.
"""
function thermochemistry(
        va::VibrationalAnalysis, mol::Molecule{T}, E_elec; temperature = 298.15, P_atm = 1.0,
        symmetry_number = 1.0, min_frequency = 1.0,
    ) where {T}
    length(va.frequencies_cm) == 3length(va.masses) &&
        throw(ArgumentError(@msg("vibrations: the analysis has $(length(va.frequencies_cm)) modes for $(length(va.masses)) atoms; thermochemistry needs the rigid motions projected out (analyze with project = true)")))
    moments = principal_moments(mol, va.masses)
    return _thermochemistry(
        va.frequencies_cm, va.masses, moments, va.linear, mol.multiplicity, T(E_elec), T(temperature),
        T(P_atm), T(symmetry_number), T(min_frequency),
    )
end

function thermochemistry(
        frequencies::AbstractVector, mol::Molecule{T}, E_elec; average_masses::Bool = false,
        linear_tol = sqrt(eps(T)), temperature = 298.15, P_atm = 1.0, symmetry_number = 1.0,
        min_frequency = 1.0,
    ) where {T}
    m = masses(mol; average = average_masses)
    moments = principal_moments(mol, m)
    return _thermochemistry(
        frequencies, m, moments, _islinear(moments, linear_tol), mol.multiplicity, T(E_elec),
        T(temperature), T(P_atm), T(symmetry_number), T(min_frequency),
    )
end

# The unit conversions of the formulas, grouped so that every factor is a normal number in Float32:
# h², the kilogram-scale masses and the m²-scale moments are never formed alone.
function _thermo_constants(::Type{T}) where {T}
    h, k = T(Units.PLANCK_H), T(Units.BOLTZMANN_K)
    hc = h * T(Units.SPEED_OF_LIGHT) * 100
    return (;
        # amu / h and bohr² / h: 2π M k T / h² = 2π M_amu (amu/h)(kT/h), and 8π² I k T / h² likewise.
        amu_h = T(Units.AMU_TO_KG) / h, bohr2_h = T(Units.BOHR_TO_METER)^2 / h, k, h,
        # θ = hν/k for ν in cm⁻¹, and hν/2 in Ha.
        theta_cm = hc / k, half_hc_ha = hc / (2 * T(Units.HARTREE_TO_JOULE)),
        R = T(Units.GAS_CONSTANT_R), NAEh = T(Units.AVOGADRO_NA) * T(Units.HARTREE_TO_JOULE),
    )
end

"""
    _mode_thermo(ν, temperature) -> (zpe, s, u)

The contributions of one harmonic mode of `ν` cm⁻¹ at `temperature` (K): its zero-point energy
`hν/2` (Ha), its entropy `R (x/(eˣ − 1) − ln(1 − e⁻ˣ))` (J/(mol K)) and its thermal energy
`R θ/(eˣ − 1)` (J/mol), with `θ = hν/k` and `x = θ/T`.
"""
function _mode_thermo(ν::T, temperature::T) where {T <: Real}
    c = _thermo_constants(T)
    θ = c.theta_cm * ν
    x = θ / temperature
    e = expm1(x)
    return ν * c.half_hc_ha, c.R * (x / e - log1p(-exp(-x))), c.R * θ / e
end

function _thermochemistry(
        frequencies, m, moments, linear::Bool, multiplicity::Int, E::T, temperature::T, P_atm::T,
        σ::T, min_frequency::T,
    ) where {T}
    temperature > 0 || throw(ArgumentError(@msg("vibrations: the temperature must be positive, got $(Float64(temperature)) K")))
    P_atm > 0 || throw(ArgumentError(@msg("vibrations: the pressure must be positive, got $(Float64(P_atm)) atm")))
    σ > 0 || throw(ArgumentError(@msg("vibrations: the symmetry number must be positive, got $(Float64(σ))")))
    min_frequency >= 0 || throw(ArgumentError(@msg("vibrations: the minimum frequency must not be negative, got $(Float64(min_frequency)) cm⁻¹")))
    c = _thermo_constants(T)
    R, kT = c.R, c.k * temperature
    P = P_atm * 101325
    M = T(sum(m))
    S_trans = R * (T(3) / 2 * log(2 * T(π) * M * c.amu_h * (kT / c.h)) + log(kT / P) + T(5) / 2)
    U_trans = T(3) / 2 * R * temperature
    # 8π² k T / h² per amu bohr² of moment.
    q = 8 * T(π)^2 * kT * c.amu_h * c.bohr2_h
    if length(m) == 1 || iszero(moments[3])
        S_rot, U_rot = zero(T), zero(T)
    elseif linear
        S_rot, U_rot = R * (log(q * T(moments[3]) / σ) + 1), R * temperature
    else
        lnI = log(q * T(moments[1])) + log(q * T(moments[2])) + log(q * T(moments[3]))
        S_rot, U_rot = R * ((log(T(π)) + lnI) / 2 - log(σ) + T(3) / 2), T(3) / 2 * R * temperature
    end
    zpe = S_vib = U_vib = zero(T)
    for ν in frequencies
        νT = T(ν)
        νT > min_frequency || continue
        z, s, u = _mode_thermo(νT, temperature)
        zpe += z
        S_vib += s
        U_vib += u
    end
    S_elec = R * log(T(multiplicity))
    S_total = S_trans + S_rot + S_vib + S_elec
    U = E + zpe + (U_trans + U_rot + U_vib) / c.NAEh
    H = U + R * temperature / c.NAEh
    G = H - temperature * S_total / c.NAEh
    S = (trans = S_trans, rot = S_rot, vib = S_vib, elec = S_elec, total = S_total)
    return Thermochemistry{T}(temperature, P, zpe, U, H, G, S)
end
