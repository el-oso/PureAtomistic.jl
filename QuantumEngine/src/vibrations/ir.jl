# Infrared intensities from the atomic polar tensor.

"""
    IR_KM_PER_MOL

The integrated absorption coefficient, in km/mol, of a mode whose dipole derivative along the
mass-weighted normal coordinate is 1 e/amu^½: `N_A π e² / (3 · 4πε₀ c² amu)`, with every
constant from `Units`, divided by 1000 for km: 974.880 km/mol.
"""
const IR_KM_PER_MOL = Units.AVOGADRO_NA * π * Units.ELEMENTARY_CHARGE^2 /
    (3 * 4π * Units.VACUUM_PERMITTIVITY * Units.SPEED_OF_LIGHT^2 * Units.AMU_TO_KG) / 1000

"""
    ir_intensities(apt::AbstractMatrix, va::VibrationalAnalysis) -> Vector{T}
    ir_intensities(hr::HessianResult, va::VibrationalAnalysis) -> Vector{T}

The infrared intensity, in km/mol, of each mode of `va`, in its order: `IR_KM_PER_MOL ‖dμ/dQ‖²`
with `dμ_k/dQ = Σ_j apt[k, j] q_j / √m_j`, `apt` the atomic polar tensor (`3 × 3N`, `∂μ_k/∂X_j` in
e) and `q` the mode's mass-weighted unit vector, `m_j` the mass of the atom of coordinate `j`. The
second form throws an `ArgumentError` when `hr` carries no polar tensor (an evaluator without a
dipole).
"""
function ir_intensities(apt::AbstractMatrix, va::VibrationalAnalysis{T}) where {T}
    Base.require_one_based_indexing(apt)
    n = 3 * length(va.masses)
    size(apt) == (3, n) ||
        throw(DimensionMismatch(@msg("vibrations: the polar tensor is $(size(apt, 1)) × $(size(apt, 2)), the analysis needs 3 × $(n)")))
    return T[_mode_intensity(apt, va, m) for m in axes(va.modes, 2)]
end

function ir_intensities(hr::HessianResult, va::VibrationalAnalysis)
    isempty(hr.apt) && throw(ArgumentError(@msg("vibrations: the Hessian result has no polar tensor; its evaluator returns no dipole")))
    return ir_intensities(hr.apt, va)
end

"""
    _mode_intensity(apt, va, m) -> T

The infrared intensity (km/mol) of mode `m`, column `m` of `va.modes`.
"""
function _mode_intensity(apt::AbstractMatrix, va::VibrationalAnalysis{T}, m::Int) where {T}
    q = view(va.modes, :, m)
    s = zero(T)
    for k in 1:3
        d = zero(T)
        for (j, a) in enumerate(eachindex(va.masses))
            w = inv(sqrt(va.masses[a]))
            for c in 1:3
                i = 3(j - 1) + c
                d += T(apt[k, i]) * q[firstindex(q) + i - 1] * w
            end
        end
        s += d^2
    end
    return T(IR_KM_PER_MOL) * s
end
