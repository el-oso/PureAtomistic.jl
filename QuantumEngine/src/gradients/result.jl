"""
    GRADIENT_COMPONENTS

The names of the terms of a [`GradientResult`](@ref), in the order of its `components`:
`(:nuclear, :one_electron, :pulay, :two_electron, :xc, :xc_weight, :solvation, :correlation, :dispersion)`.
"""
const GRADIENT_COMPONENTS = (:nuclear, :one_electron, :pulay, :two_electron, :xc, :xc_weight, :solvation, :correlation, :dispersion)

"""
    GradientResult{T<:AbstractFloat, C<:NamedTuple}(total, components)
    GradientResult{T}(natom::Integer)

The gradient of an energy with respect to the nuclear positions, in Ha/bohr: `total[k, A]` is
`∂E/∂R_{A,k}` (a `3 × natom` `Matrix{T}`), and `components` a `NamedTuple` of the terms that sum
to it, one `3 × natom` `Matrix{T}` each. The second form is zero-filled, with the components
named by [`GRADIENT_COMPONENTS`](@ref).

Throws an `ArgumentError` for a negative `natom`, and a `DimensionMismatch` unless `total` has 3
rows and every component is a `Matrix{T}` of the size of `total`.
"""
struct GradientResult{T <: AbstractFloat, C <: NamedTuple}
    total::Matrix{T}
    components::C
    function GradientResult{T, C}(total, components) where {T, C}
        size(total, 1) == 3 ||
            throw(DimensionMismatch(@msg("gradients: the total gradient must have 3 rows, got $(size(total, 1))")))
        all(c -> c isa Matrix{T} && size(c) == size(total), components) ||
            throw(DimensionMismatch(@msg("gradients: every component must be a $(nameof(T)) matrix of the size of the total, $(size(total, 1)) × $(size(total, 2))")))
        return new{T, C}(total, components)
    end
end

function GradientResult{T}(natom::Integer) where {T <: AbstractFloat}
    natom >= 0 || throw(ArgumentError(@msg("gradients: the atom count must be ≥ 0, got $(natom)")))
    n = Int(natom)
    components = NamedTuple{GRADIENT_COMPONENTS}(ntuple(_ -> zeros(T, 3, n), Val(length(GRADIENT_COMPONENTS))))
    return GradientResult{T, typeof(components)}(zeros(T, 3, n), components)
end
