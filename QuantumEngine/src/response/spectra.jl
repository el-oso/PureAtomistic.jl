# Spectra: lines broadened to a curve, the absorption and circular-dichroism spectra of a list of excited
# states, the photoelectron lines of the orbital energies, and their text files.

"""
    UV_EV_NM

The product of wavelength (nm) and photon energy (eV) that converts an excitation energy to a
wavelength: 1239.84, the rounded value of the oracle's files.
"""
const UV_EV_NM = 1239.84

"""
    broaden(positions, intensities, x; broadening = :gaussian, width) -> Vector

The spectrum of the lines at `positions` with the areas `intensities`, at each point of `x`: the sum of
normalized Gaussians of standard deviation `width` (`:gaussian`) or normalized Lorentzians of half
width at half maximum `width` (`:lorentzian`). Each line integrates to its intensity. The three
arrays are read through their own axes; the result is one-based, in the order of `x`.

Throws an `ArgumentError` for another `broadening` and a `width` that is not finite and positive, and a
`DimensionMismatch` when `positions` and `intensities` have different axes.
"""
function broaden(
        positions::AbstractVector{T}, intensities::AbstractVector{T}, x::AbstractVector; broadening::Symbol = :gaussian, width::Real,
    ) where {T <: AbstractFloat}
    broadening in (:gaussian, :lorentzian) ||
        throw(ArgumentError(@msg("response: broadening must be :gaussian or :lorentzian, got :$(broadening)")))
    (isfinite(width) && width > 0) || throw(ArgumentError(@msg("response: the line width must be finite and positive, got $(Float64(width))")))
    axes(positions) == axes(intensities) ||
        throw(DimensionMismatch(@msg("response: $(length(positions)) line positions and $(length(intensities)) intensities do not match")))
    w = T(width)
    gaussian = broadening === :gaussian
    curve = zeros(T, length(x))
    for (j, xj) in zip(eachindex(curve), x)
        for i in eachindex(positions, intensities)
            d = T(xj) - positions[i]
            shape = gaussian ? exp(-(d / w)^2 / 2) / (w * sqrt(2 * T(π))) : w / (T(π) * (d * d + w * w))
            curve[j] += intensities[i] * shape
        end
    end
    return curve
end

"""
    uv_spectrum(excitations, λ; broadening = :gaussian, width = 15.0) -> Vector

The absorption spectrum at the wavelengths `λ` (nm) of the excited states `excitations`: a line of area
`f`, the oscillator strength, at `UV_EV_NM / E` per state of energy `E` (eV), broadened by
[`broaden`](@ref) with `width` in nm. Throws an `ArgumentError` for a state whose energy is not positive and
the errors of `broaden`.
"""
uv_spectrum(excitations::AbstractVector{Excitation{T, N}}, λ::AbstractVector; broadening::Symbol = :gaussian, width::Real = 15.0) where {T, N} =
    broaden(T[_wavelength(e) for e in excitations], T[e.oscillator_strength for e in excitations], λ; broadening, width)

"""
    ecd_spectrum(excitations, λ; broadening = :gaussian, width = 15.0) -> Vector

The electronic circular dichroism spectrum of the excited states `excitations`: as
[`uv_spectrum`](@ref), with the rotatory strength of each state (atomic units) as the area of its line.
"""
ecd_spectrum(excitations::AbstractVector{Excitation{T, N}}, λ::AbstractVector; broadening::Symbol = :gaussian, width::Real = 15.0) where {T, N} =
    broaden(T[_wavelength(e) for e in excitations], T[e.rotatory_strength for e in excitations], λ; broadening, width)

# The wavelength (nm) of a state.
function _wavelength(e::Excitation{T}) where {T}
    e.energy > 0 || throw(ArgumentError(@msg("response: an excitation energy of $(Float64(e.energy)) Ha has no wavelength")))
    return T(UV_EV_NM) / (e.energy * T(HARTREE_TO_EV))
end

"""
    koopmans_pes(scf::SCFResult{R, N, T}) -> Vector{Tuple{T, T}}

The photoelectron lines of Koopmans' theorem: per occupied orbital of `scf`, in the order of the
result, the binding energy `−ε_i` (eV) and the intensity, 1 for an orbital that holds two electrons and
½ for one that holds one (the α and then the β orbitals of an unrestricted result), so that a closed
shell gives the same spectrum in both forms.
"""
function koopmans_pes(scf::SCFResult{R, N, T}) where {R, N, T}
    lines = Tuple{T, T}[]
    for σ in 1:N
        ε, occ = scf.mo_energies[σ], scf.occupations[σ]
        for i in eachindex(ε, occ)
            occ[i] > 0 && push!(lines, (-ε[i] * T(HARTREE_TO_EV), occ[i] / 2))
        end
    end
    return lines
end

"""
    write_spectrum_csv(io, xname::String, yname::String, x, y)

Write the lines or the curve `(x, y)` as the oracle writes them: the header `xname,yname`, then one row per
point with 4 decimals of `x` and 8 of `y`. Throws a `DimensionMismatch` when `x` and `y` have different
lengths.
"""
function write_spectrum_csv(io::Base.IO, xname::String, yname::String, x::AbstractVector{<:AbstractFloat}, y::AbstractVector{<:AbstractFloat})
    length(x) == length(y) || throw(DimensionMismatch(@msg("response: $(length(x)) positions and $(length(y)) values do not match")))
    print(io, xname * "," * yname * "\n")
    for (a, b) in zip(x, y)
        print(io, fmt_fixed(a, 0, 4) * "," * fmt_fixed(b, 0, 8) * "\n")
    end
    return nothing
end
