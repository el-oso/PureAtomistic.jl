# The radial quadrature of the atomic grids: Bragg–Slater radii, the Mura–Knowles map and the
# grid levels.

# Radii in bohr for Z = 1–18 are the table of the reference program (Becke's atomic size
# parameters, whose H and He value 0.661 differs from Slater's); Z = 19–35 are Slater, J. Chem.
# Phys. 41, 3199 (1964), through the `Units` element table; Z = 36 has no Slater 1964 radius and takes
# 2.079 bohr, the value the reference program uses for every element above argon.
const BRAGG_SLATER = let
    becke = (0.661, 0.661, 2.740, 2.079, 1.512, 1.417, 1.323, 1.228, 1.134, 1.134,
        3.402, 2.740, 2.268, 2.079, 1.984, 1.890, 1.795, 1.795)
    ntuple(36) do z
        z <= 18 ? becke[z] : z == 36 ? 2.079 : element(z).bragg_slater_radius * ANGSTROM_TO_BOHR
    end
end

"""
    BRAGG_SLATER

Atomic radii in bohr for Z = 1–36, the length scale of the Mura–Knowles map (`r_mk = 5 R`).
Z = 1–18 are the values of the reference program, Z = 19–35 are Slater (1964), and Z = 36
takes 2.079 bohr, as no Slater 1964 radius exists for krypton.
"""
BRAGG_SLATER

"""
    mura_knowles_radial!(r, w, n, r_mk) -> (r, w)

Fill `r` and `w` with the `n` nodes and weights of the Mura–Knowles radial quadrature
`∫₀^∞ r² f(r) dr ≈ Σ wᵢ f(rᵢ)`: the midpoints `x = (2i - 1)/2n` of `(0, 1)` mapped by
`r = -r_mk ln(1 - x³)`, with `w = r² (dr/dx) / n`. Both vectors must have `n` elements and the
same axes; the arithmetic is done in their element type. Allocation-free.
"""
function mura_knowles_radial!(r::AbstractVector{T}, w::AbstractVector{T}, n::Integer, r_mk) where {T<:AbstractFloat}
    axes(r) == axes(w) || throw(DimensionMismatch(@msg("dft: r and w must have the same axes, but r has $(length(r)) elements from $(firstindex(r)) and w has $(length(w)) from $(firstindex(w))")))
    length(r) == n || throw(DimensionMismatch(@msg("dft: the radial grid has $n nodes but the vectors have $(length(r)) elements")))
    rmk = T(r_mk)
    for (k, i) in enumerate(eachindex(r))
        # x = a/d with the integers a = 2k - 1 and d = 2n, and 1 - x = m/d with the integer m = d - a,
        # so that 1 - x³ = (m/d)(1 + x + x²) keeps its relative accuracy where x approaches 1.
        a = 2 * T(k) - 1
        d = 2 * T(n)
        x = a / d
        x2 = a * a / (d * d)
        x3 = a * a * a / (d * d * d)
        omx3 = (d - a) / d * (1 + x + x2)
        # -ln(1 - x³): log1p keeps its digits where x³ is small, the product form where 1 - x³ is.
        ri = -rmk * (x3 < T(1) / 2 ? log1p(-x3) : log(omx3))
        r[i] = ri
        w[i] = ri^2 * (3 * rmk * x2 / omx3) / n
    end
    return r, w
end

"""
    mura_knowles_radial(n, r_mk) -> (r, w)

The `n` Mura–Knowles nodes and weights, in new vectors of type `float(typeof(r_mk))`;
see [`mura_knowles_radial!`](@ref).
"""
function mura_knowles_radial(n::Integer, r_mk)
    T = float(typeof(r_mk))
    return mura_knowles_radial!(Vector{T}(undef, n), Vector{T}(undef, n), n, r_mk)
end

"""
    AtomicGridSpec(nradial, lebedev_order; pruning = nothing)

The size of an atomic grid: `nradial` Mura–Knowles shells, each with a Lebedev rule of
`lebedev_order` points. With a [`PruningScheme`](@ref) as `pruning`, `lebedev_order` is the full rule
and each shell gets the rule the scheme assigns to its radius; an `ArgumentError` is thrown when the
scheme needs a rule size that has no table.
"""
struct AtomicGridSpec
    nradial::Int
    lebedev_order::Int
    pruning::Union{Nothing, PruningScheme}
end

function AtomicGridSpec(nradial::Integer, lebedev_order::Integer; pruning::Union{Nothing, PruningScheme} = nothing)
    isnothing(pruning) || check_pruning(pruning, lebedev_order)
    return AtomicGridSpec(Int(nradial), Int(lebedev_order), pruning)
end

"""
    grid_level_spec(level) -> AtomicGridSpec

The atomic grid of a level 0–4: (50, 110), (75, 302), (99, 302), (150, 302) and (250, 302)
radial shells and Lebedev points. Any other level throws an `ArgumentError`.
"""
function grid_level_spec(level::Integer)
    level == 0 && return AtomicGridSpec(50, 110)
    level == 1 && return AtomicGridSpec(75, 302)
    level == 2 && return AtomicGridSpec(99, 302)
    level == 3 && return AtomicGridSpec(150, 302)
    level == 4 && return AtomicGridSpec(250, 302)
    throw(ArgumentError(@msg("dft: grid level $level is not defined; the levels are 0, 1, 2, 3 and 4")))
end
