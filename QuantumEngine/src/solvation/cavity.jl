# The cavity of the solute: the union of atomic spheres, covered with Lebedev points.
#
# The smooth cavity is the improved Switching/Gaussian (ISWIG) discretization of A. W. Lange and
# J. M. Herbert, J. Chem. Phys. 133, 244111 (2010), called LH below. Their weights sum to 4π, those
# of `DFT.lebedev_rule` to 1.

# The width ζ of the Gaussian surface charges for each Lebedev order (LH eq. (3.2)): the value at which
# the charges that hold a unit sphere at unit potential sum to 1, computed by
# test/scans/gaussian_widths.jl.
const GAUSSIAN_WIDTHS = Dict{Int, Float64}(
    6 => 4.845708406746,
    14 => 4.8645871433401,
    26 => 4.8547822621992,
    38 => 4.9010581268546,
    50 => 4.8925067329563,
    86 => 4.8974137258096,
    110 => 4.9010106098795,
    146 => 4.8982518739263,
    194 => 4.9033764424896,
    302 => 4.9049808816981,
    350 => 4.868794748324,
    434 => 4.9056734908006,
    590 => 4.9062407135925,
    770 => 4.9065643577917,
)

# A point of the smooth cavity with a switching function below this has no charge.
const MIN_SWITCHING = 1.0e-8

# A point of the hard cavity is covered by a sphere of radius `R` when its squared distance from the center
# is below `R²` by more than this: 1e-8 bohr², or the rounding of the squares where that is larger, as in
# Float32, so that a point on the sphere is not covered.
_cover_margin(R::T) where {T} = max(T(1.0e-8), 8 * eps(T) * R^2)

# The radius of the probe that defines the surface of `radii = :sas`, in Å.
const SAS_PROBE = 1.4

# Throws for an order without a Gaussian width and for an unknown switching word.
function _check_grid(order::Integer, switching::Symbol)
    haskey(GAUSSIAN_WIDTHS, order) ||
        throw(ArgumentError(@msg("solvation: no cavity grid with $(order) points per sphere; the valid orders are $(join(lebedev_orders(), ", "))")))
    switching === :none || switching === :iswig ||
        throw(ArgumentError(@msg("solvation: switching must be :none or :iswig, got :$(switching)")))
    return nothing
end

function _check_radius(r::Real)
    isfinite(r) && r > 0 || throw(ArgumentError(@msg("solvation: a radius must be finite and positive, got $(Float64(r))")))
    return nothing
end

"""
    CavityOptions(; radii = :bondi, scale = 1.2, order = 110, switching = :none, acidity = 0.82)

How [`build_cavity`](@ref) covers a molecule:

- `radii`: `:bondi`, the van der Waals radii of Bondi, and those of Mantina et al. for the main-group
  elements Bondi does not list; `:sas`, the same plus 1.4 Å; `:smd`, the Coulomb radii of the SMD
  model, used as given ([`smd_radii`](@ref)); or a vector of radii in bohr, one per atom, used as given;
- `scale`: the factor of the `:bondi` and `:sas` radii;
- `order`: the number of Lebedev points per sphere, one of
  [`lebedev_orders`](@ref QuantumEngine.DFT.lebedev_orders);
- `switching`: `:none`, points inside another sphere are left out; or `:iswig`, the charges are
  Gaussians that a smooth function switches off as another sphere covers them, so the energy is a
  continuous function of the positions of the atoms;
- `acidity`: Abraham's hydrogen-bond acidity of the solvent, on which the `:smd` radius of oxygen depends; the default
  is that of water.

Throws an `ArgumentError` for another word or order, for a scale or radius that is not finite
and positive, and for an acidity that is negative or not finite.
"""
struct CavityOptions
    radii::Symbol               # `:given` for a vector of radii
    given::Vector{Float64}
    scale::Float64
    order::Int
    switching::Symbol
    acidity::Float64
    function CavityOptions(radii::Symbol, given::Vector{Float64}, scale::Real, order::Integer, switching::Symbol, acidity::Real)
        isfinite(scale) && scale > 0 ||
            throw(ArgumentError(@msg("solvation: the scale of the radii must be finite and positive, got $(Float64(scale))")))
        _check_grid(order, switching)
        radii === :given || radii === :bondi || radii === :sas || radii === :smd ||
            throw(ArgumentError(@msg("solvation: radii must be :bondi, :sas, :smd or a vector of radii in bohr, got :$(radii)")))
        foreach(_check_radius, given)
        0 <= acidity < Inf ||
            throw(ArgumentError(@msg("solvation: the acidity of the solvent must be finite and not negative, got $(Float64(acidity))")))
        return new(radii, given, scale, order, switching, acidity)
    end
end

function CavityOptions(; radii = :bondi, scale::Real = 1.2, order::Integer = 110, switching::Symbol = :none, acidity::Real = WATER.alpha)
    kind, given = _radii_choice(radii)
    return CavityOptions(kind, given, scale, order, switching, acidity)
end

_radii_choice(radii::Symbol) = radii, Float64[]

function _radii_choice(radii::AbstractVector{<:Real})
    given = Float64[]
    for r in radii
        push!(given, r)
    end
    return :given, given
end

"""
    Cavity{T}

The surface of the union of atomic spheres, as `n` points: their positions `points` and the outward
unit vectors `normals` (`3 × n`, bohr), the surface `areas` they stand for (bohr²), and `atom`, the
number of the atom (its place in the molecule, from 1) whose sphere each is on. `radii` holds the
radius of each atom's sphere, 0 for a ghost atom, which has none. For the smooth cavity `zeta` and
`F` hold the exponent of each point's Gaussian charge and its switching function, and `areas`
include `F`; for the hard cavity both are empty. Built by [`build_cavity`](@ref).
"""
struct Cavity{T <: AbstractFloat}
    points::Matrix{T}
    normals::Matrix{T}
    areas::Vector{T}
    atom::Vector{Int}
    radii::Vector{T}
    zeta::Vector{T}
    F::Vector{T}
end

# The van der Waals radius of an element in Å: Bondi's, or that of Mantina et al. where Bondi lists none.
function _vdw_radius(Z::Int)
    e = element(Z)
    r = isnothing(e.bondi_radius) ? e.mantina_radius : e.bondi_radius
    isnothing(r) && throw(
        ArgumentError(
            @msg("solvation: no van der Waals radius is tabulated for $(e.symbol); give one radius per atom with `radii`")
        )
    )
    return r
end

# The sphere radius of each atom in bohr, 0 for a ghost.
function _sphere_radii(mol::Molecule, options::CavityOptions, ::Type{T}) where {T}
    options.radii === :smd && return convert(Vector{T}, _smd_radii(mol, options.acidity))
    n = length(mol.atoms)
    given = options.radii === :given
    given && length(options.given) != n &&
        throw(DimensionMismatch(@msg("solvation: $(length(options.given)) radii for $(n) atoms")))
    probe = options.radii === :sas ? SAS_PROBE : 0.0
    radii = zeros(T, n)
    for (k, a) in enumerate(mol.atoms)
        a.ghost && continue
        radii[k] = given ? options.given[k] : (_vdw_radius(a.Z) + probe) * ANGSTROM_TO_BOHR * options.scale
    end
    return radii
end

# The factor of one sphere of radius `R`, at distance `r` from a point with exponent `ζ`, in the
# point's switching function (LH eq. (3.20)): the fraction of the Gaussian charge outside the sphere.
_outside(ζ::T, R::T, r) where {T} = 1 - (_erf(ζ * (R - r)) + _erf(ζ * (R + r))) / 2

# The switching function of the point `p` on the sphere of atom `i`: 0 or 1 for the hard cavity.
function _exposure(p::SVector{3, T}, i::Int, ζ::T, centers::Vector{SVector{3, T}}, radii::Vector{T}, smooth::Bool) where {T}
    F = one(T)
    for j in eachindex(centers, radii)
        (j == i || iszero(radii[j])) && continue
        r2 = sum(abs2, p - centers[j])
        if smooth
            F *= _outside(ζ, radii[j], sqrt(r2))
            F < T(MIN_SWITCHING) && return zero(T)
        elseif r2 < radii[j]^2 - _cover_margin(radii[j])
            return zero(T)
        end
    end
    return F
end

"""
    build_cavity(mol::Molecule, options::CavityOptions, T = <type of the positions>) -> Cavity{T}

The [`Cavity`](@ref) of `mol` with the spheres and points of `options`. Point `k` of the Lebedev rule
on the sphere of atom `i` stands for the area `4π w_k r_i² F`, where `F` is the switching function:

- `switching = :none`: 1, or 0 for a point inside another sphere, which is left out;
- `switching = :iswig`: `Π_J (1 − ½[erf(ζ_i(R_J − r_iJ)) + erf(ζ_i(R_J + r_iJ))])` over the other
  spheres, with the exponent `ζ_i = ζ/(r_i √(4π w_k))`; points with `F < 1e-8` are left out.

Ghost atoms have no sphere, so a molecule of ghosts has an empty cavity. Throws an `ArgumentError`
for an element without a tabulated `:bondi` or `:sas` radius and a `DimensionMismatch` for a number of given radii other
than the number of atoms.
"""
build_cavity(mol::Molecule{S}, options::CavityOptions) where {S} = build_cavity(mol, options, float(S))

function build_cavity(mol::Molecule, options::CavityOptions, ::Type{T}) where {T <: AbstractFloat}
    radii = _sphere_radii(mol, options, T)
    centers = SVector{3, T}[]
    for a in mol.atoms
        push!(centers, a.position)
    end
    unit, w = lebedev_rule(options.order, T)
    width = T(GAUSSIAN_WIDTHS[options.order])
    smooth = options.switching === :iswig
    points, normals, areas, atom, zeta, Fs = T[], T[], T[], Int[], T[], T[]
    for i in eachindex(centers, radii)
        R = radii[i]
        iszero(R) && continue
        for k in eachindex(w)
            u = SVector{3, T}(unit[1, k], unit[2, k], unit[3, k])
            p = centers[i] + R * u
            ζ = width / (R * sqrt(4 * T(π) * w[k]))
            F = _exposure(p, i, ζ, centers, radii, smooth)
            iszero(F) && continue
            append!(points, p)
            append!(normals, u)
            push!(areas, 4 * T(π) * w[k] * R^2 * F)
            push!(atom, i)
            if smooth
                push!(zeta, ζ)
                push!(Fs, F)
            end
        end
    end
    n = length(atom)
    return Cavity{T}(reshape(points, 3, n), reshape(normals, 3, n), areas, atom, radii, zeta, Fs)
end
