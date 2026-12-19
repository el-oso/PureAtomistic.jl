# Pruned atomic grids: a smaller Lebedev rule on the radial shells near the nucleus and far out,
# where the density is nearly spherical, and the full rule in the valence region.

# The sizes of the Lebedev rules NWChem indexes its angular grids by (`xc_leb_nrd2acc`, NWChem 7.3.1,
# ECL-2.0). The NWChem schedule is stated in these indices: "one index below the full rule" is the
# next smaller size in this list.
const NWCHEM_LEBEDEV = (
    38, 50, 74, 86, 110, 146, 170, 194, 230, 266, 302, 350, 434, 590, 770, 974, 1202, 1454, 1730,
    2030, 2354, 2702, 3074, 3470, 3890, 4334, 4802, 5294, 5810,
)

# NWChem's Bragg-Slater radii in angstrom for Z = 1-36 (`BSrad` of `grid_atom_type_info.F`) and its
# angstrom-to-bohr factor (`cang2au` of `util_params.fh`). The pruning radii are fractions of these.
const NWCHEM_BRAGG_SLATER = (
    0.35, 0.35, 1.45, 1.05, 0.85, 0.70, 0.65, 0.60, 0.50, 0.50,
    1.80, 1.50, 1.25, 1.10, 1.00, 1.00, 1.00, 1.00, 2.20, 1.80,
    1.60, 1.40, 1.35, 1.40, 1.40, 1.40, 1.35, 1.35, 1.35, 1.35,
    1.30, 1.25, 1.15, 1.15, 1.15, 1.15,
)
const NWCHEM_ANGSTROM_TO_BOHR = 1.8897259878858

"""
    PruningScheme

The angular rule of each radial shell of an atomic grid as a function of the shell's radius, the
element and the full rule. `cuts` is a 3-tuple of 4-tuples: the radii `(r₁, r₂, r₃, r₄)` in units of the atom's
Bragg–Slater radius for the elements Z ≤ 2, 3 ≤ Z ≤ 10 and Z ≥ 11. [`nwchem_default`](@ref) is
the one scheme defined; build a grid with it through `AtomicGridSpec(n, order; pruning)`.
"""
struct PruningScheme
    name::Symbol
    cuts::NTuple{3, NTuple{4, Float64}}
end

"""
    nwchem_default() -> PruningScheme

The pruning of NWChem 7.3.1's default grids (`grid_list.F`, ECL-2.0). With the full rule at index
`n` of NWChem's list of Lebedev sizes (38, 50, 74, 86, 110, 146, 170, 194, 230, 266, 302, 350, 434,
590, ...), a shell at radius `r` gets the rule of index 2 (50 points) for `r < r₁`, of index 4 (86
points) for `r₁ ≤ r < r₂`, of index `max(n - 1, 4)` for `r₂ ≤ r < r₃`, the full rule for
`r₃ ≤ r < r₄` and index `max(n - 1, 1)` beyond `r₄`; a full rule of index 2 uses index 1 for
`r < r₁` and `r ≥ r₄`, and index 1 is never pruned. The radii are `(0.25, 0.5, 1.0, 4.5)`
(Z ≤ 2), `(0.1667, 0.5, 0.9, 3.5)` (3 ≤ Z ≤ 10) and `(0.1, 0.4, 0.8, 2.5)` (Z ≥ 11) times NWChem's
own Bragg–Slater radius of the element (0.35 Å for H, 0.70 Å for C, 0.60 Å for O, ...; Z = 1 to 36),
which is not [`BRAGG_SLATER`](@ref), the radial scale of the Mura–Knowles nodes. The radii
`(r₁, …, r₄)` are the decimal values above in double precision. NWChem's exception for atoms with an
effective core potential (the full rule for `r₁ ≤ r < r₂`) is not modeled. The grid built from it
needs a table rule for every size it uses (see [`lebedev_orders`](@ref)).
"""
function nwchem_default()
    return PruningScheme(:nwchem_default, ((0.25, 0.5, 1.0, 4.5), (0.1667, 0.5, 0.9, 3.5), (0.1, 0.4, 0.8, 2.5)))
end

function _nwchem_index(parent::Integer)
    i = findfirst(==(parent), NWCHEM_LEBEDEV)
    isnothing(i) && throw(ArgumentError(@msg("dft: pruning has no schedule for a Lebedev rule of $parent points; the sizes are $(join(NWCHEM_LEBEDEV, ", "))")))
    return i
end

"""
    pruned_order(scheme, Z, r, parent) -> Int

The number of points of the Lebedev rule of the shell at radius `r` (bohr) of an atom of atomic
number `Z` whose full rule has `parent` points. Throws an `ArgumentError` when `parent` is not one of
the sizes the scheme is defined for.
"""
function pruned_order(scheme::PruningScheme, Z::Integer, r::Real, parent::Integer)
    top = _nwchem_index(parent)
    1 <= Z <= length(NWCHEM_BRAGG_SLATER) || throw(ArgumentError(@msg("dft: pruning has no Bragg-Slater radius for element $Z; it is defined for Z = 1 to $(length(NWCHEM_BRAGG_SLATER))")))
    cuts = scheme.cuts[Z < 3 ? 1 : Z < 11 ? 2 : 3]
    R = NWCHEM_BRAGG_SLATER[Z] * NWCHEM_ANGSTROM_TO_BOHR
    idx = if top == 1
        1
    elseif top == 2
        (r < cuts[1] * R || r >= cuts[4] * R) ? 1 : 2
    elseif r < cuts[1] * R
        2
    elseif r < cuts[2] * R
        4
    elseif r < cuts[3] * R
        max(top - 1, 4)
    elseif r < cuts[4] * R
        top
    else
        max(top - 1, 1)
    end
    return NWCHEM_LEBEDEV[idx]
end

# The sizes of every rule `scheme` can assign when the full rule has `parent` points.
function _pruning_orders(::PruningScheme, parent::Integer)
    top = _nwchem_index(parent)
    top == 1 && return Int[NWCHEM_LEBEDEV[1]]
    top == 2 && return Int[NWCHEM_LEBEDEV[1], NWCHEM_LEBEDEV[2]]
    return Int[NWCHEM_LEBEDEV[2], NWCHEM_LEBEDEV[4], NWCHEM_LEBEDEV[max(top - 1, 4)], NWCHEM_LEBEDEV[top], NWCHEM_LEBEDEV[max(top - 1, 1)]]
end

# Throws a `dft:` ArgumentError unless every rule the scheme can use with `parent` has a table.
function check_pruning(scheme::PruningScheme, parent::Integer)
    for order in _pruning_orders(scheme, parent)
        check_lebedev_order(order)
    end
    return nothing
end
