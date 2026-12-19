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

Not exported: with 75 shells and 434 points its energy errors against the unpruned limit grid are up to
2.8e-6 Eh (benzene, non-meta functionals) and 8.2e-6 Eh (TPSS), above the 1e-6 Eh criterion; the
unpruned (75, 434) grid it prunes has the same errors to 0.17e-6 Eh (`docs/src/dft.md`).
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

"""
    ShellPartition(name, runs)

The Lebedev rule of each radial shell of an atomic grid, innermost shell first, stored as one size per
shell. `runs` lists `(size, count)` pairs: `count` consecutive shells with a rule of `size` points.
Build a grid with it through `AtomicGridSpec(n, order; pruning)`, where `n` is the number of shells and
`order` the largest size.
"""
struct ShellPartition
    name::Symbol
    orders::Vector{Int}
end

Base.:(==)(a::ShellPartition, b::ShellPartition) = a.name == b.name && a.orders == b.orders
Base.hash(a::ShellPartition, h::UInt) = hash(a.orders, hash(a.name, h))

function ShellPartition(name::Symbol, runs::Union{Tuple, AbstractVector})
    orders = Int[]
    for (order, count) in runs
        append!(orders, fill(Int(order), Int(count)))
    end
    return ShellPartition(name, orders)
end

# Throws a `dft:` ArgumentError unless every size of the partition has a table and the largest is `parent`.
function check_pruning(p::ShellPartition, parent::Integer)
    for order in unique(p.orders)
        check_lebedev_order(order)
    end
    maximum(p.orders) == parent || throw(ArgumentError(@msg("dft: the shell partition $(p.name) has the largest rule $(maximum(p.orders)), not $parent")))
    return nothing
end

# Throws a `dft:` ArgumentError unless the partition has `nradial` shells.
function check_partition(p::ShellPartition, nradial::Integer)
    length(p.orders) == nradial || throw(ArgumentError(@msg("dft: the shell partition $(p.name) has $(length(p.orders)) shells but the grid has $nradial radial shells")))
    return nothing
end

# Table 1 of Dasgupta & Herbert, J. Comput. Chem. 38, 869 (2017), for the elements whose partition adds
# up to the total number of points printed there: the atomic numbers, their parameter `a` of the
# double-exponential radial grid, and the (rule size, shells) runs, innermost first.
const SGRow = Tuple{Vector{Int}, Vector{Float64}, Vector{Tuple{Int, Int}}}

const SG2_LIKE_ROWS = SGRow[
    ([1], [2.6], [(6, 35), (110, 12), (302, 16), (86, 7), (26, 5)]),
    ([3, 11], [3.2, 3.2], [(6, 35), (110, 12), (302, 17), (86, 7), (50, 4)]),
    ([4, 12], [2.4, 2.4], [(6, 35), (110, 12), (302, 17), (86, 7), (50, 4)]),
    ([5], [2.4], [(6, 35), (110, 12), (302, 17), (146, 7), (26, 4)]),
    ([6], [2.2], [(6, 35), (110, 12), (302, 17), (146, 7), (26, 4)]),
    ([7], [2.2], [(6, 35), (110, 12), (302, 17), (86, 7), (26, 4)]),
    ([8], [2.2], [(6, 30), (110, 14), (302, 18), (146, 8), (50, 5)]),
    ([9], [2.2], [(6, 26), (110, 16), (302, 19), (110, 8), (50, 6)]),
    ([13], [2.5], [(6, 32), (110, 15), (302, 17), (146, 7), (86, 4)]),
    ([15, 16], [2.5, 2.5], [(6, 30), (110, 14), (302, 17), (146, 7), (38, 7)]),
    ([17], [2.5], [(6, 26), (110, 16), (302, 19), (110, 8), (50, 6)]),
]

const SG3_LIKE_ROWS = SGRow[
    ([1], [2.7], [(6, 45), (110, 16), (590, 21), (194, 10), (50, 7)]),
    ([3, 11], [3.0, 3.2], [(6, 46), (110, 16), (590, 22), (146, 9), (50, 6)]),
    ([4, 13], [2.4, 2.6], [(6, 42), (86, 6), (110, 14), (590, 22), (194, 3), (146, 6), (50, 6)]),
    ([5, 14], [2.4, 2.8], [(6, 42), (86, 6), (110, 14), (590, 22), (194, 9), (50, 6)]),
    ([6], [2.4], [(6, 46), (146, 16), (590, 22), (302, 1), (194, 2), (146, 6), (86, 6)]),
    ([7], [2.4], [(6, 40), (110, 18), (590, 24), (146, 11), (50, 6)]),
    ([8], [2.6], [(6, 40), (110, 14), (194, 2), (302, 2), (590, 24), (302, 1), (194, 1), (146, 8), (50, 7)]),
    ([9, 17], [2.1, 2.6], [(6, 35), (110, 17), (194, 4), (590, 25), (194, 2), (110, 8), (50, 8)]),
    ([15, 16], [2.4, 2.4], [(6, 35), (86, 1), (110, 18), (194, 4), (590, 25), (194, 2), (146, 8), (50, 6)]),
]

# The rows of a table by atomic number: (a, runs).
function _sg_table(rows::Vector{SGRow})
    table = Dict{Int, Tuple{Float64, Vector{Tuple{Int, Int}}}}()
    for (zs, as, runs) in rows
        for (z, a) in zip(zs, as)
            table[z] = (a, runs)
        end
    end
    return table
end

const SG2_LIKE_TABLE = _sg_table(SG2_LIKE_ROWS)
const SG3_LIKE_TABLE = _sg_table(SG3_LIKE_ROWS)

# The grid of one element: its partition on the double-exponential radial grid, or, for an element
# without a table row, the unpruned Mura–Knowles grid of `nradial` shells and `parent` points.
function _sg_like(table::Dict{Int, Tuple{Float64, Vector{Tuple{Int, Int}}}}, name::Symbol, nradial::Int, parent::Int, Z::Int)
    haskey(table, Z) || return AtomicGridSpec(nradial, parent)
    a, runs = table[Z]
    return AtomicGridSpec(nradial, parent; pruning = ShellPartition(name, runs), radial = DE2Radial(nradial, a))
end

"""
    sg2_like(Z) -> AtomicGridSpec

The "SG-2-like" atomic grid of the element `Z`: 75 double-exponential radial shells with the angular
partition of Table 1 of Dasgupta & Herbert, J. Comput. Chem. 38, 869 (2017), and its parameter `a`.
The node spacing and index range of the radial grid are not those of the paper (which are not
available) but come from the accuracy rule of `test/scans/de2_radial.jl`, so the grid is not the
published SG-2. An element without a row in the table has the unpruned (75, 302) Mura–Knowles grid.

Not exported: the PBE energy error against the unpruned limit grid is 5.5e-5 Eh for water and 5.2e-3 Eh for
benzene, above the 1e-6 Eh criterion (`docs/src/dft.md`).
"""
sg2_like(Z::Integer) = _sg_like(SG2_LIKE_TABLE, :sg2_like, 75, 302, Int(Z))

"""
    sg3_like(Z) -> AtomicGridSpec

The "SG-3-like" atomic grid of the element `Z`, as [`sg2_like`](@ref) with 99 shells and the SG-3
partitions; an element without a row has the unpruned (99, 590) Mura–Knowles grid.

Not exported: the PBE energy error against the unpruned limit grid is 2.5e-5 Eh for water and 2.6e-3 Eh for
benzene, above the 1e-6 Eh criterion (`docs/src/dft.md`).
"""
sg3_like(Z::Integer) = _sg_like(SG3_LIKE_TABLE, :sg3_like, 99, 590, Int(Z))

"""
    sg2_like_specs() -> Dict{Int, AtomicGridSpec}

[`sg2_like`](@ref) for the elements Z = 1–36, the table `build_grid` takes.
"""
sg2_like_specs() = Dict{Int, AtomicGridSpec}(Z => sg2_like(Z) for Z in 1:36)

"""
    sg3_like_specs() -> Dict{Int, AtomicGridSpec}

[`sg3_like`](@ref) for the elements Z = 1–36, the table `build_grid` takes.
"""
sg3_like_specs() = Dict{Int, AtomicGridSpec}(Z => sg3_like(Z) for Z in 1:36)
