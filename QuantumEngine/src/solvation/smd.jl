# The SMD solvation model but for its electrostatics: the exposed areas of a union of spheres with their first and second
# derivatives, the radii and surface tensions of the model, and its surface term `Σ_k σ_k A_k`.

const BOHR2_TO_ANGSTROM2 = BOHR_TO_ANGSTROM^2

# Throws unless `radii` holds one finite, positive radius per atom that is not a ghost.
function _check_spheres(mol::Molecule, radii::AbstractVector)
    n = length(mol.atoms)
    length(radii) == n || throw(DimensionMismatch(@msg("solvation: $(length(radii)) radii for $(n) atoms")))
    for (a, r) in zip(mol.atoms, radii)
        a.ghost || _check_radius(r)
    end
    return nothing
end

# Sets the hard switching function `F` of the points `R (x, y, z)` of a sphere at the origin to 0 where they lie
# inside the sphere of radius `Rj` at `d`: |R u − d|² < Rj² − margin, which is linear in `u`. One vector per
# coordinate, so that the loop is vectorized.
function _cover!(F::Vector{T}, x::AbstractVector{T}, y::AbstractVector{T}, z::AbstractVector{T}, R::T, d::SVector{3, T}, Rj::T) where {T}
    t = (R^2 + sum(abs2, d) - Rj^2 + _cover_margin(Rj)) / 2R
    for k in eachindex(F, x, y, z)
        F[k] = ifelse(x[k] * d[1] + y[k] * d[2] + z[k] * d[3] > t, zero(T), F[k])
    end
    return nothing
end

"""
    surface_areas(mol::Molecule{T}, radii::AbstractVector, order::Integer; switching = :none) -> Vector{T}

The area, in Å², of each atom's sphere that lies outside the spheres of the other atoms, by the Lebedev rule of
`order` points per sphere. `radii` holds one radius per atom in bohr; a ghost atom has no sphere and the
area 0. `switching` is `:none`, a point inside another sphere is left out, or `:iswig`, the points are
switched off smoothly as in [`build_cavity`](@ref). Throws a `DimensionMismatch` for a number of radii other
than the number of atoms, and an `ArgumentError` for another order or word and for a radius that is not
finite and positive.
"""
function surface_areas(mol::Molecule{T}, radii::AbstractVector, order::Integer; switching::Symbol = :none) where {T <: AbstractFloat}
    _check_spheres(mol, radii)
    _check_grid(order, switching)
    unit, w = lebedev_rule(order, T)
    x, y, z = unit[1, :], unit[2, :], unit[3, :]
    smooth = switching === :iswig
    width = T(GAUSSIAN_WIDTHS[order])
    areas = zeros(T, length(radii))
    F = Vector{T}(undef, length(w))
    for (i, (a, r)) in enumerate(zip(mol.atoms, radii))
        a.ghost && continue
        R = T(r)
        fill!(F, one(T))
        for (j, (b, rj)) in enumerate(zip(mol.atoms, radii))
            (j == i || b.ghost) && continue
            d, Rj = b.position - a.position, T(rj)
            if smooth
                for k in eachindex(F)
                    ζ = width / (R * sqrt(4 * T(π) * w[k]))
                    F[k] *= _outside(ζ, Rj, sqrt(sum(abs2, R * SVector{3, T}(unit[1, k], unit[2, k], unit[3, k]) - d)))
                end
            elseif sum(abs2, d) < (R + Rj)^2
                _cover!(F, x, y, z, R, d, Rj)
            end
        end
        areas[i] = 4 * T(π) * R^2 * dot(w, F) * T(BOHR2_TO_ANGSTROM2)
    end
    return areas
end

"""
    AreaWorkspace{T}
    AreaWorkspace(order::Integer, natom::Integer, T) -> AreaWorkspace{T}

The Lebedev rule of `order` points in type `T` and the scratch of [`surface_area_gradient!`](@ref) and
[`surface_area_hessian!`](@ref) for `natom` atoms. Throws an `ArgumentError` for an order without a cavity grid.
"""
struct AreaWorkspace{T <: AbstractFloat}
    unit::Matrix{T}
    w::Vector{T}
    widths::Vector{T}   # of each point: its Gaussian exponent on the unit sphere
    reach::Vector{T}    # and `ERF_ONE` of its widths
    # Of one sphere, the pairs of a point `k` and a sphere that covers it in part: those of `k` end at `stop[k]`.
    stop::Vector{Int}
    near::Vector{Int}   # the atom of the sphere
    r2::Vector{T}       # the squared distance of the point to its center
    zeta::Vector{T}     # the exponent of the point
    factor::Vector{T}   # the factor of the sphere in the point's switching function
    slope::Vector{T}    # and its derivative along the distance, over the distance
end

function AreaWorkspace(order::Integer, natom::Integer, ::Type{T}) where {T <: AbstractFloat}
    _check_grid(order, :iswig)
    unit, w = lebedev_rule(order, T)
    widths = T(GAUSSIAN_WIDTHS[order]) ./ sqrt.(4 * T(π) .* w)
    n = order * natom
    return AreaWorkspace{T}(
        unit, w, widths, ERF_ONE ./ widths, zeros(Int, order), zeros(Int, n), zeros(T, n), zeros(T, n), zeros(T, n), zeros(T, n)
    )
end

_unit_point(ws::AreaWorkspace{T}, k::Int) where {T} = SVector{3, T}(ws.unit[1, k], ws.unit[2, k], ws.unit[3, k])

# Lists in `ws` the pairs of sphere `i`, of radius `R` at `center`, and returns their number. Further than `ws.reach`
# (times `R`) from a sphere's surface its factor is 0 or 1, and a point that one sphere covers fully has no pairs.
function _find_near!(ws::AreaWorkspace{T}, center::SVector{3, T}, R::T, i::Int, mol::Molecule, radii::AbstractVector) where {T}
    n, Rinv = 0, inv(R)
    for k in eachindex(ws.widths, ws.reach, ws.stop)
        p, h, start = center + R * _unit_point(ws, k), R * ws.reach[k], n
        for (j, (b, rj)) in enumerate(zip(mol.atoms, radii))
            (j == i || b.ghost) && continue
            r2, Rj = sum(abs2, p - b.position), T(rj)
            r2 < (Rj + h)^2 || continue
            if Rj > h && r2 <= (Rj - h)^2
                n = start
                break
            end
            n += 1
            ws.near[n] = j
            ws.r2[n] = r2
            ws.zeta[n] = ws.widths[k] * Rinv
        end
        ws.stop[k] = n
    end
    return n
end

# The factors of the first `n` pairs of `ws`. A loop of its own, without the unpredictable branches of the search.
function _set_factors!(ws::AreaWorkspace{T}, n::Int, radii::AbstractVector) where {T}
    o = firstindex(radii) - 1
    for m in 1:n
        r = sqrt(ws.r2[m])
        ws.factor[m], slope = _outside_slope(ws.zeta[m], T(radii[o + ws.near[m]]), r)
        # A point on the center of a sphere, where the factor is flat.
        ws.slope[m] = iszero(r) ? zero(T) : slope / r
    end
    return nothing
end

function _product_without(f::Vector{T}, range::UnitRange{Int}, m::Int) where {T}
    x = one(T)
    for l in range
        x *= ifelse(l == m, one(T), f[l])
    end
    return x
end

"""
    surface_area_gradient!(G::AbstractMatrix, σ::AbstractVector, mol::Molecule, radii::AbstractVector, ws::AreaWorkspace) -> G

Add to row `a`, column `k` of the `natom × 3` matrix `G` the derivative of `Σ_i σ_i A_i` with respect to
coordinate `k` of atom `a` (bohr) at fixed `σ`, for the areas `A` of
[`surface_areas`](@ref)`(mol, radii, order; switching = :iswig)`, with an [`AreaWorkspace`](@ref) of that
order. The hard areas have no gradient: they change only by jumps. Throws as `surface_areas` does, and a
`DimensionMismatch` for a `σ`, `G` or `ws` of another number of atoms.
"""
function surface_area_gradient!(G::AbstractMatrix, σ::AbstractVector, mol::Molecule{T}, radii::AbstractVector, ws::AreaWorkspace{T}) where {T <: AbstractFloat}
    _check_spheres(mol, radii)
    n, nws = length(mol.atoms), length(ws.near) ÷ length(ws.w)
    length(σ) == n && size(G) == (n, 3) && nws == n ||
        throw(DimensionMismatch(@msg("solvation: $(length(σ)) surface tensions, a G of $(size(G, 1))×$(size(G, 2)) and a workspace of $(nws) atoms for $(n) atoms")))
    for (i, s) in enumerate(σ)
        _add_area_gradient!(G, i, T(s), mol, radii, ws)
    end
    return G
end

# Adds `s` times the derivatives of the area of sphere `i`.
function _add_area_gradient!(G::AbstractMatrix, i::Int, s::T, mol::Molecule, radii::AbstractVector, ws::AreaWorkspace{T}) where {T}
    atoms = firstindex(mol.atoms) - 1
    a = mol.atoms[atoms + i]
    a.ghost && return nothing
    R, center = T(radii[firstindex(radii) - 1 + i]), SVector{3, T}(a.position)
    _set_factors!(ws, _find_near!(ws, center, R, i, mol, radii), radii)
    c = 4 * T(π) * R^2 * T(BOHR2_TO_ANGSTROM2) * s
    own, start = zero(SVector{3, T}), 1
    for k in eachindex(ws.w, ws.stop)
        pairs = start:ws.stop[k]
        start = ws.stop[k] + 1
        isempty(pairs) && continue
        p = center + R * _unit_point(ws, k)
        for m in pairs
            j = ws.near[m]
            x = (c * ws.w[k] * _product_without(ws.factor, pairs, m) * ws.slope[m]) * (p - mol.atoms[atoms + j].position)
            own += x
            _add_row!(G, j, -x)
        end
    end
    _add_row!(G, i, own)
    return nothing
end

# The product of the factors `range` but `m` and `l`.
function _product_without(f::Vector{T}, range::UnitRange{Int}, m::Int, l::Int) where {T}
    x = one(T)
    for k in range
        x *= ifelse(k == m || k == l, one(T), f[k])
    end
    return x
end

"""
    surface_area_hessian!(H::AbstractMatrix, σ::AbstractVector, mol::Molecule, radii::AbstractVector, ws::AreaWorkspace) -> H

Add to the `3natom × 3natom` matrix `H` the second derivatives of `Σ_i σ_i A_i` with respect to the coordinates
`3(a − 1) + k` (axis `k` of atom `a`, bohr) at fixed `σ`: the derivative of [`surface_area_gradient!`](@ref), with its
arguments. Throws as that does, and a `DimensionMismatch` for an `H` of another size.
"""
function surface_area_hessian!(H::AbstractMatrix, σ::AbstractVector, mol::Molecule{T}, radii::AbstractVector, ws::AreaWorkspace{T}) where {T <: AbstractFloat}
    _check_spheres(mol, radii)
    n, nws = length(mol.atoms), length(ws.near) ÷ length(ws.w)
    length(σ) == n && size(H) == (3n, 3n) && nws == n ||
        throw(DimensionMismatch(@msg("solvation: $(length(σ)) surface tensions, an H of $(size(H, 1))×$(size(H, 2)) and a workspace of $(nws) atoms for $(n) atoms")))
    atoms, centers = firstindex(mol.atoms) - 1, firstindex(radii) - 1
    # The derivatives of the factor of pair `m` along the point `p`, which moves with its atom.
    derivatives(m, p) = _factor_derivatives(ws.zeta[m], T(radii[centers + ws.near[m]]), p - SVector{3, T}(mol.atoms[atoms + ws.near[m]].position))
    for (i, (a, r, s)) in enumerate(zip(mol.atoms, radii, σ))
        a.ghost && continue
        R, center = T(r), SVector{3, T}(a.position)
        _set_factors!(ws, _find_near!(ws, center, R, i, mol, radii), radii)
        start = 1
        for k in eachindex(ws.w, ws.stop)
            pairs = start:ws.stop[k]
            start = ws.stop[k] + 1
            isempty(pairs) && continue
            p = center + R * _unit_point(ws, k)
            c = 4 * T(π) * R^2 * T(BOHR2_TO_ANGSTROM2) * T(s) * ws.w[k]
            for m in pairs
                _, g, h = derivatives(m, p)
                _add_pair!(H, i, ws.near[m], c * _product_without(ws.factor, pairs, m), h)
                for l in pairs
                    l == m && continue
                    x = c * _product_without(ws.factor, pairs, m, l)
                    B = g * derivatives(l, p)[2]'
                    _add_block!(H, i, i, x, B)
                    _add_block!(H, i, ws.near[l], -x, B)
                    _add_block!(H, ws.near[m], i, -x, B)
                    _add_block!(H, ws.near[m], ws.near[l], x, B)
                end
            end
        end
    end
    return H
end

# The parameters of the SMD model: A. V. Marenich, C. J. Cramer and D. G. Truhlar, J. Phys. Chem. B 113, 6378 (2009),
# doi:10.1021/jp810292n, called M below, and part III of its supporting information, called MS.

# The Coulomb radii in Å of the elements M fits (M Table 3, p. 6385), by atomic number; that of oxygen is
# `_smd_oxygen_radius`.
const SMD_RADII = ((1, 1.2), (6, 1.85), (7, 1.89), (9, 1.73), (14, 2.47), (15, 2.12), (16, 2.49), (17, 2.38), (35, 3.06))

# The radius of an element that neither M nor Bondi lists, in Å (M p. 6384, and p. 6382 for the surface).
const SMD_DEFAULT_RADIUS = 2.0

# The radius in Å that is added to the van der Waals radii for the solvent-accessible surface (M p. 6382).
const SMD_SOLVENT_RADIUS = 0.4

# The Coulomb radius of oxygen in Å in a solvent of hydrogen-bond acidity `alpha` (M eq 16, p. 6384).
_smd_oxygen_radius(alpha::Float64) = alpha >= 0.43 ? 1.52 : 1.52 + 1.8 * (0.43 - alpha)

function _smd_radius(Z::Int, alpha::Float64)
    Z == 8 && return _smd_oxygen_radius(alpha)
    for (z, r) in SMD_RADII
        z == Z && return r
    end
    return _bondi_or_default(Z)
end

"""
    smd_has_radius(Z::Integer) -> Bool

Whether the SMD model or Bondi's table has a radius for the element of atomic number `Z`; any other has the default radius of
the model, 2 Å, in [`smd_radii`](@ref) and [`smd_surface_term`](@ref). A run from an input file names such elements in a warning.
"""
smd_has_radius(Z::Integer) = any(==(Z), map(first, SMD_RADII)) || !isnothing(element(Int(Z)).bondi_radius)

function _bondi_or_default(Z::Int)
    r = element(Z).bondi_radius
    return isnothing(r) ? SMD_DEFAULT_RADIUS : r
end

# The surface tension parameters of atoms and of pairs of atoms in cal mol⁻¹ Å⁻² (M Table 4, p. 6385): the value for water,
# then the factors of the refractive index, the acidity and the basicity of any other solvent (M eq 8). `NC3` is "N, C(3)".
const SMD_TENSIONS = (
    H = (48.69, 0.0, 0.0, 0.0),
    C = (129.74, 58.1, 48.1, 32.87),
    HC = (-60.77, -36.37, 0.0, 0.0),
    CC = (-72.95, -62.05, 0.0, 0.0),
    O = (0.0, -17.56, 193.06, -43.79),
    HO = (0.0, -19.39, 0.0, 0.0),
    OC = (68.69, -15.7, 95.99, 0.0),
    OO = (0.0, 0.0, 0.0, -128.16),
    N = (0.0, 32.62, 0.0, 0.0),
    CN = (0.0, -99.76, 152.2, 0.0),
    NC = (-48.22, 0.0, -41.0, 0.0),
    NC3 = (84.1, 0.0, 0.0, 0.0),
    ON = (121.98, 0.0, 0.0, 79.13),
    F = (38.18, 0.0, 0.0, 0.0),
    Cl = (9.82, -24.31, 0.0, 0.0),
    Br = (-8.72, -35.42, 0.0, 0.0),
    S = (-9.1, -33.17, 0.0, 0.0),
    OP = (68.85, 0.0, 0.0, 0.0),
    Si = (0.0, -18.04, 0.0, 0.0),
)
const _SMDParameters = NamedTuple{keys(SMD_TENSIONS), NTuple{length(SMD_TENSIONS), Float64}}

# The factors of γ, φ², ψ² and β² in the molecular surface tension, in cal mol⁻¹ Å⁻² (M Table 5, p. 6385, and eq 9).
const SMD_MOLECULAR = (gamma = 0.35, phi2 = -4.19, psi2 = -6.68, beta2 = 0.0)

# The distances `r` and widths `Δr` in Å of the switching function of each pair (MS, the table on p. S4) in the surface
# tensions, and those of a carbon with a neighbor of each atomic number in the "N, C" term. A pair not listed has none.
const SMD_PAIRS = (
    HC = (1.55, 0.3), HO = (1.55, 0.3), CC = (1.84, 0.3), CN = (1.84, 0.3), NC = (1.84, 0.3), NC3 = (1.225, 0.065),
    OC = (1.33, 0.1), ON = (1.5, 0.3), OO = (1.8, 0.3), OP = (2.1, 0.3),
)
const SMD_CARBON_PAIRS = (
    (1, (1.55, 0.3)), (6, (1.84, 0.3)), (7, (1.84, 0.3)), (8, (1.84, 0.3)), (9, (1.84, 0.3)), (15, (2.2, 0.3)), (16, (2.2, 0.3)),
    (17, (2.1, 0.3)), (35, (2.3, 0.3)), (53, (2.6, 0.3)),
)

# The largest `r + Δr` of the pairs: further apart, two atoms do not change each other's surface tension.
const SMD_REACH = 2.9

# The points per sphere of the accessible surface.
const SMD_AREA_ORDER = 770

const CAL_TO_HARTREE = inv(1000 * HARTREE_TO_KCAL)

"""
    smd_radii(mol::Molecule, solvent::Solvent) -> Vector{Float64}

The Coulomb radius in bohr of each atom of `mol` in the SMD model of `solvent`, which the C-PCM cavity takes without a
scale: the fitted radii of H, C, N, O, F, Si, P, S, Cl and Br, that of O larger in a solvent of hydrogen-bond acidity below
0.43; Bondi's van der Waals radius for another element, and 2 Å where Bondi lists none ([`smd_has_radius`](@ref)). A ghost atom has
radius 0.
"""
smd_radii(mol::Molecule, solvent::Solvent) = _smd_radii(mol, solvent.alpha)

_smd_radii(mol::Molecule, alpha::Float64) = _per_atom(a -> a.ghost ? 0.0 : _smd_radius(a.Z, alpha) * ANGSTROM_TO_BOHR, Float64, mol)

# `f` of each atom, counted from 1 whatever the axes of `mol.atoms`.
function _per_atom(f::F, ::Type{T}, mol::Molecule) where {F, T}
    x = T[]
    for a in mol.atoms
        push!(x, f(a))
    end
    return x
end

# The parameters of `solvent`: water has its own, and no molecular surface tension.
_is_water(solvent::Solvent) = solvent.name === :water
_smd_parameters(solvent::Solvent) =
    _is_water(solvent) ? map(first, SMD_TENSIONS) : map(t -> t[2] * solvent.n + t[3] * solvent.alpha + t[4] * solvent.beta, SMD_TENSIONS)

function _smd_molecular_tension(s::Solvent)
    _is_water(s) && return 0.0
    m = SMD_MOLECULAR
    return m.gamma * s.gamma + m.phi2 * s.phi^2 + m.psi2 * s.psi^2 + m.beta2 * s.beta^2
end

"""
    SMDSurface

The surface term `G_CDS = Σ_k (σ_k + σ_M) A_k` of the SMD model for one molecule, made by [`smd_surface_term`](@ref):

- `energy`: `G_CDS` in Ha;
- `tensions`: `σ_k` of each atom, in cal mol⁻¹ Å⁻²; a ghost atom has 0;
- `molecular`: the molecular surface tension `σ_M`, in cal mol⁻¹ Å⁻², 0 in water;
- `areas`: the solvent-accessible area `A_k` of each atom in Å².

The other fields are the molecule and the scratch of the derivatives, so one `SMDSurface` serves one task at a time.
"""
struct SMDSurface
    energy::Float64
    tensions::Vector{Float64}
    molecular::Float64
    areas::Vector{Float64}
    mol::Molecule{Float64, Vector{Atom{Float64}}}
    radii::Vector{Float64}                  # of the accessible surface, bohr
    weights::Vector{Float64}                # σ_k + σ_M in Ha Å⁻²
    parameters::_SMDParameters
    numbers::Vector{Int}                    # the atomic numbers, 0 for a ghost
    centers::Vector{SVector{3, Float64}}    # the positions in Å
    # The atoms within `SMD_REACH` of atom `k`: `near[start[k]:(start[k + 1] - 1)]`.
    start::Vector{Int}
    near::Vector{Int}
    ws::AreaWorkspace{Float64}
    depends::Vector{Int}                    # the atoms the tension of one atom depends on
    slopes::Matrix{Float64}                 # the derivatives of the area of one atom
end

# The place of an atom along which a surface tension is differentiated: `nothing` for its value, else series in the
# displacements of atom `a`, and with six variables in those of `b` too.
struct _Along{N, K}
    a::Int
    b::Int
end

_place(x::SVector{3, Float64}, ::Int, ::Nothing) = Tuple(x)
function _place(x::SVector{3, Float64}, j::Int, s::_Along{3, K}) where {K}
    N, order, a = Val(3), Val(K), Float64(j == s.a)
    return variable(N, order, Val(1), x[1], a), variable(N, order, Val(2), x[2], a), variable(N, order, Val(3), x[3], a)
end
function _place(x::SVector{3, Float64}, j::Int, s::_Along{6, K}) where {K}
    N, order, a, b = Val(6), Val(K), Float64(j == s.a), Float64(j == s.b)
    return variable(N, order, Val(1), x[1], a) + variable(N, order, Val(4), 0.0, b),
        variable(N, order, Val(2), x[2], a) + variable(N, order, Val(5), 0.0, b),
        variable(N, order, Val(3), x[3], a) + variable(N, order, Val(6), 0.0, b)
end

function _distance2(centers::Vector{SVector{3, Float64}}, k::Int, j::Int, s)
    d = map(-, _place(centers[k], k, s), _place(centers[j], j, s))
    return d[1] * d[1] + d[2] * d[2] + d[3] * d[3]
end

# The switching function `exp(Δr/(R − Δr − r))`, 0 from `R = r + Δr` on (MS p. S3); it is taken as 0 below exp(−80).
function _cutoff_tanh(R, (r, Δr)::NTuple{2, Float64})
    80 * (r + Δr - value(R)) > Δr || return 0.0 * R
    return exp(Δr / (R - (Δr + r)))
end

_near(t::SMDSurface, k::Int) = _near(t.start, k)
_near(start::Vector{Int}, k::Int) = start[k]:(start[k + 1] - 1)

# The molecule as the surface tensions see it.
const _SMDAtoms = @NamedTuple{numbers::Vector{Int}, centers::Vector{SVector{3, Float64}}, start::Vector{Int}, near::Vector{Int}}
_atoms(t::SMDSurface) = _SMDAtoms((t.numbers, t.centers, t.start, t.near))

# The sum of the switching functions of atom `k` with the atoms of number `Z`.
function _pair_sum(m::_SMDAtoms, k::Int, Z::Int, pair::NTuple{2, Float64}, s)
    x = _distance2(m.centers, k, k, s)  # zero, with zero derivatives
    for i in _near(m.start, k)
        j = m.near[i]
        m.numbers[j] == Z || continue
        x += _cutoff_tanh(sqrt(_distance2(m.centers, k, j, s)), pair)
    end
    return x
end

# The sum over the neighbors but `k` of the carbon `c`.
function _carbon_sum(m::_SMDAtoms, c::Int, k::Int, s)
    x = _distance2(m.centers, c, c, s)
    for i in _near(m.start, c)
        j = m.near[i]
        j == k && continue
        for (Z, pair) in SMD_CARBON_PAIRS
            Z == m.numbers[j] && (x += _cutoff_tanh(sqrt(_distance2(m.centers, c, j, s)), pair))
        end
    end
    return x
end

# The "N, C" term of the nitrogen `k` without its parameter.
function _nitrogen_sum(m::_SMDAtoms, k::Int, s)
    x = _distance2(m.centers, k, k, s)
    for i in _near(m.start, k)
        c = m.near[i]
        m.numbers[c] == 6 || continue
        x += _cutoff_tanh(sqrt(_distance2(m.centers, k, c, s)), SMD_PAIRS.NC) * _carbon_sum(m, c, k, s)^2
    end
    # Its derivatives vanish with it, while the series of a power is singular at 0.
    return value(x) > 1.0e-60 ? x^1.3 : 0.0 * x
end

# The surface tension of atom `k` (MS pp. S2 and S3), and its series along `s`.
function _surface_tension(m::_SMDAtoms, p::_SMDParameters, k::Int, s)
    Z = m.numbers[k]
    sum(z, pair) = _pair_sum(m, k, z, pair, s)
    Z == 1 && return p.H + p.HC * sum(6, SMD_PAIRS.HC) + p.HO * sum(8, SMD_PAIRS.HO)
    Z == 6 && return p.C + p.CC * sum(6, SMD_PAIRS.CC) + p.CN * sum(7, SMD_PAIRS.CN)^2
    Z == 7 && return p.N + p.NC * _nitrogen_sum(m, k, s) + p.NC3 * sum(6, SMD_PAIRS.NC3)
    Z == 8 && return p.O + p.OC * sum(6, SMD_PAIRS.OC) + p.ON * sum(7, SMD_PAIRS.ON) + p.OO * sum(8, SMD_PAIRS.OO) + p.OP * sum(15, SMD_PAIRS.OP)
    own = Z == 9 ? p.F : Z == 14 ? p.Si : Z == 16 ? p.S : Z == 17 ? p.Cl : Z == 35 ? p.Br : 0.0
    return own + _distance2(m.centers, k, k, s)
end

function _smd_atoms(mol::Molecule)
    numbers = _per_atom(a -> a.ghost ? 0 : a.Z, Int, mol)
    centers = _per_atom(a -> a.position * BOHR_TO_ANGSTROM, SVector{3, Float64}, mol)
    start, near = [1], Int[]
    for k in eachindex(centers, numbers)
        for j in eachindex(centers, numbers)
            (j == k || iszero(numbers[j]) || iszero(numbers[k])) && continue
            sum(abs2, centers[j] - centers[k]) < SMD_REACH^2 && push!(near, j)
        end
        push!(start, length(near) + 1)
    end
    return _SMDAtoms((numbers, centers, start, near))
end

"""
    smd_surface_tensions(mol::Molecule, solvent::Solvent) -> Vector{Float64}

The surface tension `σ_k` of each atom of `mol` in the SMD model of `solvent`, in cal mol⁻¹ Å⁻², without the molecular one.
It depends on the atomic numbers and distances of the atoms around `k`; that of an element other than H, C, N, O, F, Si, S,
Cl and Br, and that of a ghost atom, is 0. The solvent named `:water` has parameters of its own; any other takes them from its
refractive index, acidity and basicity.
"""
function smd_surface_tensions(mol::Molecule, solvent::Solvent)
    m, p = _smd_atoms(mol), _smd_parameters(solvent)
    return _surface_tensions(m, p)
end

_surface_tensions(m::_SMDAtoms, p::_SMDParameters) = Float64[_surface_tension(m, p, k, nothing) for k in eachindex(m.numbers)]

"""
    smd_surface_term(mol::Molecule, solvent::Solvent; solvent_radius = 0.4 Å) -> SMDSurface

The surface term of the SMD solvation energy of `mol` in `solvent` (cavity formation, dispersion and the structure of the
solvent around the solute): `Σ_k (σ_k + σ_M) A_k`, with the surface tensions `σ_k` of [`smd_surface_tensions`](@ref), the
molecular one `σ_M` of the solvent, 0 for water, and the areas `A_k` of [`surface_areas`](@ref) with `switching = :iswig` and
$(SMD_AREA_ORDER) points per sphere, on Bondi's van der Waals radii (2 Å where Bondi lists none) plus `solvent_radius` in
bohr. Throws an `ArgumentError` for a `solvent_radius` that is negative or not finite.
"""
function smd_surface_term(mol::Molecule, solvent::Solvent; solvent_radius::Real = SMD_SOLVENT_RADIUS * ANGSTROM_TO_BOHR)
    0 <= solvent_radius < Inf ||
        throw(ArgumentError(@msg("solvation: the solvent radius must be finite and not negative, got $(Float64(solvent_radius))")))
    mol64 = _molecule64(mol)
    n = length(mol64.atoms)
    radii = Float64[a.ghost ? 0.0 : _bondi_or_default(a.Z) * ANGSTROM_TO_BOHR + solvent_radius for a in mol64.atoms]
    m, p = _smd_atoms(mol64), _smd_parameters(solvent)
    tensions, molecular = _surface_tensions(m, p), _smd_molecular_tension(solvent)
    areas = surface_areas(mol64, radii, SMD_AREA_ORDER; switching = :iswig)
    weights = (tensions .+ molecular) .* CAL_TO_HARTREE
    return SMDSurface(
        dot(weights, areas), tensions, molecular, areas, mol64, radii, weights, p, m.numbers, m.centers, m.start, m.near,
        AreaWorkspace(SMD_AREA_ORDER, n, Float64), zeros(Int, n), zeros(n, 3)
    )
end

_molecule64(mol::Molecule{Float64, Vector{Atom{Float64}}}) = mol
function _molecule64(mol::Molecule)
    atoms = Atom{Float64}[]
    for a in mol.atoms
        push!(atoms, Atom{Float64}(a.Z, a.symbol, a.position, a.ghost, a.mass))
    end
    charges = PointCharge{Float64}[PointCharge{Float64}(c.charge, c.position) for c in mol.point_charges]
    return Molecule(atoms; mol.charge, mol.multiplicity, point_charges = charges)
end

# Lists in `t.depends` the atoms on whose positions the surface tension of atom `k` depends, and returns their number, 0
# for a constant one.
function _find_depends!(t::SMDSurface, k::Int)
    Z = t.numbers[k]
    (Z == 1 || Z == 6 || Z == 7 || Z == 8) || return 0
    t.depends[1] = k
    n = 1
    for i in _near(t, k)
        n = _add_new!(t.depends, n, t.near[i])
        Z == 7 && t.numbers[t.near[i]] == 6 || continue
        for l in _near(t, t.near[i])
            n = _add_new!(t.depends, n, t.near[l])
        end
    end
    return n
end

function _add_new!(list::Vector{Int}, n::Int, j::Int)
    for i in 1:n
        list[i] == j && return n
    end
    list[n + 1] = j
    return n + 1
end

_first3(w::Taylor{3}) = SVector(coefficient(w, (1, 0, 0)), coefficient(w, (0, 1, 0)), coefficient(w, (0, 0, 1)))

"""
    smd_surface_gradient!(G::AbstractMatrix, t::SMDSurface) -> G

Add to row `a`, column `k` of the `natom × 3` matrix `G` the derivative of `t.energy` with respect to coordinate `k` of
atom `a`, in Ha/bohr, that of the surface tensions included. Throws a `DimensionMismatch` for another size of `G`. Allocates
nothing.
"""
function smd_surface_gradient!(G::AbstractMatrix, t::SMDSurface)
    surface_area_gradient!(G, t.weights, t.mol, t.radii, t.ws)
    m = _atoms(t)
    for k in eachindex(t.areas)
        c = CAL_TO_HARTREE * BOHR_TO_ANGSTROM * t.areas[k]
        for i in 1:_find_depends!(t, k)
            a = t.depends[i]
            _add_row!(G, a, c * _first3(_surface_tension(m, t.parameters, k, _Along{3, 1}(a, 0))))
        end
    end
    return G
end

_second3(w::Taylor{3, 2}) = SMatrix{3, 3}(
    2 * coefficient(w, (2, 0, 0)), coefficient(w, (1, 1, 0)), coefficient(w, (1, 0, 1)),
    coefficient(w, (1, 1, 0)), 2 * coefficient(w, (0, 2, 0)), coefficient(w, (0, 1, 1)),
    coefficient(w, (1, 0, 1)), coefficient(w, (0, 1, 1)), 2 * coefficient(w, (0, 0, 2)),
)
_mixed3(w::Taylor{6, 2}) = SMatrix{3, 3}(
    coefficient(w, (1, 0, 0, 1, 0, 0)), coefficient(w, (0, 1, 0, 1, 0, 0)), coefficient(w, (0, 0, 1, 1, 0, 0)),
    coefficient(w, (1, 0, 0, 0, 1, 0)), coefficient(w, (0, 1, 0, 0, 1, 0)), coefficient(w, (0, 0, 1, 0, 1, 0)),
    coefficient(w, (1, 0, 0, 0, 0, 1)), coefficient(w, (0, 1, 0, 0, 0, 1)), coefficient(w, (0, 0, 1, 0, 0, 1)),
)

"""
    smd_surface_hessian!(H::AbstractMatrix, t::SMDSurface) -> H

Add to the `3natom × 3natom` matrix `H` the second derivatives of `t.energy` with respect to the coordinates
`3(a − 1) + k` (axis `k` of atom `a`), in Ha/bohr²: the derivative of [`smd_surface_gradient!`](@ref). Throws a
`DimensionMismatch` for another size of `H`. Allocates nothing.
"""
function smd_surface_hessian!(H::AbstractMatrix, t::SMDSurface)
    surface_area_hessian!(H, t.weights, t.mol, t.radii, t.ws)
    m = _atoms(t)
    for k in eachindex(t.areas)
        n = _find_depends!(t, k)
        iszero(n) && continue
        fill!(t.slopes, 0.0)
        _add_area_gradient!(t.slopes, k, CAL_TO_HARTREE * BOHR_TO_ANGSTROM, t.mol, t.radii, t.ws)
        c = CAL_TO_HARTREE * BOHR_TO_ANGSTROM^2 * t.areas[k]
        for i in 1:n
            a = t.depends[i]
            w = _surface_tension(m, t.parameters, k, _Along{3, 2}(a, 0))
            _add_block!(H, a, a, c, _second3(w))
            g = _first3(w)
            for b in axes(t.slopes, 1)
                h = g * SVector(t.slopes[b, 1], t.slopes[b, 2], t.slopes[b, 3])'
                _add_block!(H, a, b, 1.0, h)
                _add_block!(H, b, a, 1.0, h')
            end
            for j in (i + 1):n
                b = t.depends[j]
                h = _mixed3(_surface_tension(m, t.parameters, k, _Along{6, 2}(a, b)))
                _add_block!(H, a, b, c, h)
                _add_block!(H, b, a, c, h')
            end
        end
    end
    return H
end
