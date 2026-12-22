# The exposed areas of a union of spheres and their first and second derivatives: the geometric part of a surface term of the
# solvation energy, `Σ_k σ_k A_k`.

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
    atoms = firstindex(mol.atoms) - 1
    for (i, (a, r, s)) in enumerate(zip(mol.atoms, radii, σ))
        a.ghost && continue
        R, center = T(r), SVector{3, T}(a.position)
        _set_factors!(ws, _find_near!(ws, center, R, i, mol, radii), radii)
        c = 4 * T(π) * R^2 * T(BOHR2_TO_ANGSTROM2) * T(s)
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
    end
    return G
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
