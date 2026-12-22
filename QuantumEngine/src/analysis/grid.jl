# Regular grids around a molecule, and the blocks of points an evaluation works on.

"""
    CubeGrid{T}(origin, step, n)
    CubeGrid(origin, step, n)

A regular grid with axes along x, y and z: the first point `origin` and the spacing `step` of each axis
(3-vectors, bohr) and the numbers of points `n` (3 integers). A field on the grid is a vector in the
order of a Gaussian cube file, x slowest and z fastest: the point `(ix, iy, iz)`, counted from 0, is
entry `(ix n[2] + iy) n[3] + iz + 1`, and [`gridpoint`](@ref) gives its position. `length` is the number
of points. Throws an `ArgumentError` for an origin that is not finite, a spacing that is not finite and
positive, fewer than one point along an axis, or 2^62 points or more.
"""
struct CubeGrid{T <: AbstractFloat}
    origin::SVector{3, T}
    step::SVector{3, T}
    n::NTuple{3, Int}
    function CubeGrid{T}(origin, step, n) where {T}
        g = new{T}(origin, step, n)
        all(isfinite, g.origin) || throw(ArgumentError("analysis: the origin of a grid must be finite"))
        for k in 1:3
            (isfinite(g.step[k]) && g.step[k] > 0) ||
                throw(ArgumentError(@msg("analysis: the spacing of a grid must be finite and positive, got $(Float64(g.step[k])) along axis $k")))
            g.n[k] >= 1 || throw(ArgumentError(@msg("analysis: a grid needs at least one point along each axis, got $(g.n[k]) along axis $k")))
        end
        _countable(g.n) || throw(ArgumentError(@msg("analysis: a grid of $(g.n[1]) × $(g.n[2]) × $(g.n[3]) points is too large to index")))
        return g
    end
end

CubeGrid(origin::AbstractVector, step::AbstractVector, n) =
    CubeGrid{float(promote_type(eltype(origin), eltype(step)))}(origin, step, n)

# Whether the number of points of `n` positive axis lengths is below 2^62, so that it is an `Int`.
_countable(n::NTuple{3, Int}) = Float64(n[1]) * Float64(n[2]) * Float64(n[3]) < 2.0^62

Base.length(g::CubeGrid) = prod(g.n)

# The point with the zero-based indices `(ix, iy, iz)`.
_point(g::CubeGrid{T}, ix::Int, iy::Int, iz::Int) where {T} = g.origin + SVector{3, T}(ix, iy, iz) .* g.step

# The zero-based indices along x, y and z of point `i`, and the number of the point `x`.
function _grid_indices(n::NTuple{3, Int}, i::Int)
    ixy, iz = divrem(i - 1, n[3])
    ix, iy = divrem(ixy, n[2])
    return SVector(ix, iy, iz)
end
_grid_number(n::NTuple{3, Int}, x::SVector{3, Int}) = (x[1] * n[2] + x[2]) * n[3] + x[3] + 1

"""
    gridpoint(g::CubeGrid, i::Integer) -> SVector

The position (bohr) of point `i` of `g`, `1 ≤ i ≤ length(g)`, z fastest. Throws an `ArgumentError` for
an `i` outside the grid.
"""
function gridpoint(g::CubeGrid, i::Integer)
    1 <= i <= length(g) || throw(ArgumentError(@msg("analysis: point $i is outside the grid of $(length(g)) points")))
    return _point(g, _grid_indices(g.n, Int(i))...)
end

# The corners of the box of all atoms of `mol`, ghosts included, widened by `margin` on every side.
function _box(mol::Molecule{T}, margin::Real) where {T}
    isempty(mol.atoms) && throw(ArgumentError("analysis: a grid needs a molecule with at least one atom"))
    (isfinite(margin) && margin >= 0) ||
        throw(ArgumentError(@msg("analysis: the margin of a grid must be finite and not negative, got $(Float64(margin))")))
    lo = first(mol.atoms).position
    hi = lo
    for a in mol.atoms
        lo = min.(lo, a.position)
        hi = max.(hi, a.position)
    end
    return lo .- T(margin), hi .+ T(margin)
end

"""
    cube_grid(mol::Molecule; resolution, margin = 4.5) -> CubeGrid
    cube_grid(mol::Molecule, n::NTuple{3, Int}; margin = 5.0) -> CubeGrid

The grid over the box of the atoms of `mol` (ghosts included), widened by `margin` bohr on every side;
its first point is the lower corner. The first method takes the spacing `resolution` (bohr) on every
axis and `ceil(extent / resolution)` points, so the last point is less than one spacing inside the upper
corner. The second takes the numbers of points, at least 2 per axis, and the spacing
`extent / (n - 1)`, so the last point is the upper corner. Throws an `ArgumentError` for a molecule
without atoms, a spacing that is not finite and positive, a negative margin and an axis of 2^31 points
or more.
"""
function cube_grid(mol::Molecule{T}; resolution::Real, margin::Real = 4.5) where {T}
    h = T(resolution)
    (isfinite(h) && h > 0) || throw(ArgumentError(@msg("analysis: the resolution of a grid must be finite and positive, got $(Float64(h))")))
    lo, hi = _box(mol, margin)
    x = ceil.((hi - lo) ./ h)
    maximum(x) < 2.0^31 || throw(ArgumentError(@msg("analysis: a resolution of $(Float64(h)) bohr gives $(Float64(maximum(x))) points along an axis")))
    return CubeGrid{T}(lo, SVector(h, h, h), (Int(x[1]), Int(x[2]), Int(x[3])))
end

function cube_grid(mol::Molecule{T}, n::NTuple{3, Int}; margin::Real = 5.0) where {T}
    minimum(n) >= 2 || throw(ArgumentError(@msg("analysis: a grid between two corners needs at least 2 points along each axis, got $(n[1]) × $(n[2]) × $(n[3])")))
    lo, hi = _box(mol, margin)
    return CubeGrid{T}(lo, (hi - lo) ./ SVector{3, T}(n[1] - 1, n[2] - 1, n[3] - 1), n)
end

# The most points of one block.
const BLOCK_POINTS = 256
# The points of a block of a grid along x, y and z: a compact brick has a small bounding sphere, which
# few shells reach.
const BRICK = (4, 8, 8)

# The number of points and of blocks of a grid or of a `3 × n` matrix of points.
_npoints(g::CubeGrid) = length(g)
_npoints(X::AbstractMatrix) = size(X, 2)
_nblocks(g::CubeGrid) = cld(g.n[1], BRICK[1]) * cld(g.n[2], BRICK[2]) * cld(g.n[3], BRICK[3])
_nblocks(X::AbstractMatrix) = cld(size(X, 2), BLOCK_POINTS)

# Point `i` at `r` into column `p` of a block. The position is checked in the type of the block, where a
# finite `Float64` can overflow: one that is not finite would make the bounding sphere of the block, and so its
# screening, meaningless.
function _set_point!(points::Matrix{T}, index::Vector{Int}, p::Int, i::Int, r) where {T}
    x, y, z = T(r[1]), T(r[2]), T(r[3])
    (isfinite(x) && isfinite(y) && isfinite(z)) || throw(ArgumentError(@msg("analysis: point $i is not finite")))
    points[1, p] = x
    points[2, p] = y
    points[3, p] = z
    index[p] = i
    return nothing
end

# The positions of the points of block `k` into the columns of `points` and their numbers into `index`;
# returns how many there are.
function _fill_block!(points::Matrix{T}, index::Vector{Int}, g::CubeGrid, k::Int) where {T}
    nx, ny, nz = g.n
    bxy, bz = divrem(k - 1, cld(nz, BRICK[3]))
    bx, by = divrem(bxy, cld(ny, BRICK[2]))
    x0, y0, z0 = bx * BRICK[1], by * BRICK[2], bz * BRICK[3]
    m = 0
    for ix in x0:(min(x0 + BRICK[1], nx) - 1), iy in y0:(min(y0 + BRICK[2], ny) - 1), iz in z0:(min(z0 + BRICK[3], nz) - 1)
        m += 1
        _set_point!(points, index, m, _grid_number(g.n, SVector(ix, iy, iz)), _point(g, ix, iy, iz))
    end
    return m
end

function _fill_block!(points::Matrix{T}, index::Vector{Int}, X::AbstractMatrix, k::Int) where {T}
    lo = (k - 1) * BLOCK_POINTS
    m = min(BLOCK_POINTS, size(X, 2) - lo)
    o1 = first(axes(X, 1)) - 1
    o2 = first(axes(X, 2)) - 1
    for p in 1:m
        q = o2 + lo + p
        _set_point!(points, index, p, lo + p, (X[o1 + 1, q], X[o1 + 2, q], X[o1 + 3, q]))
    end
    return m
end
