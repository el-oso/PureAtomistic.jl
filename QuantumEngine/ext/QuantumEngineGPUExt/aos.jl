# The orbitals on a device: the basis set as flat arrays, the grid as blocks of points with their shells, and the work
# of one item. The functions here run on the host or per item; `Launch` holds those that touch a device.

"""
    DeviceBasis(backend, bs::BasisSet{T})

The shells of `bs` in flat arrays of `backend`. Per shell `s`: the angular momentum `l`, the `center` (a column)
and its primitives `prim_start[s]+1:prim_start[s+1]`. Per primitive: the
exponent `alpha`, the coefficient `coef` with the part of the norm that all components share, `dcoef = -2 alpha coef` and
`ddcoef = -2 alpha dcoef`. Per Cartesian component, `comp_start[l+1]` before those of `l`: the exponents `lxyz` (a column)
and the rest of the norm, `norm`. The constructor touches the device, so only a task calls it (see `Launch`).
"""
struct DeviceBasis{T, I <: AbstractVector{Int32}, J <: AbstractMatrix{Int32}, V <: AbstractVector{T}, M <: AbstractMatrix{T}}
    l::I
    center::M
    prim_start::I
    alpha::V
    coef::V
    dcoef::V
    ddcoef::V
    lxyz::J
    norm::V
    comp_start::I
end

# The arrays of a `DeviceBasis` on the host.
const _HostBasis{T} = DeviceBasis{T, Vector{Int32}, Matrix{Int32}, Vector{T}, Matrix{T}}

# Those arrays for `bs`. The coefficients are formed by the operations of `evaluate_aos!`.
function _host_basis(bs::BasisSet{T}) where {T}
    nshell = length(bs.shells)
    l = Vector{Int32}(undef, nshell)
    center = Matrix{T}(undef, 3, nshell)
    prim_start = zeros(Int32, nshell + 1)
    alpha, coef, dcoef, ddcoef = T[], T[], T[], T[]
    for (s, sh) in enumerate(bs.shells)
        sh.l <= AO_LMAX || throw(ArgumentError(@msg("gpu: shell $s has l = $(sh.l); the orbitals on a device support l ≤ $AO_LMAX")))
        l[s] = sh.l
        for c in 1:3
            center[c, s] = sh.center[c]
        end
        for (a, raw) in zip(sh.exponents, sh.coefficients)
            r = sqrt(2a / T(π))
            q = one(T)
            for _ in 1:sh.l
                q *= 4a
            end
            c = raw * (r * sqrt(r) * sqrt(q))
            push!(alpha, a)
            push!(coef, c)
            push!(dcoef, -2a * c)
            push!(ddcoef, -2a * (-2a * c))
        end
        prim_start[s + 1] = length(alpha)
    end
    comp_start = zeros(Int32, AO_LMAX + 1)
    for k in 1:AO_LMAX
        comp_start[k + 1] = comp_start[k] + ncart(k - 1)
    end
    ncomp = comp_start[AO_LMAX + 1] + ncart(AO_LMAX)
    lxyz = Matrix{Int32}(undef, 3, ncomp)
    norm = Vector{T}(undef, ncomp)
    for k in 0:AO_LMAX, i in 1:ncart(k)
        lx, ly, lz = cartesian_component(k, i)
        j = comp_start[k + 1] + i
        lxyz[1, j] = lx
        lxyz[2, j] = ly
        lxyz[3, j] = lz
        norm[j] = _component_norm(T, lx, ly, lz)
    end
    return DeviceBasis(l, center, prim_start, alpha, coef, dcoef, ddcoef, lxyz, norm, comp_start)
end

# The points `p0+1:p0+n` of the grid with their `nφ` functions, the rows of the block: entries `s0+1:s0+ns` of the shell
# lists and `i0+1:i0+nφ` of the function indices.
struct DeviceBlock
    p0::Int
    n::Int
    s0::Int
    ns::Int
    i0::Int
    nφ::Int
end

"""
    DeviceBlocks(backend, grid::MolecularGrid, bs::BasisSet; max_points)

The points of `grid` in `blocks`, each a run of consecutive batches of the grid with at most `max_points` points, which
must be at least the batch size of the grid. The shells of a block are the union of the lists of its batches, in the
order of the basis. In arrays of `backend`, one block after the other: the `shell`s, the `row` before the first function
of each shell, and the function `idx` of the basis in each row. `max_n` and `max_nφ` are the sizes of the largest block.
The constructor touches the device, so only a task calls it (see `Launch`).
"""
struct DeviceBlocks{I <: AbstractVector{Int32}}
    blocks::Vector{DeviceBlock}
    max_n::Int
    max_nφ::Int
    shell::I
    row::I
    idx::I
end
const _HostBlocks = DeviceBlocks{Vector{Int32}}

# The arrays of a `DeviceBlocks` on the host.
function _host_blocks(grid::MolecularGrid, bs::BasisSet, max_points::Int)
    batches = grid.batches
    longest = maximum(length, batches; init = 0)
    max_points >= longest ||
        throw(ArgumentError(@msg("gpu: a block of $max_points points cannot hold a batch of the grid, which has up to $longest")))
    blocks = DeviceBlock[]
    shell, row, idx = Int32[], Int32[], Int32[]
    used = zeros(Bool, length(bs.shells))
    p0 = 0
    k = 1
    while k <= length(batches)
        n = 0
        fill!(used, false)
        while k <= length(batches) && n + length(batches[k]) <= max_points
            first(batches[k]) == p0 + n + 1 || throw(ArgumentError(@msg("gpu: batch $k of the grid does not follow the one before it")))
            for s in grid.shell_lists[k]
                used[s] = true
            end
            n += length(batches[k])
            k += 1
        end
        s0, i0 = length(shell), length(idx)
        for (s, sh) in enumerate(bs.shells)
            used[s] || continue
            push!(shell, s)
            push!(row, length(idx) - i0)
            for i in 1:ncart(sh.l)
                push!(idx, sh.ao_offset + i)
            end
        end
        push!(blocks, DeviceBlock(p0, n, s0, length(shell) - s0, i0, length(idx) - i0))
        p0 += n
    end
    p0 == size(grid.points, 2) || throw(ArgumentError(@msg("gpu: the batches of the grid cover $p0 of its $(size(grid.points, 2)) points")))
    return DeviceBlocks(blocks, maximum(b -> b.n, blocks; init = 0), maximum(b -> b.nφ, blocks; init = 0), shell, row, idx)
end

# x^(l-2), x^(l-1) and x^l by repeated multiplication, 0 for a negative power, whose factor in a derivative is 0.
@inline function _powers(x::T, l) where {T}
    a = b = zero(T)
    c = one(T)
    for _ in 1:l
        a = b
        b = c
        c *= x
    end
    return a, b, c
end

# Zero in the rows after `nφ`, in every layer of the column `p` of `Φ`.
@inline function _zero_rows!(Φ, p, nφ)
    for k in axes(Φ, 3), μ in (nφ + 1):size(Φ, 1)
        Φ[μ, p, k] = zero(eltype(Φ))
    end
    return nothing
end

# The components of one shell at the point `(x, y, z)` from its center, into the rows `off+1, off+2, …` and column `p` of
# `Φ`: `Φ[:, p, 1]` the values, from `derivatives = 1` on `2:4` the gradient and for 2 also `5:10` the second derivatives
# xx, xy, xz, yy, yz, zz. The primitives are `k1:k2`, the components `c1+1, c1+2, …`. With the radial sums R, S = R'/r and
# U = S'/r, the derivatives are those of `x^lx y^ly z^lz R(r)`.
@inline function _shell_point!(
        Φ, off, p, x::T, y::T, z::T, l, k1, k2, alpha, coef, dcoef, ddcoef, lxyz, norm, c1, derivatives
    ) where {T}
    r2 = x * x + y * y + z * z
    R = S = U = zero(T)
    for k in k1:k2
        e = exp(-alpha[k] * r2)
        R += coef[k] * e
        S += dcoef[k] * e
        U += ddcoef[k] * e
    end
    for i in 1:(((l + 1) * (l + 2)) >> 1)
        lx, ly, lz = lxyz[1, c1 + i], lxyz[2, c1 + i], lxyz[3, c1 + i]
        f = norm[c1 + i]
        x2, x1, x0 = _powers(x, lx)
        y2, y1, y0 = _powers(y, ly)
        z2, z1, z0 = _powers(z, lz)
        Φ[off + i, p, 1] = f * x0 * y0 * z0 * R
        derivatives >= 1 || continue
        # The derivative of each monomial, and the monomial times its coordinate.
        dx, dy, dz = lx * x1, ly * y1, lz * z1
        xp, yp, zp = x0 * x, y0 * y, z0 * z
        Φ[off + i, p, 2] = f * (dx * R + xp * S) * y0 * z0
        Φ[off + i, p, 3] = f * (dy * R + yp * S) * x0 * z0
        Φ[off + i, p, 4] = f * (dz * R + zp * S) * x0 * y0
        derivatives >= 2 || continue
        Φ[off + i, p, 5] = f * (lx * (lx - 1) * x2 * R + (2lx + 1) * x0 * S + xp * x * U) * y0 * z0
        Φ[off + i, p, 6] = f * (dx * dy * R + (dx * yp + xp * dy) * S + xp * yp * U) * z0
        Φ[off + i, p, 7] = f * (dx * dz * R + (dx * zp + xp * dz) * S + xp * zp * U) * y0
        Φ[off + i, p, 8] = f * (ly * (ly - 1) * y2 * R + (2ly + 1) * y0 * S + yp * y * U) * x0 * z0
        Φ[off + i, p, 9] = f * (dy * dz * R + (dy * zp + yp * dz) * S + yp * zp * U) * x0
        Φ[off + i, p, 10] = f * (lz * (lz - 1) * z2 * R + (2lz + 1) * z0 * S + zp * z * U) * x0 * y0
    end
    return nothing
end
