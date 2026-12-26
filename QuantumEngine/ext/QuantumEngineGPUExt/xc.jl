# The exchange-correlation term on a device: its state, the checks before it is made and the work of one item. The
# functional itself runs on the host. `Launch` holds what touches the device.

# The points of a block of the exchange-correlation term. On an NVIDIA GeForce RTX 4070 (`bench/gpu_gate.jl`, PBE, 6-31G, Float64) tetraglycine takes
# 175 ms with 2048 and 192 ms with 4096, benzene 32 ms with both.
const XC_BLOCK = 2048
# The points of a block of the density on grids.
const DEVICE_BLOCK = 4096
# `Φ Bᵀ` is formed in tiles of `TILE × TILE` entries and at most `SLICES` slices of the points, one item each.
const TILE = 3
const SLICES = 64
# ρ and its derivatives at a point are summed in slices of `DENSITY_SLICE` rows, one item each, and the slices then. With one item per point a
# block has too few items for a card: 44 ms against 13 ms for tetraglycine in 6-31G on an NVIDIA GeForce RTX 4070 (Float64), where 4 to 32 rows
# differ by 13 % at most.
const DENSITY_SLICE = 8

# The rows of the arrays of a block with `nφ` functions: the next multiple of `TILE`, the rows after `nφ` being zero.
_rows(nφ::Int) = cld(nφ, TILE) * TILE

"""
    BlockArrays

The arrays of one block as fronts of the buffers of a `DeviceXC`, made once: a front is an array of its own on the host, so making it in every evaluation
would allocate. `Φ`, `X` and `B` have a layer for each derivative; `Φ2`, `X2` and `B2` are the same numbers as the two factors of a matrix product.
"""
struct BlockArrays{A <: AbstractArray{<:AbstractFloat, 3}, M <: AbstractMatrix{<:AbstractFloat}}
    Φ::A
    Φ2::M
    Pb::M
    X::A
    X2::M
    B::A
    B2::M
    M::M
end

"""
    DeviceXC

The arrays of the exchange-correlation term on a device: the basis, the blocks and the `points` of the grid, the density
matrix `P`, the potential `V`, the densities `D` and the coefficients `C` of all points (`5 nspin × npts` at the front of
a buffer for two spins), and the buffers of one block: the orbitals `Φ` and their gradient, the density matrix `Pb`,
`X = Pb Φ`, `B`, the slices `S` of the density and of `M = Φ Bᵀ`, and `M`. With `tau`, `X` and `B` have a layer for each layer of `Φ`.
`stored` holds the orbitals and their gradient of the first blocks, one buffer each, which every evaluation reads; those of the
other blocks are formed in `Φ` whenever a pass needs them. `arrays` has the `BlockArrays` of each block.
"""
struct DeviceXC{T, K <: Backend, DB <: DeviceBasis{T}, DL <: DeviceBlocks, M <: AbstractMatrix{T}, F <: AbstractVector{T}, A <: BlockArrays}
    backend::K
    basis::DB
    blocks::DL
    points::M
    P::M
    V::M
    D::F
    C::F
    Φ::F
    Pb::F
    X::F
    B::F
    S::F
    M::F
    stored::Vector{F}
    arrays::Vector{A}
    tau::Bool
end

# The lengths of the buffers `D`, `C`, `Φ`, `Pb`, `X`, `B`, `S`, `M` of a `DeviceXC`.
function _buffer_lengths(npts::Int, blocks::DeviceBlocks, tau::Bool)
    m, n = _rows(blocks.max_nφ), blocks.max_n
    layers = tau ? 4 : 1
    return (10 * npts, 10 * npts, 4 * m * n, m * m, layers * m * n, layers * m * n, max(m * m * SLICES, 5 * cld(m, DENSITY_SLICE) * n), m * m)
end

# The device memory of a `DeviceXC` whose basis and blocks are `h` and `b` on the host, without stored orbitals.
function _xc_bytes(::Type{T}, npts::Int, nao::Int, h::DeviceBasis, b::DeviceBlocks, tau::Bool) where {T}
    reals = 3 * npts + 2 * nao^2 + sum(_buffer_lengths(npts, b, tau)) + length(h.center) + 4 * length(h.alpha) + length(h.norm)
    ints = length(h.l) + length(h.prim_start) + length(h.lxyz) + length(h.comp_start) +
        length(b.shell) + length(b.row) + length(b.idx)
    return reals * sizeof(T) + ints * sizeof(Int32)
end

# The numbers of the orbitals of a block with their gradient.
_orbital_length(b::DeviceBlock) = 4 * _rows(b.nφ) * b.n

# How many blocks, from the first on, have orbitals that fit into `bytes` together.
function _stored_blocks(::Type{T}, blocks::DeviceBlocks, bytes::Int) where {T}
    k = 0
    for b in blocks.blocks
        bytes -= _orbital_length(b) * sizeof(T)
        bytes < 0 && break
        k += 1
    end
    return k
end

function DFT.xc_device(
        backend::Backend, grid::MolecularGrid{S}, bs::BasisSet{T}, host::Vector{Matrix{S}};
        tau::Bool = false, device_memory_limit_bytes::Integer = 2^31, max_points::Integer = max(XC_BLOCK, grid.max_batch)
    ) where {S <: AbstractFloat, T <: Real}
    _check_precision(backend, _has_float64(backend), T)
    S === T || throw(ArgumentError(@msg("gpu: the grid is in $(string(S)) but the basis set in $(string(T)); a device needs one precision")))
    h = _host_basis(bs)
    b = _host_blocks(grid, bs, Int(max_points))
    bytes = _xc_bytes(T, size(grid.points, 2), bs.nao, h, b, tau)
    bytes <= device_memory_limit_bytes ||
        throw(ArgumentError(@msg("gpu: the exchange-correlation term needs $bytes bytes of device memory, above device_memory_limit_bytes = $(Int(device_memory_limit_bytes))")))
    nao, points = bs.nao, grid.points
    nstored = _stored_blocks(T, b, Int(device_memory_limit_bytes) - bytes)
    return _start_device(() -> Launch.start_xc(backend, h, b, points, nao, host, tau, nstored), T)
end

# The work of one item; `o` is 0 for the first spin of `D` and `C` and 5 for the second, `m` the rows of a block.

# The density matrix of a block, zero in the rows and columns after `nφ`.
@inline function _gather_item!(Pb, i, j, P, idx, i0, nφ)
    Pb[i, j] = i <= nφ && j <= nφ ? P[idx[i0 + i], idx[i0 + j]] : zero(eltype(Pb))
    return nothing
end

# The part of ρ, ∇ρ and, with `tau`, τ = ½ Σ_c ∂_cφ · (P ∂_cφ) at the point `p` of a block that comes from the rows of slice `k`.
@inline function _density_item!(S, k, p, Φ, X, m, tau)
    s = gx = gy = gz = t = zero(eltype(S))
    for μ in ((k - 1) * DENSITY_SLICE + 1):min(k * DENSITY_SLICE, m)
        x = X[μ, p, 1]
        s += Φ[μ, p, 1] * x
        gx += Φ[μ, p, 2] * x
        gy += Φ[μ, p, 3] * x
        gz += Φ[μ, p, 4] * x
        if tau
            t += Φ[μ, p, 2] * X[μ, p, 2] + Φ[μ, p, 3] * X[μ, p, 3] + Φ[μ, p, 4] * X[μ, p, 4]
        end
    end
    S[1, k, p] = s
    S[2, k, p] = 2 * gx
    S[3, k, p] = 2 * gy
    S[4, k, p] = 2 * gz
    S[5, k, p] = t / 2
    return nothing
end

# Those parts added in their order, the entry `c` of the spin with the offset `o` at the point `p` of a block, point `q` of the grid.
@inline function _density_sum_item!(D, o, c, q, S, p, nslices)
    x = zero(eltype(D))
    for k in 1:nslices
        x += S[c, k, p]
    end
    D[o + c, q] = x
    return nothing
end

# `B = a φ + c · ∇φ` and, with `tau`, the layers `t ∂_cφ`, for the coefficients `a, c, t` of the point `q`.
@inline function _b_item!(B, μ, p, Φ, C, o, q, tau)
    B[μ, p, 1] = C[o + 1, q] * Φ[μ, p, 1] + C[o + 2, q] * Φ[μ, p, 2] + C[o + 3, q] * Φ[μ, p, 3] + C[o + 4, q] * Φ[μ, p, 4]
    if tau
        for k in 2:4
            B[μ, p, k] = C[o + 5, q] * Φ[μ, p, k]
        end
    end
    return nothing
end

@inline _column(A, i0, p) = ntuple(i -> A[i0 + i, p], Val(TILE))
@inline _add_products(acc::NTuple{N}, a::NTuple{TILE}, b::NTuple{TILE}) where {N} =
    ntuple(k -> muladd(a[(k - 1) % TILE + 1], b[(k - 1) ÷ TILE + 1], acc[k]), Val(N))

# The tile `k` (column by column of the `m ÷ TILE` tiles per side) of `Φ Bᵀ`, summed over the columns of slice `s`, each of
# `w` columns and the last one shorter.
@inline function _tile_item!(S, k, s, Φ, B, m, n, w)
    side = m ÷ TILE
    i0 = ((k - 1) % side) * TILE
    j0 = ((k - 1) ÷ side) * TILE
    acc = ntuple(_ -> zero(eltype(S)), Val(TILE * TILE))
    for p in ((s - 1) * w + 1):min(s * w, n)
        acc = _add_products(acc, _column(Φ, i0, p), _column(B, j0, p))
    end
    for e in 1:(TILE * TILE)
        S[i0 + (e - 1) % TILE + 1, j0 + (e - 1) ÷ TILE + 1, s] = acc[e]
    end
    return nothing
end

# The slices added in their order.
@inline function _slice_item!(M, i, j, S, nslices)
    x = zero(eltype(M))
    for s in 1:nslices
        x += S[i, j, s]
    end
    M[i, j] = x
    return nothing
end

@inline function _scatter_item!(V, i, j, M, idx, i0)
    V[idx[i0 + i], idx[i0 + j]] += M[i, j] + M[j, i]
    return nothing
end
