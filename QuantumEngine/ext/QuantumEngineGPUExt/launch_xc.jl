# The exchange-correlation term on a device: the constructor, the two passes over the grid and their kernels. Included
# in `Launch`.

# The orbitals of the first `nstored` blocks are evaluated here, once.
function device_xc(backend::Backend, h::DeviceBasis{T}, b::DeviceBlocks, points::Matrix{T}, nao::Int, tau::Bool, nstored::Int) where {T}
    D, C, Φ, Pb, X, B, S, M = map(n -> buffer(backend, T, n), _buffer_lengths(size(points, 2), b, tau))
    stored = [buffer(backend, T, _orbital_length(b.blocks[ib])) for ib in 1:nstored]
    arrays = [block_arrays(ib <= nstored ? stored[ib] : Φ, Pb, X, B, M, _rows(k.nφ), k.n, tau ? 4 : 1) for (ib, k) in enumerate(b.blocks)]
    dev = DeviceXC(
        backend, upload(backend, h), upload(backend, b), upload(backend, points), allocate(backend, T, nao, nao), allocate(backend, T, nao, nao),
        D, C, Φ, Pb, X, B, S, M, stored, arrays, tau,
    )
    for ib in 1:nstored
        device_aos(dev.basis, dev.stored[ib], dev.blocks, ib, dev.points, 1, _rows(b.blocks[ib].nφ))
    end
    return dev
end

# The arrays of a block of `n` points with `m` rows, whose orbitals are at the front of `Φ`.
block_arrays(Φ, Pb, X, B, M, m::Int, n::Int, layers::Int) = BlockArrays(
    front(Φ, (m, n, 4)), front(Φ, (m, n * layers)), front(Pb, (m, m)), front(X, (m, n, layers)), front(X, (m, n * layers)),
    front(B, (m, n, layers)), front(B, (m, n * layers)), front(M, (m, m)),
)

# The arrays of the block `ib`, with its orbitals in `Φ`: stored, or after the launch of their evaluation.
function block_orbitals(dev::DeviceXC, ib::Int)
    ib <= length(dev.stored) || device_aos(dev.basis, dev.Φ, dev.blocks, ib, dev.points, 1, _rows(dev.blocks.blocks[ib].nφ))
    return dev.arrays[ib]
end

start_xc(backend::Backend, h::DeviceBasis{T}, b::DeviceBlocks, points::Matrix{T}, nao::Int, host::Vector{Matrix{T}}, tau::Bool, nstored::Int) where {T} =
    DeviceTask{T}(device_xc(backend, h, b, points, nao, tau, nstored), host)

@kernel function gather_kernel!(Pb, i0, nφ, @Const(P), @Const(idx))
    i, j = @index(Global, NTuple)
    _gather_item!(Pb, i, j, P, idx, i0, nφ)
end

@kernel function density_kernel!(S, m, tau, @Const(Φ), @Const(X))
    k, p = @index(Global, NTuple)
    _density_item!(S, k, p, Φ, X, m, tau)
end

@kernel function density_sum_kernel!(D, o, p0, nslices, @Const(S))
    c, p = @index(Global, NTuple)
    _density_sum_item!(D, o, c, p0 + p, S, p, nslices)
end

@kernel function b_kernel!(B, o, p0, tau, @Const(Φ), @Const(C))
    μ, p = @index(Global, NTuple)
    _b_item!(B, μ, p, Φ, C, o, p0 + p, tau)
end

@kernel function tile_kernel!(S, m, n, w, @Const(Φ), @Const(B))
    k, s = @index(Global, NTuple)
    _tile_item!(S, k, s, Φ, B, m, n, w)
end

@kernel function slice_kernel!(M, nslices, @Const(S))
    i, j = @index(Global, NTuple)
    _slice_item!(M, i, j, S, nslices)
end

@kernel function scatter_kernel!(V, i0, @Const(M), @Const(idx))
    i, j = @index(Global, NTuple)
    _scatter_item!(V, i, j, M, idx, i0)
end

# `M = Φ Bᵀ` for `m × n` matrices, `m` a multiple of `TILE`, with room for the slices in the buffer `S`.
function tile_product(backend::Backend, M, S, Φ, B)
    m, n = size(Φ)
    w = max(cld(n, SLICES), 1)
    nslices = cld(n, w)
    slices = front(S, (m, m, nslices))
    launch(tile_kernel!, backend, ((m ÷ TILE)^2, nslices), slices, m, n, w, Φ, B)
    launch(slice_kernel!, backend, (m, m), M, nslices, slices)
    return nothing
end

# The densities of the `n` points after `p0` into the rows after `o` of `D`, from `Φ` and `X` with `m` rows, with room for the slices in the buffer `S`.
function point_density(backend::Backend, D, S, o::Int, p0::Int, m::Int, n::Int, tau::Bool, Φ, X)
    nslices = cld(m, DENSITY_SLICE)
    slices = front(S, (5, nslices, n))
    launch(density_kernel!, backend, (nslices, n), slices, m, tau, Φ, X)
    launch(density_sum_kernel!, backend, (5, n), D, o, p0, nslices, slices)
    return nothing
end

# Spin 0 is the closed shell, whose rows are those of a single spin; 1 and 2 are α and β, in one matrix of ten rows.
spin_rows(spin::Int) = iszero(spin) ? 5 : 10
spin_offset(spin::Int) = spin == 2 ? 5 : 0

function DFT.device_density(dev::DeviceXC, P::Matrix, spin::Int, tau::Bool)
    copyto!(dev.P, P)
    D = front(dev.D, (spin_rows(spin), size(dev.points, 2)))
    for (ib, b) in enumerate(dev.blocks.blocks)
        m = _rows(b.nφ)
        a = block_orbitals(dev, ib)
        launch(gather_kernel!, dev.backend, (m, m), a.Pb, b.i0, b.nφ, dev.P, dev.blocks.idx)
        m > 0 && mul!(a.X2, a.Pb, a.Φ2)
        point_density(dev.backend, D, dev.S, spin_offset(spin), b.p0, m, b.n, tau, a.Φ, a.X)
    end
    return nothing
end

function DFT.device_potential(dev::DeviceXC{T}, V::Matrix, spin::Int, tau::Bool) where {T}
    fill!(dev.V, zero(T))
    C = front(dev.C, (spin_rows(spin), size(dev.points, 2)))
    for (ib, b) in enumerate(dev.blocks.blocks)
        b.nφ > 0 || continue
        a = block_orbitals(dev, ib)
        launch(b_kernel!, dev.backend, (_rows(b.nφ), b.n), a.B, spin_offset(spin), b.p0, tau, a.Φ, C)
        tile_product(dev.backend, a.M, dev.S, a.Φ2, a.B2)
        launch(scatter_kernel!, dev.backend, (b.nφ, b.nφ), dev.V, b.i0, a.M, dev.blocks.idx)
    end
    copyto!(V, dev.V)
    return nothing
end

# The phases and the host matrices are those of `DFT.XCPoints`.
function Integrals.device_work(dev::DeviceXC{T}, host::Vector{Matrix{T}}, phase::Int) where {T}
    closed = isodd(phase)
    spins = closed ? (0:0) : (1:2)
    dims = (spin_rows(first(spins)), size(dev.points, 2))
    if phase <= 2
        for s in spins
            device_density(dev, host[max(s, 1)], s, dev.tau)
        end
        copyto!(host[closed ? 3 : 4], front(dev.D, dims))
    else
        copyto!(front(dev.C, dims), host[closed ? 5 : 6])
        for s in spins
            device_potential(dev, host[6 + max(s, 1)], s, dev.tau)
        end
    end
    synchronize(dev.backend)
    return nothing
end
