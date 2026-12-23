# The density at any points on a device: the passes over the points and their kernel. Included in `Launch`.

@kernel function fields_kernel!(D, o, p0, m, derivatives, tau, @Const(Φ), @Const(X))
    p = @index(Global)
    _fields_item!(D, o, p0 + p, Φ, X, p, m, derivatives, tau)
end

upload(backend::Backend, As::Tuple{Vararg{Array}}) = map(Base.Fix1(upload, backend), As)

# A copy of `A` at the front of the buffer `B`, waited for as in `upload`.
function refill(backend::Backend, B, A::Array)
    D = front(B, size(A))
    isempty(A) && return D
    GC.@preserve A begin
        copyto!(D, A)
        synchronize(backend)
    end
    return D
end

# Every array on the device of an evaluation whose basis is `h` on the host. The passes share them.
function density_arrays(backend::Backend, h::DeviceBasis{T}, job::_DensityJob{T}, npass::Int, max_points::Int) where {T}
    n = _density_lengths(job, npass, max_points)
    return (;
        basis = upload(backend, h), P = upload(backend, job.P), Φ = buffer(backend, T, n.Φ), X = buffer(backend, T, n.X), Pb = buffer(backend, T, n.Pb),
        D = buffer(backend, T, n.D), points = buffer(backend, T, n.points), shell = buffer(backend, Int32, n.shell), row = buffer(backend, Int32, n.shell),
        idx = buffer(backend, Int32, n.idx),
    )
end

# The fields of every point of `job`, in passes of `pass_blocks` blocks of it and at most `npass` points, each pass in device blocks
# of at most `max_points` points. Returns the number of blocks that the CPU evaluated again.
function density_passes(backend::Backend, h::DeviceBasis{T}, job::_DensityJob{T, N}, npass::Int, max_points::Int, pass_blocks::Int) where {T, N}
    arrays = density_arrays(backend, h, job, npass, max_points)
    rows = N * _density_layout(job).width
    last_block = _nblocks(job.source)
    replaced = 0
    for k in 1:pass_blocks:last_block
        ks = k:min(k + pass_blocks - 1, last_block)
        grid, index = _pass_grid(job, ks)
        b = _host_blocks(grid, job.bs, max_points)
        fields = front(arrays.D, (rows, size(grid.points, 2)))
        host = Matrix{T}(undef, size(fields))
        GC.@preserve arrays begin
            blocks = DeviceBlocks(b.blocks, b.max_n, b.max_nφ, refill(backend, arrays.shell, b.shell), refill(backend, arrays.row, b.row), refill(backend, arrays.idx, b.idx))
            density_pass(backend, fields, job, arrays.basis, blocks, refill(backend, arrays.points, grid.points), arrays.P, arrays.Φ, arrays.X, arrays.Pb)
            copyto!(host, fields)
            synchronize(backend)
        end
        replaced += _store_pass(job, ks, grid, index, host)
    end
    return replaced
end

# Launch the evaluation of every block of a pass; it does not wait for the device.
function density_pass(backend::Backend, fields, job::_DensityJob, basis::DeviceBasis, blocks::DeviceBlocks, points, P::NTuple{N, Any}, Φ, X, Pb) where {N}
    (; derivatives, width, orbitals, products) = _density_layout(job)
    for (ib, b) in enumerate(blocks.blocks)
        m = b.nφ
        F = device_aos(basis, Φ, blocks, ib, points, orbitals)
        for s in 1:N
            Pm = front(Pb, (m, m))
            launch(gather_kernel!, backend, (m, m), Pm, b.i0, m, P[s], blocks.idx)
            m > 0 && mul!(front(X, (m, b.n * products)), Pm, front(Φ, (m, b.n * products)))
            launch(fields_kernel!, backend, (b.n,), fields, (s - 1) * width, b.p0, m, derivatives, job.tau, F, front(X, (m, b.n, products)))
        end
    end
    return nothing
end
