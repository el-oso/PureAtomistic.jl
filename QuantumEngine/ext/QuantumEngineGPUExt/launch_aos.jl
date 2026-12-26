# The orbitals on a device: the uploads and the kernel. Included in `Launch`.

DeviceBasis(backend::Backend, bs::BasisSet) = upload(backend, _host_basis(bs))
function upload(backend::Backend, h::DeviceBasis)
    return DeviceBasis(
        upload(backend, h.l), upload(backend, h.center), upload(backend, h.prim_start),
        upload(backend, h.alpha), upload(backend, h.coef), upload(backend, h.dcoef), upload(backend, h.ddcoef),
        upload(backend, h.lxyz), upload(backend, h.norm), upload(backend, h.comp_start),
    )
end

DeviceBlocks(backend::Backend, grid::MolecularGrid, bs::BasisSet; max_points::Int) = upload(backend, _host_blocks(grid, bs, max_points))
upload(backend::Backend, h::DeviceBlocks) =
    DeviceBlocks(h.blocks, h.max_n, h.max_nφ, upload(backend, h.shell), upload(backend, h.row), upload(backend, h.idx))

# The point is the first index, so that neighboring items evaluate the same shell: a card runs them in step, and shells of different size would
# wait for the largest.
@kernel function orbital_kernel!(
        Φ, derivatives, p0, s0, ns, nφ, @Const(points), @Const(shell), @Const(row), @Const(l), @Const(center), @Const(prim_start),
        @Const(alpha), @Const(coef), @Const(dcoef), @Const(ddcoef), @Const(lxyz), @Const(norm), @Const(comp_start),
    )
    p, is = @index(Global, NTuple)
    s = shell[s0 + is]
    is == ns && _zero_rows!(Φ, p, nφ)
    _shell_point!(
        Φ, row[s0 + is], p, points[1, p0 + p] - center[1, s], points[2, p0 + p] - center[2, s], points[3, p0 + p] - center[3, s],
        l[s], prim_start[s] + 1, prim_start[s + 1], alpha, coef, dcoef, ddcoef, lxyz, norm, comp_start[l[s] + 1], derivatives,
    )
end

"""
    device_aos(db::DeviceBasis, Φ, blocks::DeviceBlocks, ib, points, derivatives, rows = nφ)

Launch the evaluation of the functions of block `ib` at its points, columns of the device array `points`, and return the
front of the buffer `Φ` that receives them: `rows × n` times 1, 4 or 10 for `derivatives` 0, 1 or 2, in the order of
`_shell_point!`. The rows after the `nφ` functions of the block are zero. It does not wait for the device.
"""
function device_aos(db::DeviceBasis, Φ, blocks::DeviceBlocks, ib::Int, points, derivatives::Int, rows::Int = blocks.blocks[ib].nφ)
    b = blocks.blocks[ib]
    F = front(Φ, (rows, b.n, (1, 4, 10)[derivatives + 1]))
    launch(
        orbital_kernel!, get_backend(points), (b.n, b.ns), F, derivatives, b.p0, b.s0, b.ns, b.nφ, points, blocks.shell, blocks.row, db.l,
        db.center, db.prim_start, db.alpha, db.coef, db.dcoef, db.ddcoef, db.lxyz, db.norm, db.comp_start,
    )
    return F
end
