# Orbitals on a device against the entries in BigFloat and the CPU evaluation.
@testmodule OrbitalCheck begin
    using QuantumEngine: QuantumEngine
    using QuantumEngine.Basis: BasisSet, Shell, cartesian_component, ncart, primitive_norm
    using QuantumEngine.DFT: AOBatch, MolecularGrid, evaluate_aos!, ao_values, ao_gradient, ao_hessian
    using KernelAbstractions: KernelAbstractions
    const ext = Base.get_extension(QuantumEngine, :QuantumEngineGPUExt)

    # The largest error allowed, in the units below, a measured margin (c): the largest over water in 6-31G* and `every_l`, both
    # precisions and four backends is 2.63 (a gradient entry of `every_l` on CUDA, Float64; 2026-12-23), on Metal 2.05, on the CPU
    # backend and AMDGPU 1.97. The second derivatives are compared with the CPU evaluation, so their figure (2.40) holds the errors of both.
    const BOUND = 16
    # The ceilings: in Float64 1e-12, absolute, for the values and gradients; in Float32 1e-5 relative to the sum of the absolute
    # terms, the scale of the unit, so there it limits `BOUND`. An entry whose terms cancel has no bound relative to itself.
    within_ceiling(::Type{Float64}, err) = err <= 1.0e-12
    within_ceiling(::Type{Float32}, err) = isfinite(err) && BOUND * eps(Float32) <= 1.0e-5

    # A grid of the points `pts` with the given batches and shell lists; the weights are not read.
    grid(pts::Matrix{T}, batches, lists) where {T} =
        MolecularGrid{T}(pts, ones(T, size(pts, 2)), ones(Int, size(pts, 2)), batches, lists, maximum(length, batches; init = 1))

    # One shell of each l from 0 to 5, off the origin and away from each other.
    function every_l(::Type{T}) where {T}
        shells = Shell{T}[]
        off = 0
        for l in 0:5
            push!(shells, Shell{T}(T[0.3l, -0.2l, 0.1], 1, l, T[2.1, 0.7, 0.25], T[0.3, 0.5, -0.4], off))
            off += ncart(l)
        end
        return BasisSet{T}(shells, off, "every l")
    end

    # The terms of the `d`-th derivative (0 to 2) of x^l exp(-a x²), as absolute values, summed.
    function terms(x, l, a, d)
        p(n) = n < 0 ? zero(x) : abs(x)^n
        d == 0 && return p(l)
        d == 1 && return l * p(l - 1) + 2a * p(l + 1)
        return l * (l - 1) * p(l - 2) + 2a * (2l + 1) * p(l) + 4a^2 * p(l + 2)
    end

    # Per axis, the order of the derivative in each of the ten layers of `Φ`.
    const ORDERS = ((0, 0, 0), (1, 0, 0), (0, 1, 0), (0, 0, 1), (2, 0, 0), (1, 1, 0), (1, 0, 1), (0, 2, 0), (0, 1, 1), (0, 0, 2))

    # The unit of the error of layer `k`: `eps(T)` times the sum of the absolute terms, each times the condition number
    # `1 + 2 α r²` of its exponential as in `AOCheck.reference`, and `floatmin(T)` for an exponential that underflows.
    function unit(::Type{T}, sh, i, p, k) where {T}
        r = Float64.(p) .- Float64.(sh.center)
        ls = cartesian_component(sh.l, i)
        r2 = sum(abs2, r)
        u = 0.0
        for (a, c) in zip(Float64.(sh.exponents), Float64.(sh.coefficients))
            amp = abs(c) * primitive_norm(a, ls...) * prod(q -> terms(r[q], ls[q], a, ORDERS[k][q]), 1:3)
            u += amp * (eps(T) * exp(-a * r2) * (1 + 2a * r2) + floatmin(T))
        end
        return u
    end

    # The largest errors of the values, the gradient and the second derivatives, in the units above, and the largest
    # absolute error over the values and the gradient. `AOCheck` gives the first two, the CPU evaluation the third.
    function errors(AOCheck, backend, bs::BasisSet{T}, pts, derivatives) where {T}
        n = size(pts, 2)
        half = n ÷ 2
        all_shells = collect(eachindex(bs.shells))
        # The first block lacks a shell, so the second one starts at other places of the lists.
        g = grid(pts, [1:half, (half + 1):n], [all_shells[2:end], all_shells])
        db = ext.DeviceBasis(backend, bs)
        blocks = ext.DeviceBlocks(backend, g, bs; max_points = g.max_batch)
        nc = (1, 4, 10)[derivatives + 1]
        Φ = ext.Launch.buffer(backend, T, blocks.max_n * blocks.max_nφ * nc)
        dpts = ext.Launch.upload(backend, pts)
        worst = zeros(4)
        for (ib, b) in enumerate(blocks.blocks)
            F = ext.Launch.device_aos(db, Φ, blocks, ib, dpts, derivatives)
            KernelAbstractions.synchronize(backend)
            A = Array(F)
            size(A) == (b.nφ, b.n, nc) || error("the front has the size $(size(A))")
            range = g.batches[ib]
            batch = AOBatch{T}(bs.nao, b.n; derivatives)
            evaluate_aos!(batch, bs, pts, range, g.shell_lists[ib])
            idx = Array(blocks.idx)[(b.i0 + 1):(b.i0 + b.nφ)]
            idx == batch.idx[1:batch.nφ] || error("the rows are not those of the CPU")
            row = 0
            for s in g.shell_lists[ib], i in 1:ncart(bs.shells[s].l)
                row += 1
                for (j, p) in enumerate(range), k in 1:nc
                    x = pts[:, p]
                    ref = k == 1 ? AOCheck.reference(bs, s, i, x)[1] :
                        k <= 4 ? AOCheck.reference_gradient(bs, s, i, x, k - 1, big"1e-30") : BigFloat(ao_hessian(batch, k - 4)[row, j])
                    err = Float64(abs(A[row, j, k] - ref))
                    group = k == 1 ? 1 : k <= 4 ? 2 : 3
                    # An entry whose terms all vanish, as at a nucleus, has to be zero; the central difference in BigFloat gives h² there.
                    u = unit(T, bs.shells[s], i, x, k)
                    worst[group] = max(worst[group], iszero(u) ? (err <= 1.0e-59 ? 0.0 : Inf) : err / u)
                    k <= 4 && (worst[4] = max(worst[4], err))
                end
            end
        end
        return worst
    end

    # The functions of all shells at `pts` on the device, in a buffer that holds NaN before.
    function layers(backend, bs::BasisSet{T}, pts, derivatives) where {T}
        g = grid(pts, [axes(pts, 2)], [collect(eachindex(bs.shells))])
        db = ext.DeviceBasis(backend, bs)
        blocks = ext.DeviceBlocks(backend, g, bs; max_points = g.max_batch)
        Φ = ext.Launch.upload(backend, fill(T(NaN), blocks.max_n * blocks.max_nφ * 10))
        dpts = ext.Launch.upload(backend, pts)
        return GC.@preserve db blocks dpts Array(ext.Launch.device_aos(db, Φ, blocks, 1, dpts, derivatives))
    end

    # 200 points, the first at the center of the first shell.
    function points(AOCheck, bs::BasisSet{T}) where {T}
        pts = AOCheck.random_points(T, 200, 11)
        pts[:, 1] = bs.shells[1].center
        return pts
    end
end

@testitem "gpu: orbitals" tags = [:gpu] setup = [GPUBackend, OrbitalCheck, AOCheck, Fixtures] begin
    using QuantumEngine: build_basis
    for T in precisions
        bs = build_basis(Fixtures.water(), "6-31g*", T)
        worst = OrbitalCheck.errors(AOCheck, backend, bs, OrbitalCheck.points(AOCheck, bs), 2)
        println("orbital errors, water, ", T, ": ", worst)
        @test all(<=(OrbitalCheck.BOUND), worst[1:3])
        @test OrbitalCheck.within_ceiling(T, worst[4])
        # Fewer derivatives: the same numbers in the first layers, and no others.
        pts = OrbitalCheck.points(AOCheck, bs)
        full = OrbitalCheck.layers(backend, bs, pts, 2)
        for (derivatives, n) in ((0, 1), (1, 4))
            part = OrbitalCheck.layers(backend, bs, pts, derivatives)
            @test size(part) == (bs.nao, 200, n)
            @test all(isapprox.(part, view(full, :, :, 1:n); rtol = 8 * eps(T)))
        end
    end
end

@testitem "gpu: orbitals up to l = 5" tags = [:gpu] setup = [GPUBackend, OrbitalCheck, AOCheck] begin
    for T in precisions
        bs = OrbitalCheck.every_l(T)
        worst = OrbitalCheck.errors(AOCheck, backend, bs, OrbitalCheck.points(AOCheck, bs), 2)
        println("orbital errors, every l, ", T, ": ", worst)
        @test all(<=(OrbitalCheck.BOUND), worst[1:3])
        @test OrbitalCheck.within_ceiling(T, worst[4])
    end
end

@testitem "gpu: blocks" tags = [:gpu] setup = [GPUBackend, OrbitalCheck, Fixtures] begin
    using QuantumEngine: build_basis
    using QuantumEngine.Basis: BasisSet, Shell, ncart
    using QuantumEngine.DFT: build_grid, grid_level_spec
    ext = OrbitalCheck.ext
    T = first(precisions)
    mol = Fixtures.water()
    bs = build_basis(mol, "6-31g*", T)
    g = build_grid(mol, bs, grid_level_spec(0), T)
    npts = size(g.points, 2)
    single = OrbitalCheck.grid(g.points[:, 1:20], [p:p for p in 1:20], [g.shell_lists[1 + p % 3] for p in 1:20])
    for (grid, max_points) in ((single, 1), (g, 256), (g, 1000), (g, npts + 1))
        d = ext.DeviceBlocks(backend, grid, bs; max_points)
        ranges = [(b.p0 + 1):(b.p0 + b.n) for b in d.blocks]
        # Every point once and in order, in blocks within the limit that end where a batch ends.
        @test reduce(vcat, ranges) == axes(grid.points, 2)
        @test all(r -> 1 <= length(r) <= max_points, ranges)
        @test last.(ranges) ⊆ last.(grid.batches)
        # No two neighbors fit into one block.
        @test all(k -> length(ranges[k]) + length(grid.batches[findfirst(r -> first(r) == first(ranges[k + 1]), grid.batches)]) > max_points, 1:(length(ranges) - 1))
        shell, row, idx = Array(d.shell), Array(d.row), Array(d.idx)
        for (b, r) in zip(d.blocks, ranges)
            list = shell[(b.s0 + 1):(b.s0 + b.ns)]
            inside = [grid.shell_lists[k] for k in eachindex(grid.batches) if grid.batches[k] ⊆ r]
            @test list == sort(union(inside...))
            sizes = [ncart(bs.shells[s].l) for s in list]
            @test row[(b.s0 + 1):(b.s0 + b.ns)] == cumsum(sizes) .- sizes
            @test idx[(b.i0 + 1):(b.i0 + b.nφ)] == reduce(vcat, [bs.shells[s].ao_offset .+ (1:ncart(bs.shells[s].l)) for s in list])
        end
        @test d.max_n == maximum(length, ranges) && d.max_nφ == maximum(b -> b.nφ, d.blocks)
    end
    # Points that no shell reaches: no rows, and a front without entries. The block after them is not shifted.
    far = OrbitalCheck.grid(g.points[:, 1:4], [1:2, 3:4], [Int[], [1, 3]])
    d = ext.DeviceBlocks(backend, far, bs; max_points = 2)
    @test d.blocks[1].nφ == 0 && d.blocks[1].ns == 0 && d.blocks[2].s0 == 0 && d.blocks[2].i0 == 0
    F = ext.Launch.device_aos(ext.DeviceBasis(backend, bs), ext.Launch.buffer(backend, T, 100), d, 1, ext.Launch.upload(backend, far.points), 0)
    @test size(F) == (0, 2, 1)
    @test_throws "gpu: a block of 1 points cannot hold a batch of the grid, which has up to 2" ext.DeviceBlocks(backend, far, bs; max_points = 1)
    gap = OrbitalCheck.grid(g.points[:, 1:4], [1:2, 4:4], [[1], [1]])
    @test_throws "gpu: batch 2 of the grid does not follow the one before it" ext.DeviceBlocks(backend, gap, bs; max_points = 2)
    part = OrbitalCheck.grid(g.points[:, 1:4], [1:2], [[1]])
    @test_throws "gpu: the batches of the grid cover 2 of its 4 points" ext.DeviceBlocks(backend, part, bs; max_points = 2)
    i_shell = BasisSet([Shell(T[0, 0, 0], 1, 6, T[1], T[1], 0)], 28, "l = 6")
    @test_throws "gpu: shell 1 has l = 6; the orbitals on a device support l ≤ 5" ext.DeviceBasis(backend, i_shell)
end
