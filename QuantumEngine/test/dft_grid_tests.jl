# The molecular grid of `DFT`: atomic grids joined by the Becke partition, batches and shell lists.

@testitem "grid: integrates an atom-centred gaussian" setup = [Fixtures] begin
    using QuantumEngine: build_basis
    using QuantumEngine.DFT: build_grid, grid_level_spec
    mol = Fixtures.water()
    bs = build_basis(mol, "6-31g")
    c = mol.atoms[1].position
    # Measured error of ∫ exp(-|r - R_O|²) = π^{3/2} = 5.568 (class (c): quadrature, not rounding) at
    # level 1: 5.64e-8; at level 3: 5.59e-8: the error is that of the L302 angular rule on the
    # neighbouring atoms' grids, which levels 1 and 3 share. The bound is twice the measurement.
    for (level, bound) in ((1, 1.2e-7), (3, 1.2e-7))
        g = build_grid(mol, bs, grid_level_spec(level))
        err = sum(g.weights[i] * exp(-sum(abs2, g.points[:, i] .- c)) for i in axes(g.points, 2)) - π^1.5
        @test abs(err) <= bound
    end
end

@testitem "grid: batches" setup = [Fixtures] begin
    using QuantumEngine: build_basis
    using QuantumEngine.Basis: ncart, cartesian_component, primitive_norm
    using QuantumEngine.DFT: build_grid, grid_level_spec
    mol = Fixtures.water()
    for (name, level, max_batch) in (("6-31g", 1, 256), ("6-31g", 1, 40), ("6-31g*", 0, 64), ("def2-svp", 0, 64))
        bs = build_basis(mol, name)
        g = build_grid(mol, bs, grid_level_spec(level); max_batch)
        n = size(g.points, 2)
        @test g.max_batch == max_batch
        @test length(g.weights) == n == length(g.atom_of_point)
        # Every point lies in exactly one batch: the batches tile 1:n in order.
        @test first(g.batches[1]) == 1 && last(g.batches[end]) == n
        @test all(first(g.batches[i + 1]) == last(g.batches[i]) + 1 for i in 1:(length(g.batches) - 1))
        @test all(length(b) <= max_batch for b in g.batches)
        @test issorted(g.atom_of_point)
        @test length(g.shell_lists) == length(g.batches)
        # The shells of a batch listed in shell order, without repeats.
        @test all(l -> issorted(l; lt = <=), g.shell_lists)
        # Every shell whose value exceeds 1e-15 at some point of a batch is in its list: by brute force,
        # every Cartesian component of every shell at every point.
        missed = Tuple{Int, Int, Int}[]
        for (b, list) in zip(g.batches, g.shell_lists), (s, sh) in enumerate(bs.shells)
            s in list && continue
            for p in b, i in 1:ncart(sh.l)
                lx, ly, lz = cartesian_component(sh.l, i)
                x, y, z = g.points[:, p] .- sh.center
                v = sum(c * primitive_norm(a, lx, ly, lz) * exp(-a * (x^2 + y^2 + z^2)) for (a, c) in zip(sh.exponents, sh.coefficients)) *
                    x^lx * y^ly * z^lz
                abs(v) <= 1.0e-15 || push!(missed, (s, p, i))
            end
        end
        @test isempty(missed)
    end
    # A batch size of 1 gives one batch per point.
    bs = build_basis(mol, "6-31g")
    g1 = build_grid(mol, bs, grid_level_spec(0); max_batch = 1)
    @test length(g1.batches) == size(g1.points, 2)
end

@testitem "grid: points and weights" setup = [Fixtures] begin
    using QuantumEngine: build_basis
    using QuantumEngine: Atom, Molecule
    using QuantumEngine.DFT: build_grid, grid_level_spec, BRAGG_SLATER
    mol = Fixtures.water()
    bs = build_basis(mol, "6-31g")
    g = build_grid(mol, bs, grid_level_spec(0))
    # At most 50 × 110 points per atom, and the dropped ones are the far-out ones of each atom.
    @test all(count(==(a), g.atom_of_point) <= 50 * 110 for a in 1:3)
    @test all(>(0), g.weights)
    @test all(isfinite, g.points)
    # A single atom has no neighbour to take weight, so every point of its 50 × 110 grid is kept.
    one_atom = Molecule([Atom("O", [0.0, 0.0, 0.0])])
    g2 = build_grid(one_atom, build_basis(one_atom, "6-31g"), grid_level_spec(0))
    @test size(g2.points, 2) == 50 * 110
    @test all(==(1), g2.atom_of_point)
    # ∫ exp(-r²) = π^{3/2} about the first nucleus of H2 at level 2. Measured relative error: 2.1e-13;
    # bound 1e-12.

    gh = build_grid(Fixtures.h2(), build_basis(Fixtures.h2(), "6-31g"), grid_level_spec(2))
    @test sum(gh.weights .* [exp(-sum(abs2, gh.points[:, i] .- Fixtures.h2().atoms[1].position)) for i in axes(gh.points, 2)]) ≈ π^1.5 rtol = 1.0e-12
end

@testitem "grid: determinism" setup = [Fixtures] begin
    using QuantumEngine: build_basis
    using QuantumEngine.DFT: build_grid, grid_level_spec
    mol = Fixtures.benzene()
    bs = build_basis(mol, "6-31g")
    spec = grid_level_spec(0)
    g = build_grid(mol, bs, spec)
    @test build_grid(mol, bs, spec) == g
    @test build_grid(mol, bs, spec; nworkers = 4) == g
    @test build_grid(mol, bs, spec; nworkers = 30) == g
    @test build_grid(mol, bs, spec; T = Float32) != g
end

@testitem "grid: Float32" setup = [Fixtures] begin
    using QuantumEngine: build_basis
    using QuantumEngine.DFT: build_grid, grid_level_spec, MolecularGrid
    mol = Fixtures.water()
    bs = build_basis(mol, "6-31g")
    g32 = build_grid(mol, bs, grid_level_spec(0), Float32)
    @test g32 isa MolecularGrid{Float32}
    @test eltype(g32.points) == Float32
    g64 = build_grid(mol, bs, grid_level_spec(0))
    # Points near the Becke-weight and weight thresholds fall on either side in the two types. Measured
    # difference of the counts: 0.61%; bound 1%.
    @test abs(size(g32.points, 2) - size(g64.points, 2)) <= 0.01 * size(g64.points, 2)
    c = Float32.(mol.atoms[1].position)
    err = sum(g32.weights[i] * exp(-sum(abs2, g32.points[:, i] .- c)) for i in axes(g32.points, 2)) - Float32(π)^1.5f0
    # Measured error of ∫ exp(-|r - R_O|²) = π^{3/2} at level 0: 1.2e-4 (Float64: 2.1e-5); bound 2e-4.
    @test abs(err) <= 2.0e-4
end

@testitem "grid: shell extents" begin
    using QuantumEngine.Basis: Shell, BasisSet
    using QuantumEngine.DFT: shell_extents
    # One s primitive with c = 1: |c| N exp(-α R²) = 1e-15 at R, N = (2α/π)^{3/4}.
    α = 0.5
    N = (2α / π)^0.75
    s = Shell([0.0, 0.0, 0.0], 1, 0, [α], [1.0], 0)
    ext = shell_extents(BasisSet([s], 1, "t"))
    @test ext[1] ≈ sqrt((log(N) - log(1.0e-15)) / α) rtol = 1.0e-12
    # A p shell peaks away from the center and its extent exceeds the s extent of the same exponent.
    p = Shell([0.0, 0.0, 0.0], 1, 1, [α], [1.0], 0)
    extp = shell_extents(BasisSet([p], 3, "t"))
    @test extp[1] > ext[1]
    # A coefficient of 0 never exceeds the screen.
    z = Shell([0.0, 0.0, 0.0], 1, 1, [α], [0.0], 0)
    @test shell_extents(BasisSet([z], 3, "t")) == [0.0]
    # A negligible p primitive: its peak value is below the screen.
    tiny = Shell([0.0, 0.0, 0.0], 1, 1, [α], [1.0e-30], 0)
    @test shell_extents(BasisSet([tiny], 3, "t")) == [0.0]
end

@testitem "grid: errors" setup = [Fixtures] begin
    using QuantumEngine: build_basis
    using QuantumEngine.DFT: build_grid, grid_level_spec, AtomicGridSpec, xc_device
    mol = Fixtures.water()
    bs = build_basis(mol, "6-31g")
    spec = grid_level_spec(0)
    @test_throws "dft: nworkers must be at least 1, got 0" build_grid(mol, bs, spec; nworkers = 0)
    @test_throws "dft: max_batch must be at least 1, got 0" build_grid(mol, bs, spec; max_batch = 0)
    @test_throws "dft: no Lebedev rule with 7 points" build_grid(mol, bs, AtomicGridSpec(10, 7))
    @test_throws "dft: a device needs a KernelAbstractions backend" xc_device("x", build_grid(mol, bs, spec), bs, Matrix{Float64}[])
    @test isempty(xc_device(nothing, build_grid(mol, bs, spec), bs, Matrix{Float64}[]))
end

# Every worker count gives the grid of one worker, under four threads where the atoms are built
# at the same time.
@testitem "grid: determinism at four threads" setup = [ThreadSections] begin
    @test ThreadSections.passed("grid: determinism at four threads")
end

# A table with one `AtomicGridSpec` for every element builds the grid of the single spec; a
# table missing an element of the molecule throws.
@testitem "grid: per-element table" setup = [Fixtures] begin
    using QuantumEngine: build_basis
    using QuantumEngine.DFT: build_grid, grid_level_spec, AtomicGridSpec
    mol = Fixtures.water()
    bs = build_basis(mol, "6-31g")
    spec = grid_level_spec(1)
    g1 = build_grid(mol, bs, spec)
    g2 = build_grid(mol, bs, Dict(1 => spec, 8 => spec))
    @test g2.points == g1.points
    @test g2.weights == g1.weights
    coarse = grid_level_spec(0)
    gm = build_grid(mol, bs, Dict(1 => coarse, 8 => spec))
    @test size(gm.points, 2) < size(g1.points, 2)
    @test_throws "dft: the grid table has no entry for element 8" build_grid(mol, bs, Dict(1 => spec))
    @test_throws "dft: the grid table has no entry for element 8" build_grid(mol, bs, Dict(1 => spec); nworkers = 3)
end

# The kept points and weights of each atom are those of `becke_weights!` at every point of its
# radial shells times its Lebedev rule, after the two thresholds. The grid computes the Becke weight
# of the host atom with the operations of `becke_weights!` in the same order, so the two agree
# exactly; the points are compared as sets, since the grid holds them in batch order.
@testitem "grid: points against becke_weights!" setup = [Fixtures] begin
    using QuantumEngine: build_basis, basis_element
    using QuantumEngine.DFT: build_grid, grid_level_spec, lebedev_rule, becke_weights!, BeckeWorkspace, MIN_BECKE_WEIGHT, MIN_TOTAL_WEIGHT
    using QuantumEngine.DFT: _radial_nodes, _shell_orders
    for (mol, level, T) in ((Fixtures.water(), 1, Float64), (Fixtures.water(), 0, Float32), (Fixtures.benzene(), 0, Float64))
        bs = build_basis(mol, "6-31g")
        spec = grid_level_spec(level)
        g = build_grid(mol, bs, spec, T)
        ws = BeckeWorkspace{T}(length(mol.atoms))
        for (ia, atom) in pairs(mol.atoms)
            r, wr = _radial_nodes(spec, basis_element(atom), T)
            orders = _shell_orders(spec, basis_element(atom), r)
            cand = reduce(hcat, [T(atom.position[q]) + r[i] * lebedev_rule(orders[i], T)[1][q, j] for q in 1:3, j in 1:orders[i]] for i in eachindex(r))
            wa = reduce(vcat, [4 * T(π) * wr[i] .* lebedev_rule(orders[i], T)[2] for i in eachindex(r)])
            wb = becke_weights!(zeros(T, length(mol.atoms), size(cand, 2)), mol, cand, ws)[ia, :]
            keep = [wb[p] >= T(MIN_BECKE_WEIGHT) && abs(wa[p] * wb[p]) > T(MIN_TOTAL_WEIGHT) for p in eachindex(wb)]
            want = sort([(cand[:, p]..., wa[p] * wb[p]) for p in eachindex(wb) if keep[p]])
            own = findall(==(ia), g.atom_of_point)
            @test sort([(g.points[:, p]..., g.weights[p]) for p in own]) == want
        end
    end
end

@testitem "grid: kernels hold the StrictMode policy" tags = [:checks] setup = [Fixtures] begin
    using QuantumEngine: build_basis
    using QuantumEngine.DFT: BeckeWorkspace, AtomicGridSpec, AtomGrid, _shell_points!, _midrange, _octree_batches, _shell_list, _atom_grid, _place_atom, _place_worker
    using StrictModeTest: test_signatures
    sigs = Any[]
    for T in (Float64, Float32)
        BS = typeof(build_basis(Fixtures.water(), "6-31g", T))
        W = BeckeWorkspace{T}
        M = Matrix{T}
        push!(sigs, (_shell_points!, (M, Vector{T}, Int, M, M, M, W, Int, NTuple{3, T}, T, T, M, Vector{T})))
        push!(sigs, (_midrange, (Vector{T}, Int, Int)))
        push!(sigs, (_octree_batches, (Vector{UnitRange{Int}}, Vector{Int}, M, Int)))
        push!(sigs, (_shell_list, (BS, Vector{T}, M, Int, Int)))
        push!(sigs, (_place_atom, (M, Vector{T}, Vector{Int}, Vector{UnitRange{Int}}, Vector{Vector{Int}}, AtomGrid{T}, Int, Int, Int, BS, Vector{T})))
        push!(sigs, (_place_worker, (M, Vector{T}, Vector{Int}, Vector{UnitRange{Int}}, Vector{Vector{Int}}, Vector{AtomGrid{T}}, Vector{Int}, Vector{Int}, Int, Int, BS, Vector{T})))
    end
    # The caller of the kernels, in the type of the package's default.
    B64 = typeof(build_basis(Fixtures.water(), "6-31g"))
    push!(sigs, (_atom_grid, (Int, typeof(Fixtures.water()), B64, Vector{Float64}, AtomicGridSpec, Int, BeckeWorkspace{Float64})))
    @test all(f -> f.status === :pass, test_signatures(sigs; guarantees = (:typestable, :noboxing)))
    # The `!` function allocates nothing.
    @test all(f -> f.status === :pass, test_signatures(filter(s -> s[1] === _shell_points!, sigs); guarantees = (:noalloc,)))
end

@testitem "dft: constructors hold the StrictMode policy" tags = [:checks] setup = [Fixtures] begin
    using QuantumEngine.DFT: XCSpec, AtomicGridSpec, PruningScheme, ShellPartition, DE2Radial, BeckeWorkspace, AOBatch, resolve_functional
    using StrictModeTest: test_signatures
    sigs = Any[
        (PruningScheme, (Symbol, NTuple{3, NTuple{4, Float64}})),
        (AtomicGridSpec, (Int, Int)),
        (BeckeWorkspace, (typeof(Fixtures.water()),)),
        (XCSpec, (Symbol, Nothing)),
    ]
    for (p, r) in ((PruningScheme, Nothing), (ShellPartition, Nothing), (Nothing, DE2Radial))
        push!(sigs, (Core.kwcall, (NamedTuple{(:pruning, :radial), Tuple{p, r}}, Type{AtomicGridSpec}, Int, Int)))
    end
    for T in (Float64, Float32)
        for name in (:lda, :pbe, :tpss)
            push!(sigs, (XCSpec, (Symbol, typeof(resolve_functional(Val(name), T).functional))))
        end
        push!(sigs, (BeckeWorkspace{T}, (Int,)), (AOBatch{T}, (Int, Int)))
        push!(sigs, (Core.kwcall, (NamedTuple{(:derivatives, :max_primitives), Tuple{Int, Int}}, Type{AOBatch{T}}, Int, Int)))
    end
    @test all(f -> f.status === :pass, test_signatures(sigs; guarantees = (:typestable, :noboxing)))
end

@testitem "pruning: partitions are hashed by name and orders" begin
    using QuantumEngine.DFT: ShellPartition
    part = ShellPartition(:part, ((110, 3), (302, 2)))
    same = ShellPartition(:part, ((110, 3), (302, 2)))
    @test hash(part) == hash(same) && hash(part, UInt(7)) == hash(same, UInt(7))
    @test hash(part) != hash(ShellPartition(:other, ((110, 3), (302, 2)))) && hash(part) != hash(ShellPartition(:part, ((110, 2), (302, 3))))
    @test length(Set([part, same])) == 1
end

# The tables by atomic number are built while the package loads, where line counting does not see them; the same construction runs again here.
@testitem "pruning: the tables of the SG-like rows" begin
    using QuantumEngine.DFT: DFT
    for (rows, table) in ((DFT.SG2_LIKE_ROWS, DFT.SG2_LIKE_TABLE), (DFT.SG3_LIKE_ROWS, DFT.SG3_LIKE_TABLE))
        built = DFT._sg_table(rows)
        @test sort(collect(keys(built))) == sort(reduce(vcat, first.(rows)))
        @test built == table
        @test all(((zs, as, runs),) -> all(z -> built[z] == (as[findfirst(==(z), zs)], runs), zs), rows)
    end
end
