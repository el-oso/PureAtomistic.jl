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
        missed = Tuple{Int,Int,Int}[]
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

@testitem "grid: cells that do not split" begin
    using QuantumEngine.DFT: _octree_batches
    # Coincident points cannot be split by position: they are cut into runs in point order.
    pts = zeros(3, 10)
    batches = UnitRange{Int}[]
    perm = collect(1:10)
    _octree_batches(batches, perm, pts, 4)
    @test perm == 1:10
    @test batches == [1:4, 5:8, 9:10]
    # Two clusters split by octant and stay in point order within each octant.
    pts2 = hcat(zeros(3, 5), ones(3, 5))
    pts2 = pts2[:, [1, 6, 2, 7, 3, 8, 4, 9, 5, 10]]
    perm2 = collect(1:10)
    b2 = UnitRange{Int}[]
    _octree_batches(b2, perm2, pts2, 5)
    @test perm2 == [1, 3, 5, 7, 9, 2, 4, 6, 8, 10]
    @test b2 == [1:5, 6:10]
end

@testitem "grid: errors" setup = [Fixtures] begin
    using QuantumEngine: build_basis
    using QuantumEngine.DFT: build_grid, grid_level_spec, AtomicGridSpec
    mol = Fixtures.water()
    bs = build_basis(mol, "6-31g")
    spec = grid_level_spec(0)
    @test_throws "dft: nworkers must be at least 1, got 0" build_grid(mol, bs, spec; nworkers = 0)
    @test_throws "dft: max_batch must be at least 1, got 0" build_grid(mol, bs, spec; max_batch = 0)
    @test_throws "dft: no Lebedev rule with 7 points" build_grid(mol, bs, AtomicGridSpec(10, 7))
end

@testitem "grid: kernels hold the StrictMode policy" tags = [:checks] setup = [Fixtures] begin
    using QuantumEngine: build_basis
    using QuantumEngine.Basis: BasisSet
    using QuantumEngine.DFT: DFT, build_grid, grid_level_spec, AtomicGridSpec, shell_extents, BeckeWorkspace, MolecularGrid
    using StrictModeTest: test_signatures
    mol = Fixtures.water()
    M = typeof(mol)
    sigs = Any[
        (build_grid, (M, BasisSet{Float64}, AtomicGridSpec, Type{Float64})),
        (build_grid, (M, BasisSet{Float64}, AtomicGridSpec, Type{Float32})),
        (shell_extents, (BasisSet{Float64},)),
        (shell_extents, (BasisSet{Float32},)),
        (Core.kwcall, (NamedTuple{(:T, :nworkers), Tuple{Type{Float32}, Int}}, typeof(build_grid), M, BasisSet{Float64}, AtomicGridSpec)),
        (Core.kwcall, (NamedTuple{(:nworkers,), Tuple{Int}}, typeof(build_grid), M, BasisSet{Float64}, AtomicGridSpec, Type{Float64})),
        (DFT._octree_batches, (Vector{UnitRange{Int}}, Vector{Int}, Matrix{Float64}, Int)),
        (DFT._octree_batches, (Vector{UnitRange{Int}}, Vector{Int}, Matrix{Float32}, Int)),
        (DFT._merge_batches, (Vector{UnitRange{Int}}, Int)),
        (DFT._grid_worker, (Vector{DFT.AtomGrid{Float64}}, Int, Int, M, BasisSet{Float64}, Vector{Float64}, AtomicGridSpec, Int)),
        (DFT._grid_worker, (Vector{DFT.AtomGrid{Float32}}, Int, Int, M, BasisSet{Float32}, Vector{Float32}, AtomicGridSpec, Int)),
        (DFT._bbox!, (Vector{Float64}, Matrix{Float64}, Vector{Int}, Int, Int)),
        (DFT._bbox!, (Vector{Float32}, Matrix{Float32}, Vector{Int}, Int, Int)),
        (DFT._octant, (Matrix{Float64}, Int, Vector{Float64})),
        (DFT._octant, (Matrix{Float32}, Int, Vector{Float32})),
        (DFT._log_primitive, (Float64, Int, Float64, Float64)),
        (DFT._log_primitive, (Float32, Int, Float32, Float32)),
        (==, (MolecularGrid{Float64}, MolecularGrid{Float64})),
        (==, (MolecularGrid{Float32}, MolecularGrid{Float32})),
        (DFT._shell_list, (BasisSet{Float32}, Vector{Float32}, Matrix{Float32}, Int, Int)),
        (DFT._primitive_extent, (Float32, Int, Float32, Float32)),
        (DFT._shell_list, (BasisSet{Float64}, Vector{Float64}, Matrix{Float64}, Int, Int)),
        (DFT._atom_grid, (Int, M, BasisSet{Float64}, Vector{Float64}, AtomicGridSpec, Int, BeckeWorkspace{Float64})),
        (DFT._atom_grid, (Int, M, BasisSet{Float64}, Vector{Float64}, Dict{Int, AtomicGridSpec}, Int, BeckeWorkspace{Float64})),
        (DFT._atom_spec, (AtomicGridSpec, Int)),
        (DFT._atom_spec, (Dict{Int, AtomicGridSpec}, Int)),
        (build_grid, (M, BasisSet{Float64}, Dict{Int, AtomicGridSpec}, Type{Float64})),
        (DFT._primitive_extent, (Float64, Int, Float64, Float64)),
    ]
    @test all(f -> f.status === :pass, test_signatures(sigs; guarantees = (:typestable, :noboxing)))
end

# The screen compares the distance of a shell's center from a batch's bounding sphere with the
# shell's extent, with a slack of sqrt(eps) times the distances, so a shell at the edge in exact
# arithmetic is kept in either type.
@testitem "grid: shell screen at the edge" begin
    using QuantumEngine.DFT: _shell_list
    using QuantumEngine.Basis: Shell, BasisSet
    for T in (Float64, Float32)
        sh = Shell{T}(T[0, 0, 0], 1, 0, T[0.5], T[1], 0)
        bs = BasisSet{T}([sh], 1, "t")
        e = T(7.5)
        # One point on the x axis at distance e + δ from the center, so the sphere has radius 0.
        listed(δ) = _shell_list(bs, [e], reshape(T[e + δ, 0, 0], 3, 1), 1, 1) == [1]
        slack = sqrt(eps(T)) * e
        @test listed(zero(T))
        @test listed(slack / 2)
        @test !listed(2 * slack)
    end
end

# Every worker count gives the grid of one worker, under four threads where the atoms are built
# at the same time.
@testitem "grid: determinism at four threads" begin
    using QuantumEngine
    child = joinpath(pkgdir(QuantumEngine), "test", "threads", "grid_child.jl")
    cmd = `$(Base.julia_cmd()) -t 4,0 --gcthreads=1,0 --startup-file=no --project=$(Base.active_project()) $child`
    out = IOBuffer()
    ok = success(pipeline(addenv(cmd, "JULIA_LOAD_PATH" => join(LOAD_PATH, Sys.iswindows() ? ";" : ":")); stdout = out, stderr = out))
    ok || print(String(take!(out)))
    @test ok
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
