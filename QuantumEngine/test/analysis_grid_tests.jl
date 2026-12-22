# Regular grids and the density with its derivatives on them.

@testmodule AnalysisRuns begin
    using QuantumEngine
    using QuantumEngine.SCF: run_scf, RestrictedReference, UnrestrictedReference, RestrictedOpenReference, HartreeFock, PackedJK, SCFOptions
    using Random: Xoshiro

    # Each run converges once per test process.
    const RUNS = Dict{Tuple{Symbol, String, Any}, Any}()

    # The basis and the converged Hartree–Fock result of the molecule `mol`, stored under `name`.
    hf(name, mol, basis, ref) = get!(RUNS, (name, basis, ref)) do
        bs = build_basis(mol, basis)
        (bs, run_scf(ref, mol, bs, HartreeFock(PackedJK()); options = SCFOptions(energy_tol = 1.0e-10)))
    end
    rhf(name, mol, basis) = hf(name, mol, basis, RestrictedReference())
    uhf(name, mol, basis) = hf(name, mol, basis, UnrestrictedReference())
    rohf(name, mol, basis) = hf(name, mol, basis, RestrictedOpenReference())

    # `n` random points of the box [-3, 3]³ at least 0.5 bohr from every atom.
    function points(mol, n, seed)
        rng = Xoshiro(seed)
        X = zeros(3, n)
        for p in 1:n
            while true
                X[:, p] .= 6 .* rand(rng, 3) .- 3
                all(a -> sum(abs2, X[:, p] .- a.position) >= 0.25, mol.atoms) && break
            end
        end
        return X
    end

    # The rows of a density Hessian for the component (c, d), and the four fields of density `s`.
    const ROW = [1 2 3; 2 4 5; 3 5 6]
    fields(f, s = 1) = (f.rho[s], f.grad[s], f.hess[s], f.tau[s])
end

@testitem "density: overlap" tags = [:checks] setup = [Fixtures, AnalysisRuns] begin
    using QuantumEngine.Analysis: cube_grid, evaluate_density
    using QuantumEngine.Integrals: overlap
    using LinearAlgebra: tr
    mol = Fixtures.h2()
    bs, scf = AnalysisRuns.rhf(:h2, mol, "sto-3g")
    g = cube_grid(mol; resolution = 0.1, margin = 8)
    ρ = evaluate_density(scf, bs, g; nworkers = min(4, Threads.nthreads(:default))).rho[1]
    # The sum over a uniform grid is the trapezoidal rule. Measured error: -5.0e-11.
    err = sum(ρ) * prod(g.step) - tr(scf.density[1] * overlap(bs))
    @test abs(err) <= 5.0e-4
end

@testitem "density: hessian fd" setup = [Fixtures, AnalysisRuns] begin
    using QuantumEngine.Analysis: evaluate_density
    mol = Fixtures.water()
    bs, scf = AnalysisRuns.rhf(:water, mol, "6-31g*")
    X = AnalysisRuns.points(mol, 100, 21)
    H = evaluate_density(scf, bs, X; derivatives = 2).hess[1]
    h = 1.0e-3
    gradient(c, s) = (Y = copy(X); Y[c, :] .+= s * h; evaluate_density(scf, bs, Y; derivatives = 1).grad[1])
    # Fourth-order central differences of the analytic gradient along c.
    worst = Ref(0.0)
    for c in 1:3
        fd = (8 .* (gradient(c, 1) .- gradient(c, -1)) .- (gradient(c, 2) .- gradient(c, -2))) ./ 12h
        for d in 1:3, p in axes(X, 2)
            a = H[AnalysisRuns.ROW[c, d], p]
            worst[] = max(worst[], abs(fd[d, p] - a) / max(abs(a), 1))
        end
    end
    # Measured: 1.5e-9.
    @test worst[] <= 1.0e-8
end

@testitem "density: molecular grid" tags = [:checks] setup = [Fixtures, AnalysisRuns] begin
    using QuantumEngine.Analysis: evaluate_density
    using QuantumEngine.DFT: AOBatch, evaluate_aos!, build_grid, grid_level_spec, density!, density_hessian!, kinetic_energy_density!,
        batch_rho, batch_gradient, batch_tau
    mol = Fixtures.water()
    bs, scf = AnalysisRuns.rhf(:water, mol, "6-31g*")
    P = scf.density[1]
    g = build_grid(mol, bs, grid_level_spec(0))
    whole = evaluate_density(scf, bs, g.points; derivatives = 1, tau = true)
    b = AOBatch{Float64}(bs.nao, g.max_batch)
    b2 = AOBatch{Float64}(bs.nao, g.max_batch; derivatives = 2)
    H = zeros(6, g.max_batch)
    worst = zeros(2)
    different = Int[]
    for (r, list) in zip(g.batches, g.shell_lists)
        evaluate_aos!(b, bs, g.points, r, list)
        density!(b, P)
        kinetic_energy_density!(b, P)
        ρ, ∇ρ, τ = batch_rho(b, Val(1)), batch_gradient(b, Val(1)), batch_tau(b, Val(1))
        for (k, x, y) in ((1, whole.rho[1][r], ρ), (2, whole.tau[1][r], τ))
            worst[k] = max(worst[k], maximum(abs.(x .- y) ./ max.(abs.(y), floatmin())) / eps())
        end
        # A batch of its own has the batch's shells, so the values are the same numbers, and those of
        # the second-derivative kernel too.
        own = evaluate_density(scf, bs, view(g.points, :, r); derivatives = 2, tau = true)
        evaluate_aos!(b2, bs, g.points, r, list)
        density_hessian!(H, b2, P)
        (own.rho[1] == ρ && own.grad[1] == ∇ρ && own.tau[1] == τ && own.hess[1] == H[:, eachindex(r)]) ||
            push!(different, first(r))
    end
    # Measured on the whole grid, where the blocks and their shells differ: ρ 1.9 and τ 1.0 eps relative.
    @test maximum(worst) <= 16
    @test isempty(different)
end

@testitem "density: threads" tags = [:checks] setup = [Fixtures, AnalysisRuns] begin
    using QuantumEngine.Analysis: cube_grid, evaluate_density
    mol = Fixtures.water()
    bs, scf = AnalysisRuns.rhf(:water, mol, "6-31g*")
    X = AnalysisRuns.points(mol, 1000, 22)
    for source in (cube_grid(mol; resolution = 0.7), X)
        ref = AnalysisRuns.fields(evaluate_density(scf, bs, source; derivatives = 2, tau = true))
        for n in 2:min(4, Threads.nthreads(:default))
            @test AnalysisRuns.fields(evaluate_density(scf, bs, source; derivatives = 2, tau = true, nworkers = n)) == ref
        end
    end
end

@testitem "density: open shell" setup = [Fixtures, AnalysisRuns] begin
    using QuantumEngine.Analysis: cube_grid, evaluate_density, gridpoint, DensityAt
    using QuantumEngine.SCF: total_density
    mol = Fixtures.o2_triplet()
    g = cube_grid(mol; resolution = 0.8)
    for run in (AnalysisRuns.uhf, AnalysisRuns.rohf)
        bs, scf = run(:o2, mol, "sto-3g")
        f = evaluate_density(scf, bs, g; derivatives = 2, tau = true)
        total = evaluate_density((total_density(scf),), bs, g; derivatives = 2, tau = true)
        @test length(f.rho) == 2 && length(total.rho) == 1
        at = DensityAt(scf, bs)(stack(i -> gridpoint(g, i), 1:200))
        for (a, b, t, d) in zip(AnalysisRuns.fields(f, 1), AnalysisRuns.fields(f, 2), AnalysisRuns.fields(total), at)
            # Rounding only: relative to the largest value of the field. Measured below 1e-15.
            @test maximum(abs, a .+ b .- t) <= 1.0e-14 * maximum(abs, t)
            n = ndims(t) == 1 ? (1:200,) : (:, 1:200)
            @test maximum(abs, d .- t[n...]) <= 1.0e-14 * maximum(abs, t)
        end
        # The triplet has two more α than β electrons.
        @test sum(f.rho[1]) > sum(f.rho[2])
    end
end

@testitem "density: fields asked for" tags = [:checks] setup = [Fixtures, AnalysisRuns] begin
    using QuantumEngine.Analysis: cube_grid, evaluate_density, DensityAt
    using OffsetArrays: OffsetArray
    mol = Fixtures.water()
    bs, scf = AnalysisRuns.rhf(:water, mol, "6-31g*")
    X = AnalysisRuns.points(mol, 300, 23)
    all4 = evaluate_density(scf, bs, X; derivatives = 2, tau = true)
    for d in 0:2, tau in (false, true)
        f = evaluate_density(scf, bs, X; derivatives = d, tau)
        @test f.rho == all4.rho
        @test f.grad[1] == (d >= 1 ? all4.grad[1] : zeros(3, 0))
        @test f.hess[1] == (d == 2 ? all4.hess[1] : zeros(6, 0))
        @test f.tau[1] == (tau ? all4.tau[1] : Float64[])
    end
    # Views and offset arrays of the points and of the density matrix.
    P = scf.density[1]
    O = OffsetArray(X, 0:2, -5:294)
    @test evaluate_density((OffsetArray(P, 0:(bs.nao - 1), 3:(bs.nao + 2)),), bs, O; derivatives = 2, tau = true).hess == all4.hess
    @test evaluate_density(scf, bs, view(X, :, 1:300)).rho == all4.rho
    # The batched evaluator, on a full and on a shorter batch, and on none.
    f = DensityAt(scf, bs)
    for r in (1:256, 7:11)
        part = AnalysisRuns.fields(evaluate_density(scf, bs, X[:, r]; derivatives = 2, tau = true))
        @test values(f(view(X, :, r))) == part
        @test values(f(OffsetArray(X[:, r], 0:2, r))) == part
    end
    @test isempty(f(zeros(3, 0)).rho)
    # A call allocates nothing.
    bytes(f, X) = (f(X); @allocated f(X))
    @test iszero(bytes(f, X[:, 1:256]))
    @test isempty(evaluate_density(scf, bs, zeros(3, 0)).rho[1])
    # The element type is that of the basis.
    bs32 = build_basis(mol, "6-31g*", Float32)
    f32 = evaluate_density((P,), bs32, cube_grid(mol; resolution = 0.9); derivatives = 2, tau = true)
    f64 = evaluate_density(scf, bs, cube_grid(mol; resolution = 0.9); derivatives = 2, tau = true)
    d32 = DensityAt((P,), bs32)(Float32.(X[:, 1:9]))
    @test eltype(d32.hess) === Float32
    for (a, b) in zip(AnalysisRuns.fields(f32), AnalysisRuns.fields(f64))
        @test eltype(a) === Float32
        @test maximum(abs, a .- b) <= 1.0e-4 * maximum(abs, b)
    end
end

@testitem "density: analysis errors" setup = [Fixtures, AnalysisRuns] begin
    using QuantumEngine.Analysis: evaluate_density, DensityAt, cube_grid
    using QuantumEngine.DFT: AOBatch, evaluate_aos!, density_fields!, density_hessian!
    mol = Fixtures.h2()
    bs, scf = AnalysisRuns.rhf(:h2, mol, "sto-3g")
    X = zeros(3, 2)
    P = scf.density[1]
    @test_throws "analysis: derivatives must be 0, 1 or 2, got 3" evaluate_density(scf, bs, X; derivatives = 3)
    @test_throws "analysis: nworkers must be at least 1, got 0" evaluate_density(scf, bs, X; nworkers = 0)
    @test_throws "analysis: the points must be a 3 × n matrix, got 2 × 3" evaluate_density(scf, bs, zeros(2, 3))
    @test_throws "analysis: the density matrix must be 2 × 2, got 3 × 3" evaluate_density((zeros(3, 3),), bs, X)
    @test_throws "analysis: a density has 1 (total) or 2 (α, β) density matrices, got 3" evaluate_density((P, P, P), bs, X)
    @test_throws "analysis: a density has 1 (total) or 2 (α, β) density matrices, got 3" DensityAt((P, P, P), bs)
    @test_throws "analysis: DensityAt takes at most 256 points, got 257" DensityAt(scf, bs)(zeros(3, 257))
    # The error names the point by its number in the input, also in a later block.
    Y = fill(50.0, 3, 300)
    Y[:, 290] .= (0, 0, 0.7)
    @test_throws "dft: density" evaluate_density((-P,), bs, Y)
    @test_throws "at grid point 290 is negative" evaluate_density((-P,), bs, Y)
    b = AOBatch{Float64}(bs.nao, 2; derivatives = 0)
    evaluate_aos!(b, bs, X, 1:2, [1, 2])
    @test_throws "dft: density_hessian! needs the second AO derivatives, but the batch was built with derivatives = 0" density_hessian!(zeros(6, 2), b, P)
    @test_throws "needs the AO gradients" density_fields!(zeros(6, 2), b, P, true)
    b = AOBatch{Float64}(bs.nao, 2; derivatives = 2)
    evaluate_aos!(b, bs, X, 1:2, [1, 2])
    @test_throws "dft: the density Hessian needs a 6 × 2 matrix, got 6 × 1" density_hessian!(zeros(6, 1), b, P)
end

@testitem "grid: oracle convention" setup = [Fixtures] begin
    using QuantumEngine.Analysis: CubeGrid, cube_grid, gridpoint, _fill_block!, _nblocks
    using QuantumEngine.Units: ANGSTROM_TO_BOHR
    x, z = 0.75701483610432152, 0.58593220669305246
    mol = Molecule([Atom("O", [0.0, 0, 0]), Atom("H", [x, 0, z] .* ANGSTROM_TO_BOHR), Atom("H", [-x, 0, z] .* ANGSTROM_TO_BOHR)])
    g = cube_grid(mol; resolution = 0.15)
    @test g.n == (80, 60, 68)
    @test length(g) == 326_400
    @test g.origin == [-x * ANGSTROM_TO_BOHR - 4.5, -4.5, -4.5]
    @test g.step == [0.15, 0.15, 0.15]
    # z runs fastest, then y.
    @test gridpoint(g, 1) == g.origin
    @test gridpoint(g, 2) == g.origin + [0, 0, 0.15]
    @test gridpoint(g, 69) == g.origin + [0, 0.15, 0]
    @test gridpoint(g, 60 * 68 + 1) == g.origin + [0.15, 0, 0]
    @test gridpoint(g, length(g)) ≈ g.origin + 0.15 .* [79, 59, 67]
    # The grid of a cube export: 40 points from corner to corner.
    c = cube_grid(mol, (40, 40, 40))
    @test c.origin == [-x * ANGSTROM_TO_BOHR - 5, -5, -5]
    @test gridpoint(c, 64_000) ≈ [x * ANGSTROM_TO_BOHR + 5, 5, z * ANGSTROM_TO_BOHR + 5]
    # The blocks hold every point once, at its position.
    for n in ((1, 1, 1), (5, 9, 17), (4, 8, 8), (3, 16, 7))
        s = CubeGrid([0.0, 1, 2], [0.1, 0.2, 0.3], n)
        points, index, seen = zeros(3, 256), zeros(Int, 256), zeros(Int, length(s))
        for k in 1:_nblocks(s), p in 1:_fill_block!(points, index, s, k)
            seen[index[p]] += 1
            points[:, p] == gridpoint(s, index[p]) || (seen[index[p]] = -1)
        end
        @test all(isone, seen)
    end
    m32 = Molecule([Atom("O", Float32[0, 0, 0])])
    @test cube_grid(m32; resolution = 0.5) isa CubeGrid{Float32}
    @test_throws "analysis: point 0 is outside the grid of 64000 points" gridpoint(c, 0)
    @test_throws "analysis: the resolution of a grid must be finite and positive, got 0.0" cube_grid(mol; resolution = 0)
    @test_throws "analysis: a resolution of 1.0e-9 bohr gives" cube_grid(mol; resolution = 1.0e-9)
    @test_throws "analysis: the margin of a grid must be finite and not negative, got -1.0" cube_grid(mol; resolution = 0.1, margin = -1)
    @test_throws "analysis: a grid between two corners needs at least 2 points along each axis, got 1 × 2 × 2" cube_grid(mol, (1, 2, 2))
    @test_throws "analysis: a grid needs a molecule with at least one atom" cube_grid(Molecule(Atom{Float64}[]); resolution = 0.1)
    @test_throws "analysis: the spacing of a grid must be finite and positive, got 0.0 along axis 2" CubeGrid([0.0, 0, 0], [1.0, 0, 1], (2, 2, 2))
    @test_throws "analysis: a grid needs at least one point along each axis, got 0 along axis 3" CubeGrid([0.0, 0, 0], [1.0, 1, 1], (2, 2, 0))
    @test_throws "analysis: the origin of a grid must be finite" CubeGrid([0.0, NaN, 0], [1.0, 1, 1], (2, 2, 2))
    @test_throws "points is too large to index" CubeGrid([0.0, 0, 0], [1.0, 1, 1], (2^30, 2^30, 2^30))
end

@testitem "grid: memory limit" tags = [:checks] setup = [Fixtures, AnalysisRuns] begin
    using QuantumEngine.Analysis: cube_grid, evaluate_density
    mol = Fixtures.h2()
    bs, scf = AnalysisRuns.rhf(:h2, mol, "sto-3g")
    # 1.2e12 points: an allocation before the check would fail or exhaust the memory.
    fine = cube_grid(mol; resolution = 0.001)
    n = length(fine)
    err = try
        evaluate_density(scf, bs, fine; derivatives = 1, tau = true)
    catch e
        e
    end
    @test err isa ArgumentError
    @test occursin("analysis: 5 values at each of $n points need $(40 * Int128(n)) bytes, above memory_limit_bytes = $(2^31); a spacing of ", err.msg)
    # The spacing the error names fits, and one 5% smaller does not.
    h = parse(Float64, match(r"a spacing of (\S+) bohr fits", err.msg)[1])
    @test 40 * length(cube_grid(mol; resolution = h)) <= 2^31
    @test 40 * length(cube_grid(mol; resolution = 0.95h)) > 2^31
    # Exactly at the limit, for a grid and for a matrix of points.
    g = cube_grid(mol, (3, 4, 5))
    @test length(evaluate_density(scf, bs, g; memory_limit_bytes = 480).rho[1]) == 60
    @test_throws "a spacing of " evaluate_density(scf, bs, g; memory_limit_bytes = 479)
    @test_throws "2 values at each of 10 points need 160 bytes, above memory_limit_bytes = 159; evaluate fewer points at a time" evaluate_density(scf, bs, zeros(3, 10); tau = true, memory_limit_bytes = 159)
    @test_throws r"memory_limit_bytes = 0$" evaluate_density(scf, bs, g; memory_limit_bytes = 0)
end

# A coordinate that is not finite would leave its block without shells and so with zero fields.
@testitem "density: non-finite points" setup = [Fixtures, AnalysisRuns] begin
    using QuantumEngine.Analysis: CubeGrid, evaluate_density, DensityAt
    mol = Fixtures.h2()
    bs, scf = AnalysisRuns.rhf(:h2, mol, "sto-3g")
    P = scf.density[1]
    X = AnalysisRuns.points(mol, 600, 25)
    for bad in (NaN, Inf, -Inf), c in 1:3
        Y = X[:, 1:20]
        Y[c, 7] = bad
        @test_throws ArgumentError("analysis: point 7 is not finite") evaluate_density(scf, bs, Y)
        @test_throws ArgumentError("analysis: point 7 is not finite") DensityAt(scf, bs)(Y)
    end
    Y = copy(X)
    Y[2, 300] = NaN
    @test_throws ArgumentError("analysis: point 300 is not finite") evaluate_density(scf, bs, Y)
    # A Float64 position beyond the range of the Float32 basis, in a matrix and on a grid.
    bs32 = build_basis(mol, "sto-3g", Float32)
    Y[2, 300] = 1.0e39
    @test_throws ArgumentError("analysis: point 300 is not finite") evaluate_density((P,), bs32, Y)
    @test_throws ArgumentError("analysis: point 2 is not finite") evaluate_density((P,), bs32, CubeGrid([0.0, 0, 0], [1.0, 1, 1.0e39], (1, 1, 2)))
    # The first of two workers takes block 1. Its error is the one of the serial call, and the threads
    # are free again for the next call.
    ref = evaluate_density(scf, bs, X)
    Y = copy(X)
    Y[1, 17] = NaN
    @test_throws ArgumentError("analysis: point 17 is not finite") evaluate_density(scf, bs, Y; nworkers = 2)
    @test evaluate_density(scf, bs, X; nworkers = 2).rho == ref.rho
    Y = fill(50.0, 3, 300)
    Y[:, 17] .= (0, 0, 0.7)
    @test_throws NumericalError evaluate_density((-P,), bs, Y; nworkers = 2)
    @test_throws "at grid point 17 is negative" evaluate_density((-P,), bs, Y; nworkers = 2)
    @test evaluate_density(scf, bs, X; nworkers = 2).rho == ref.rho
end
