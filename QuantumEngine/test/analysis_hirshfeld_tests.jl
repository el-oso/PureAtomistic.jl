# The Hirshfeld partition: sum rules and gradients of the weights, charges on the molecular grid.

@testitem "hirshfeld: weights" setup = [Fixtures, AnalysisRuns] begin
    using QuantumEngine.Analysis: FreeAtoms, hirshfeld_weights!
    mol = Fixtures.water()
    bs = build_basis(mol, "6-31g")
    f = FreeAtoms(mol, bs)
    X = AnalysisRuns.points(mol, 40, 11)
    w, ∇w = fill(NaN, 3, 40), fill(NaN, 3, 3, 40)
    @test hirshfeld_weights!(w, ∇w, f, X) === w
    @test all(0 .<= w .<= 1)
    # Measured: 2.2e-16 and 3.9e-16.
    println("hirshfeld: weights: Σw - 1 ", maximum(abs, sum(w; dims = 1) .- 1), " Σ∇w ", maximum(abs, sum(∇w; dims = 2)))
    @test maximum(abs, sum(w; dims = 1) .- 1) <= 4 * eps()
    @test maximum(abs, sum(∇w; dims = 2)) <= 16 * eps()
    h = 1.0e-4
    worst = maximum(1:3) do c
        step = [k == c ? h : 0.0 for k in 1:3]
        at(s) = hirshfeld_weights!(zeros(3, 40), f, X .+ s .* step)
        fd = (8 .* (at(1) .- at(-1)) .- (at(2) .- at(-2))) ./ 12h
        maximum(abs, fd .- ∇w[c, :, :])
    end
    println("hirshfeld: weights: ∇w against differences ", worst, ", largest ", maximum(abs, ∇w))
    @test worst <= 1.0e-9
    @test hirshfeld_weights!(zeros(3, 40), f, X) == w
    @test hirshfeld_weights!(zeros(3, 0), f, X[:, 1:0]) == zeros(3, 0)
end

@testitem "hirshfeld: charges" setup = [Fixtures, AnalysisRuns] begin
    using QuantumEngine.Analysis: hirshfeld_charges
    bs, scf = AnalysisRuns.rhf(:h2, Fixtures.h2(), "sto-3g")
    q = hirshfeld_charges(scf, bs, Fixtures.h2())
    println("hirshfeld: charges: H2 ", q)
    @test maximum(abs, q) <= 1.0e-8
    mol = Fixtures.water()
    bs, scf = AnalysisRuns.rhf(:water, mol, "sto-3g")
    q = hirshfeld_charges(scf, bs, mol)
    println("hirshfeld: charges: water ", q, " sum ", sum(q))
    @test q isa Vector{Float64}
    @test abs(sum(q)) <= 1.0e-4
    @test q[1] < -0.1
    @test q[2] ≈ q[3] atol = 1.0e-6
    @test hirshfeld_charges(scf, bs, mol; nworkers = min(4, Threads.nthreads(:default))) == q
end

@testitem "hirshfeld: free atoms" tags = [:checks] setup = [Fixtures, DensityCheck] begin
    using QuantumEngine.Analysis: FreeAtoms
    mol = Molecule([Atom("O", [0.0, 0.0, 0.0]), Atom("H", [0.0, 0.0, 1.8]), Atom("Cl", [0.0, 3.0, 0.0])])
    f = FreeAtoms(mol, build_basis(mol, "6-31g"))
    for (k, (name, Z)) in enumerate((("O", 8), ("H", 1), ("Cl", 17)))
        one_atom = Molecule([Atom(name, mol.atoms[k].position)]; multiplicity = iseven(Z) ? 1 : 2)
        err = DensityCheck.integrate(one_atom, f.bases[k], 3, f.P[k]) - Z
        println("hirshfeld: free atoms: ", name, " ", err)
        @test abs(err) <= 1.0e-8
    end
end

@testitem "hirshfeld: grids and basis" tags = [:checks] setup = [Fixtures, AnalysisRuns] begin
    using QuantumEngine.Analysis: hirshfeld_charges
    using QuantumEngine.DFT: AtomicGridSpec, grid_level_spec
    mol = Fixtures.water()
    bs, scf = AnalysisRuns.rhf(:water, mol, "6-31g")
    q(spec) = hirshfeld_charges(scf, bs, mol; grid = spec, nworkers = min(4, Threads.nthreads(:default)))
    fine = q(AtomicGridSpec(150, 770))
    for level in 0:4
        x = q(grid_level_spec(level))
        println("hirshfeld: grids and basis: level ", level, " ", x, " sum ", sum(x), " error ", maximum(abs, x - fine))
        level >= 1 && @test abs(sum(x)) <= 1.0e-4
        level >= 1 && @test maximum(abs, x - fine) <= 1.0e-4
    end
    println("hirshfeld: grids and basis: fine ", fine, " sum ", sum(fine))
    @test q(Dict(1 => grid_level_spec(1), 8 => grid_level_spec(1))) == q(grid_level_spec(1))
end

@testitem "hirshfeld: ions and ghosts" tags = [:checks] setup = [Fixtures, AnalysisRuns] begin
    using QuantumEngine.Analysis: FreeAtoms, hirshfeld_charges, hirshfeld_weights!
    # A closed-shell cation, and a radical cation with two spin densities.
    for (name, mol, run) in ((:h3o_plus, Fixtures.h3o_plus(), AnalysisRuns.rhf), (:nh3_cation, Fixtures.nh3_cation(), AnalysisRuns.uhf))
        bs, scf = run(name, mol, "sto-3g")
        q = hirshfeld_charges(scf, bs, mol)
        println("hirshfeld: ions and ghosts: ", name, " ", q, " sum ", sum(q))
        @test abs(sum(q) - 1) <= 1.0e-4
    end
    # The functions of the ghost hold a part of the density, which belongs to the helium atom.
    mol = Molecule([Atom("H@", [0.0, 0.0, 1.5]), Atom("He", [0.0, 0.0, 0.0])])
    bs, scf = AnalysisRuns.rhf(:he_ghost, mol, "6-31g")
    @test abs(scf.density[1][1, 1]) > 1.0e-6
    q = hirshfeld_charges(scf, bs, mol)
    println("hirshfeld: ions and ghosts: helium ", q)
    @test q[1] == 0
    @test abs(q[2]) <= 1.0e-4
    w, ∇w = fill(NaN, 2, 3), fill(NaN, 3, 2, 3)
    hirshfeld_weights!(w, ∇w, FreeAtoms(mol, bs), [0 0 0.3; 0 0.1 0.2; 1.5 -3 90])
    @test w == [0 0 0; 1 1 1]
    @test iszero(∇w)
end

@testitem "hirshfeld: views and offsets" tags = [:checks] setup = [Fixtures, AnalysisRuns] begin
    using QuantumEngine.Analysis: FreeAtoms, hirshfeld_weights!
    using OffsetArrays: OffsetMatrix
    mol = Fixtures.h2()
    f = FreeAtoms(mol, build_basis(mol, "sto-3g"))
    X = AnalysisRuns.points(mol, 40, 11)
    w = hirshfeld_weights!(zeros(2, 40), f, X)
    @test hirshfeld_weights!(zeros(2, 40), f, OffsetMatrix(X, -1:1, 5:44)) == w
    @test hirshfeld_weights!(view(zeros(5, 60), 2:3, 11:50), f, view([X X], :, 1:40)) == w
end

# From the molecule to where every free-atom density is 0.
@testitem "hirshfeld: far points" tags = [:checks] setup = [Fixtures] begin
    using QuantumEngine.Analysis: FreeAtoms, hirshfeld_weights!
    for T in (Float64, Float32)
        mol = Molecule([Atom(a.Z == 8 ? "O" : "H", T.(a.position)) for a in Fixtures.water().atoms])
        f = FreeAtoms(mol, build_basis(mol, "6-31g", T))
        w, ∇w = zeros(T, 3, 200), zeros(T, 3, 3, 200)
        # One point per call: the screening of a block with near points would keep every shell.
        for (k, r) in enumerate(range(T(0), T(60); length = 200))
            one_w, one_∇w = zeros(T, 3, 1), zeros(T, 3, 3, 1)
            hirshfeld_weights!(one_w, one_∇w, f, T[0; r; 0.01;;])
            w[:, k], ∇w[:, :, k] = one_w, one_∇w
        end
        println("hirshfeld: far points: ", T, " Σw - 1 ", maximum(abs, sum(w; dims = 1) .- 1) / eps(T), " eps, Σ∇w ", maximum(abs, sum(∇w; dims = 2)) / eps(T), " eps, |∇w| ", maximum(abs, ∇w))
        @test all(isfinite, w) && all(isfinite, ∇w)
        @test maximum(abs, sum(w; dims = 1) .- 1) <= 4 * eps(T)
        @test maximum(abs, sum(∇w; dims = 2)) <= 100 * eps(T)
        # Atom 2 lies at y = 1.43 bohr.
        @test w[:, 200] == [0, 1, 0] && iszero(∇w[:, :, 200])
        @test hirshfeld_weights!(zeros(T, 3, 1), f, T[0; -900; 0;;]) == [0; 0; 1;;]
        # On the mirror plane the first of the two equidistant atoms is taken.
        @test hirshfeld_weights!(zeros(T, 3, 1), f, T[0; 0; -900;;]) == [0; 1; 0;;]
    end
end

@testitem "hirshfeld: float32" tags = [:checks] setup = [Fixtures, AnalysisRuns] begin
    using QuantumEngine.Analysis: hirshfeld_charges
    using QuantumEngine.SCF: HartreeFock, PackedJK, RestrictedReference, SCFOptions, run_scf
    q = map((Float64, Float32)) do T
        mol = Molecule([Atom(a.Z == 8 ? "O" : "H", T.(a.position)) for a in Fixtures.water().atoms])
        bs = build_basis(mol, "sto-3g", T)
        hirshfeld_charges(run_scf(RestrictedReference(), mol, bs, HartreeFock(PackedJK()); options = SCFOptions{T}()), bs, mol)
    end
    println("hirshfeld: float32: ", q[2] - q[1])
    @test q[2] isa Vector{Float32}
    @test q[2] ≈ q[1] atol = 1.0e-5
end

@testitem "hirshfeld: errors" tags = [:checks] setup = [Fixtures, AnalysisRuns] begin
    using QuantumEngine.Analysis: FreeAtoms, hirshfeld_charges, hirshfeld_weights!
    using OffsetArrays: OffsetMatrix
    mol = Fixtures.h2()
    bs, scf = AnalysisRuns.rhf(:h2, mol, "sto-3g")
    f = FreeAtoms(mol, bs)
    X = zeros(3, 2)
    @test_throws "analysis: the weights of 2 atoms at 2 points need a matrix of that size, got 2 × 3" hirshfeld_weights!(zeros(2, 3), f, X)
    @test_throws "analysis: the gradients of the weights need a 3 × 2 × 2 array, got 3 × 2 × 1" hirshfeld_weights!(zeros(2, 2), zeros(3, 2, 1), f, X)
    @test_throws "analysis: the gradients of the weights need free atoms with derivatives = 1" hirshfeld_weights!(zeros(2, 2), zeros(3, 2, 2), FreeAtoms(mol, bs; derivatives = 0), X)
    @test_throws "analysis: the Hirshfeld weights take at most 256 points, got 257" hirshfeld_weights!(zeros(2, 257), f, zeros(3, 257))
    @test_throws "analysis: the points must be a 3 × n matrix, got 2 × 2" hirshfeld_weights!(zeros(2, 2), f, zeros(2, 2))
    @test_throws "analysis: point 2 is not finite" hirshfeld_weights!(zeros(2, 2), f, [0 0; 0 NaN; 0 0])
    @test_throws ArgumentError hirshfeld_weights!(OffsetMatrix(zeros(2, 2), 0:1, 1:2), f, X)
    @test_throws "analysis: the free atoms take derivatives 0 or 1, got 2" FreeAtoms(mol, bs; derivatives = 2)
    @test_throws "analysis: the molecule has 1 atoms, but the basis has functions on more" FreeAtoms(Molecule(mol.atoms[1:1]; multiplicity = 2), bs)
    ghosts = Molecule([Atom("H@", [0.0, 0.0, 0.0])])
    @test_throws "analysis: the Hirshfeld weights need an atom with electrons and basis functions" FreeAtoms(ghosts, build_basis(ghosts, "sto-3g"))
    @test_throws "analysis: nworkers must be at least 1, got 0" hirshfeld_charges(scf, bs, mol; nworkers = 0)
    @test_throws "analysis: the density matrix must be 7 × 7, got 2 × 2" hirshfeld_charges(scf, build_basis(Fixtures.water(), "sto-3g"), Fixtures.water())
end
