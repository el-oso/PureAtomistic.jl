# The critical points of a density and the bond paths.

@testmodule TopologyModels begin
    using QuantumEngine
    using QuantumEngine.Analysis: hydrogen_bond_energy
    using LinearAlgebra: dot
    using Test: @test

    # Σ exp(-|x - c|²) over the centers `c`, with the contract of `DensityAt` and no kinetic-energy density.
    struct Gaussians{T}
        centers::Vector{Vector{T}}
    end
    function (f::Gaussians{T})(X) where {T}
        m = size(X, 2)
        rho, grad, hess = zeros(T, m), zeros(T, 3, m), zeros(T, 6, m)
        for p in 1:m, c in f.centers
            d = X[:, p] .- c
            e = exp(-dot(d, d))
            rho[p] += e
            grad[:, p] .-= 2e .* d
            hess[:, p] .+= e .* [4 * d[i] * d[j] - 2 * (i == j) for (i, j) in ((1, 1), (1, 2), (1, 3), (2, 2), (2, 3), (3, 3))]
        end
        return (; rho, grad, hess, tau = fill(T(NaN), m))
    end

    # A constant field, whose matrix of second derivatives is singular everywhere.
    flat(X) = (; rho = ones(size(X, 2)), grad = zeros(3, size(X, 2)), hess = zeros(6, size(X, 2)), tau = zeros(size(X, 2)))

    # The zero of the derivative of `f` along the unit vector `u` between the distances `a` and `b`, by bisection.
    function zero_along(f, u, a, b)
        slope(t) = dot(f(reshape(t .* u, 3, 1)).grad, u)
        s = sign(slope(a))
        sign(slope(b)) == -s || error("no sign change")
        for _ in 1:80
            m = (a + b) / 2
            sign(slope(m)) == s ? (a = m) : (b = m)
        end
        return (a + b) / 2 .* u
    end

    hydrogens(centers) = Molecule([Atom("H", c) for c in centers])
    of_kind(cps, kind) = filter(p -> p.kind === kind, cps)
    laplacian(p) = sum(p.eigenvalues)
    # The ellipticity, the kinetic-energy density of the field `f` and Abramov's approximation at the bond point
    # `p`; the reference values are the oracle's, whose `G` and `V` are the approximate ones.
    # Measured on water and its dimer: at most 1.1e-7 from the oracle.
    function check_energy_densities(p, f; ellipticity, G, V)
        @test p.ellipticity ≈ ellipticity atol = 1.0e-6
        @test p.G > 0
        @test p.G ≈ only(f(reshape(collect(p.position), 3, 1)).tau) rtol = 1.0e-12
        @test p.V ≈ laplacian(p) / 4 - 2 * p.G rtol = 1.0e-12
        @test p.H ≈ p.G + p.V rtol = 1.0e-12
        @test p.G_abramov ≈ G atol = 1.0e-6
        @test 2 * hydrogen_bond_energy(p) ≈ V atol = 1.0e-6
    end
    # The distance of `x` to the nearest of `ys`.
    gap(x, ys) = minimum(y -> sqrt(sum(abs2, x .- y)), ys)
end

# Four equal Gaussians on the corners of a tetrahedron have every kind of critical point. Each lies on an
# axis of symmetry through the origin, where it is the zero of the derivative along one line.
@testitem "cp: model" setup = [TopologyModels] begin
    using QuantumEngine.Analysis: critical_points, poincare_hopf
    using Random: Xoshiro, shuffle
    M = TopologyModels
    corners = [[1.0, 1, 1], [1.0, -1, -1], [-1.0, 1, -1], [-1.0, -1, 1]] ./ sqrt(3)
    f = M.Gaussians([1.6 .* c for c in corners])
    mol = M.hydrogens(f.centers)
    axes6 = [s .* e for e in ([1.0, 0, 0], [0, 1.0, 0], [0, 0, 1.0]) for s in (1, -1)]
    known = (
        nacp = [M.zero_along(f, c, 1.3, 1.7) for c in corners],
        bcp = [M.zero_along(f, u, 0.6, 1.2) for u in axes6],
        rcp = [M.zero_along(f, -c, 0.2, 0.7) for c in corners],
        ccp = [zeros(3)],
    )
    seeds = vec([[x, y, z] for x in -1.6:0.4:1.6, y in -1.6:0.4:1.6, z in -1.6:0.4:1.6])
    cps = critical_points(f, mol; seeds)
    @test length(cps) == 15
    @test poincare_hopf(cps) == 1
    for (kind, xs) in pairs(known)
        found = [p.position for p in M.of_kind(cps, kind)]
        @test length(found) == length(xs)
        # Measured: below 1e-15.
        @test maximum(x -> M.gap(x, found), xs) <= 1.0e-8
    end
    @test all(p -> issorted(p.eigenvalues) && p.gradient_norm < 1.0e-6, cps)
    @test all(p -> isnan(p.G) && isnan(p.V) && isnan(p.H), cps)
    @test all(p -> isnan(p.ellipticity) == (p.kind !== :bcp), cps)
    # Neither the order of the seeds nor seeds that are not finite change anything.
    other = critical_points(f, mol; seeds = [[[NaN, 0, 0]]; shuffle(Xoshiro(3), seeds); [[0, Inf, 0]]])
    @test [p.position for p in other] == [p.position for p in cps]
    # The default seeds find the attractors and the bond points.
    @test length(critical_points(f, mol)) == 10
    # A singular matrix of second derivatives, or a vanishing density: nothing is found, and nothing fails.
    @test isempty(critical_points(M.flat, mol))
    @test isempty(critical_points(f, mol; seeds = [[40.0, 0, 0], [5.0, 0, 0]]))
    @test_throws "analysis: the gradient tolerance must be positive, got 0.0" critical_points(f, mol; tol = 0)
    @test_throws "analysis: a starting point has 3 coordinates, got 2" critical_points(f, mol; seeds = [[0.0, 0]])
end

@testitem "cp: h2" setup = [Fixtures, AnalysisRuns, TopologyModels] begin
    using QuantumEngine.Analysis: CriticalPoint, DensityAt, critical_points, poincare_hopf, hydrogen_bond_energy
    M = TopologyModels
    mol = Fixtures.h2()
    bs, scf = AnalysisRuns.rhf(:h2, mol, "sto-3g")
    r = critical_points(scf, bs, mol)
    @test r.complete && poincare_hopf(r.points) == 1
    @test [p.kind for p in r.points] == [:nacp, :nacp, :bcp]
    a, b, c = r.points
    @test a.position ≈ [0, 0, -0.61717] atol = 1.0e-4
    @test b.position ≈ [0, 0, 0.61717] atol = 1.0e-4
    @test c.position ≈ zeros(3) atol = 1.0e-8
    @test c.rho ≈ 0.255927 atol = 1.0e-5
    @test M.laplacian(c) ≈ -0.840816 atol = 1.0e-5
    @test c.ellipticity ≈ 0 atol = 1.0e-6
    # The orbital is even, so its gradient vanishes at the midpoint. The oracle reports the approximate G and V.
    @test c.G ≈ 0 atol = 1.0e-12
    @test c.V ≈ M.laplacian(c) / 4 atol = 1.0e-12
    @test c.H == c.G + c.V
    @test c.G_abramov ≈ 0.15607 atol = 1.0e-5
    @test hydrogen_bond_energy(c) ≈ -0.522345 / 2 atol = 1.0e-5
    wide = critical_points(scf, bs, mol; resolution = 0.5, margin = 6)
    @test [p.kind for p in wide.points] == [p.kind for p in r.points] && all(isapprox(p.position, q.position; atol = 1.0e-6) for (p, q) in zip(wide.points, r.points))
    @test_throws "analysis: 2 values at each of 252000 points need 4032000 bytes, above memory_limit_bytes = 1000" critical_points(scf, bs, mol; memory_limit_bytes = 1000)
    @test_throws "analysis: nworkers must be at least 1, got 0" critical_points(scf, bs, mol; nworkers = 0)
    # In Float32 the rounding error of the gradient needs a larger tolerance.
    m32 = Molecule([Atom("H", Float32.(x.position)) for x in mol.atoms])
    p32 = critical_points(DensityAt(scf.density, build_basis(mol, "sto-3g", Float32)), m32; tol = 1.0e-5)
    @test p32 isa Vector{CriticalPoint{Float32}}
    @test [p.kind for p in p32] == [:nacp, :nacp, :bcp]
    @test p32[3].rho ≈ c.rho atol = 1.0e-6
end

@testitem "cp: water" tags = [:checks] setup = [Fixtures, AnalysisRuns, TopologyModels] begin
    using QuantumEngine.Analysis: DensityAt, critical_points, poincare_hopf
    using QuantumEngine.Units: ANGSTROM_TO_BOHR
    M = TopologyModels
    mol = Fixtures.water()
    bs, scf = AnalysisRuns.rhf(:water, mol, "6-31g")
    r = critical_points(scf, bs, mol)
    @test r.complete && poincare_hopf(r.points) == 1
    @test [p.kind for p in r.points] == [:nacp, :nacp, :nacp, :bcp, :bcp]
    # The attractors in the order of y: hydrogen, oxygen at its nucleus, hydrogen.
    @test r.points[2].position == mol.atoms[1].position
    @test M.gap(r.points[1].position, [mol.atoms[3].position]) < 0.1
    @test M.gap(r.points[3].position, [mol.atoms[2].position]) < 0.1
    @test all(p -> p.gradient_norm < 1.0e-6, M.of_kind(r.points, :bcp))
    # The geometry and the values of the oracle's report test/oracle/captured/water_rhf_631g_aimqb.ext.
    x, z = 0.75701483610432152 * ANGSTROM_TO_BOHR, 0.58593220669305246 * ANGSTROM_TO_BOHR
    mol = Molecule([Atom("O", [0.0, 0, 0]), Atom("H", [x, 0, z]), Atom("H", [-x, 0, z])])
    bs, scf = AnalysisRuns.rhf(:water_reference, mol, "6-31g")
    r = critical_points(scf, bs, mol; resolution = 0.3)
    @test r.complete
    bonds = M.of_kind(r.points, :bcp)
    @test length(bonds) == 2
    f = DensityAt(scf, bs)
    for p in bonds
        @test p.rho ≈ 0.34885726 atol = 1.0e-6
        @test M.laplacian(p) ≈ -1.67292332 atol = 1.0e-5
        M.check_energy_densities(p, f; ellipticity = 0.02864713, G = 0.21756012, V = -0.85335107)
    end
end

@testitem "cp: benzene ring" tags = [:checks] setup = [Fixtures, AnalysisRuns, TopologyModels] begin
    using QuantumEngine.Analysis: critical_points, bond_paths, DensityAt, poincare_hopf
    M = TopologyModels
    mol = Fixtures.benzene()
    bs, scf = AnalysisRuns.rhf(:benzene, mol, "sto-3g")
    r = critical_points(scf, bs, mol; resolution = 0.3, nworkers = min(4, Threads.nthreads(:default)))
    @test r.complete && poincare_hopf(r.points) == 1
    @test length(M.of_kind(r.points, :nacp)) == 12
    @test length(M.of_kind(r.points, :bcp)) == 12
    ring = only(M.of_kind(r.points, :rcp))
    ρ = sort([p.rho for p in M.of_kind(r.points, :bcp)])
    # The values of the oracle's report test/oracle/captured/benzene_rhf_sto3g_aimqb.ext.
    @test ring.position ≈ sum(a -> a.position, mol.atoms) / 12 atol = 1.0e-6
    @test ring.rho ≈ 0.023667 atol = 1.0e-6
    @test M.laplacian(ring) ≈ 0.1555 atol = 1.0e-4
    @test all(x -> abs(x - 0.260762) <= 1.0e-5, ρ[1:6])
    @test all(x -> abs(x - 0.29031) <= 1.0e-5, ρ[7:12])
    # Six C–C and six C–H bonds, each once.
    paths = bond_paths(r.points, DensityAt(scf, bs), mol)
    @test all(p -> p.complete, paths)
    pairs = [p.bonded_atoms for p in paths]
    @test allunique(pairs)
    @test count(p -> mol.atoms[p[1]].Z == mol.atoms[p[2]].Z == 6, pairs) == 6
    @test count(p -> mol.atoms[p[1]].Z != mol.atoms[p[2]].Z, pairs) == 6
end

@testitem "cp: dimer" tags = [:checks] setup = [Fixtures, AnalysisRuns, TopologyModels] begin
    using QuantumEngine.Analysis: DensityAt, critical_points
    M = TopologyModels
    mol = Fixtures.water_dimer()
    bs, scf = AnalysisRuns.rhf(:water_dimer, mol, "sto-3g")
    r = critical_points(scf, bs, mol; resolution = 0.3)
    @test r.complete
    @test length(M.of_kind(r.points, :nacp)) == 6
    bonds = M.of_kind(r.points, :bcp)
    @test length(bonds) == 5
    h = argmin(p -> p.rho, bonds)
    # The values of the oracle's report test/oracle/captured/water_dimer_rhf_sto3g_aimqb.ext.
    @test h.position ≈ [0.2856, 0.1117, 0] atol = 1.0e-4
    @test h.rho ≈ 0.022754 atol = 1.0e-6
    @test M.laplacian(h) ≈ 0.105995 atol = 1.0e-5
    M.check_energy_densities(h, DensityAt(scf, bs); ellipticity = 0.01495591, G = 0.02291176, V = -0.0193247)
end

@testitem "cp: atom" tags = [:checks] setup = [Fixtures, AnalysisRuns] begin
    using QuantumEngine.Analysis: critical_points, bond_paths, DensityAt, poincare_hopf
    for (name, mol, run) in ((:h, Fixtures.h_atom(), AnalysisRuns.uhf), (:ne_shifted, Molecule([Atom("Ne", [0.1, -0.2, 0.3])]), AnalysisRuns.rhf))
        bs, scf = run(name, mol, "sto-3g")
        r = critical_points(scf, bs, mol)
        p = only(r.points)
        @test r.complete && poincare_hopf(r.points) == 1
        @test p.kind === :nacp
        @test p.position ≈ mol.atoms[1].position atol = 1.0e-8
        @test isempty(bond_paths(r.points, DensityAt(scf, bs), mol))
    end
end

@testitem "cp: ghost" tags = [:checks] setup = [Fixtures, AnalysisRuns] begin
    using QuantumEngine.Analysis: critical_points, bond_paths, DensityAt
    # A ghost at the midpoint of the bond and one off the axis are no attractors and end no path.
    mol = Molecule([Atom("H", [0.0, 0, -0.7]), Atom("H@", [0.0, 0, 0]), Atom("H", [0.0, 0, 0.7]), Atom("O@", [0.0, 2, 0])])
    bs, scf = AnalysisRuns.rhf(:h2_ghosts, mol, "sto-3g")
    r = critical_points(scf, bs, mol)
    @test r.complete
    @test [p.kind for p in r.points] == [:nacp, :nacp, :bcp]
    f = DensityAt(scf, bs)
    path = only(bond_paths(r.points, f, mol))
    @test path.complete && path.bonded_atoms == (1, 3)
    # Only ghosts: there is nothing for a path to end at.
    ghosts = Molecule([Atom("H@", a.position) for a in mol.atoms])
    @test_throws "analysis: a bond path needs a molecule with at least one nucleus" bond_paths(r.points, f, ghosts)
end

@testitem "path: h2" setup = [Fixtures, AnalysisRuns, TopologyModels] begin
    using QuantumEngine.Analysis: critical_points, bond_paths, DensityAt, _Ascent, _join_sides
    using StaticArrays: SVector
    mol = Fixtures.h2()
    bs, scf = AnalysisRuns.rhf(:h2, mol, "sto-3g")
    f = DensityAt(scf, bs)
    cps = critical_points(f, mol)
    path = only(bond_paths(cps, f, mol))
    @test path.complete
    @test path.bonded_atoms == (1, 2)
    @test path.path_length ≈ 1.4 atol = 1.0e-3
    @test path.distance ≈ 1.4 atol = 1.0e-14
    @test path.points[1] == mol.atoms[1].position
    @test path.points[end] == mol.atoms[2].position
    @test cps[3].position in path.points
    @test issorted(path.points; by = x -> x[3])
    # A path that runs out of steps says so and names the nearest atoms.
    short = only(bond_paths(cps, f, mol; max_steps = 1))
    @test !short.complete && short.bonded_atoms == (1, 2) && short.path_length < 0.3
    # A maximum farther from every nucleus than the capture radius stops the path too.
    M = TopologyModels
    g = M.Gaussians([[0.0, 0, -1.5], [0.0, 0, 1.5]])
    away = M.hydrogens([[0.0, 0.6, -1.5], [0.0, 0.6, 1.5]])
    stray = only(bond_paths(critical_points(g, away; seeds = [[0.0, 0, 0.1]]), g, away))
    @test !stray.complete && stray.bonded_atoms == (1, 2)
    @test stray.path_length ≈ 3 atol = 0.15
    # Two sides that reach the same nucleus join no two atoms.
    z = SVector(0.0, 0.0, 0.1)
    loop = _join_sides(_Ascent(f, mol, 0.07, [[z], [-z]], [z, -z], [2, 2]), zero(z), 1, 2)
    @test loop.bonded_atoms == (2, 2) && !loop.complete
    @test_throws "analysis: the step of a bond path must be finite and positive, got 0.0" bond_paths(cps, f, mol; step = 0)
    @test_throws "analysis: max_steps must not be negative, got -1" bond_paths(cps, f, mol; max_steps = -1)
end

@testitem "path: dimer" tags = [:checks] setup = [Fixtures, AnalysisRuns] begin
    using QuantumEngine.Analysis: critical_points, bond_paths, DensityAt
    mol = Fixtures.water_dimer()
    bs, scf = AnalysisRuns.rhf(:water_dimer, mol, "sto-3g")
    f = DensityAt(scf, bs)
    paths = bond_paths(critical_points(f, mol), f, mol)
    @test sort([p.bonded_atoms for p in paths]) == [(1, 2), (1, 3), (3, 4), (4, 5), (4, 6)]
    for p in paths
        @test p.complete
        a, b = p.bonded_atoms
        @test p.points[1] == mol.atoms[a].position && p.points[end] == mol.atoms[b].position
        # No line is shorter than the straight one; these bonds are nearly straight.
        @test p.distance <= p.path_length <= 1.02 * p.distance
    end
end

@testitem "cp: identical runs" tags = [:checks] setup = [Fixtures, AnalysisRuns] begin
    using QuantumEngine.Analysis: critical_points, bond_paths, DensityAt
    mol = Fixtures.water()
    bs, scf = AnalysisRuns.rhf(:water, mol, "6-31g")
    f = DensityAt(scf, bs)
    # `isequal`, because the ellipticity of an attractor is NaN; every other field is compared as by `==`.
    same(a, b) = length(a) == length(b) && all(i -> all(k -> isequal(getfield(a[i], k), getfield(b[i], k)), 1:fieldcount(eltype(a))), eachindex(a, b))
    for h in (0.3, 0.9)
        r = critical_points(scf, bs, mol; resolution = h)
        for n in 1:min(3, Threads.nthreads(:default))
            other = critical_points(scf, bs, mol; resolution = h, nworkers = n)
            @test same(r.points, other.points) && r.complete === other.complete
        end
        @test same(bond_paths(r.points, f, mol), bond_paths(r.points, f, mol))
    end
end

# The ring and cage points of helium atoms are no midpoints of atom pairs, so only the grid leads to them.
@testitem "cp: second search" tags = [:checks] setup = [AnalysisRuns, TopologyModels] begin
    using QuantumEngine.Analysis: critical_points, poincare_hopf, DensityAt, cube_grid, _molecule_seeds, _grid_seeds, _grid_gradient2
    M = TopologyModels
    ring = Molecule([Atom("He", 1.2 .* [cos(t), sin(t), 0.3sin(t)]) for t in (0.4, 0.4 + 2pi / 3, 0.4 + 4pi / 3)])
    cage = Molecule([Atom("He", 0.8 .* c) for c in ([1.0, 1, 1], [1.0, -1, -1], [-1.0, 1, -1], [-1.0, -1, 1])])
    kinds(cps) = [length(M.of_kind(cps, k)) for k in (:nacp, :bcp, :rcp, :ccp)]
    for (name, mol, h, again, last) in (
            (:he3, ring, 0.15, false, [3, 3, 1, 0]), (:he3, ring, 0.7, true, [3, 3, 1, 0]), (:he3, ring, 2.5, true, [3, 3, 0, 0]),
            (:he4, cage, 0.15, true, [4, 6, 4, 1]),
        )
        bs, scf = AnalysisRuns.rhf(name, mol, "sto-3g")
        f = DensityAt(scf, bs)
        grid = cube_grid(mol; resolution = h)
        rho, g2 = _grid_gradient2(f, grid, 1)
        # `again`: the starting points of the first search do not lead to every point.
        first = critical_points(f, mol; seeds = [_molecule_seeds(mol, Float64); _grid_seeds(grid, rho, g2, false)])
        @test (poincare_hopf(first) != 1) == again
        r = critical_points(scf, bs, mol; resolution = h)
        @test kinds(r.points) == last
        # A grid too coarse for the ring point is reported, not hidden.
        @test r.complete == (poincare_hopf(r.points) == 1) == (h < 2)
        two = critical_points(scf, bs, mol; resolution = h, nworkers = min(2, Threads.nthreads(:default)))
        @test [p.position for p in two.points] == [p.position for p in r.points]
    end
end
