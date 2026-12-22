# Aromaticity of the rings of planar model molecules, condensed Fukui indices and the dual descriptor.

@testmodule HomaModels begin
    using QuantumEngine
    using QuantumEngine.Units: ANGSTROM_TO_BOHR

    # A regular polygon of `n` atoms of the elements `syms` (cycled) with side `a` (Å), in bohr.
    function polygon(syms, n, a, T = Float64)
        R = a / (2 * sin(pi / n))
        return Molecule(
            [
                Atom(syms[mod1(k, length(syms))], T[R * cos(2pi * k / n), R * sin(2pi * k / n), 0] .* T(ANGSTROM_TO_BOHR)) for k in 1:n
            ]
        )
    end

    # Benzene: six carbons of side `a` Å, each with a hydrogen 1.08 Å outward.
    function benzene(a, T = Float64)
        R = a
        atoms = [Atom("C", T[R * cos(pi * k / 3), R * sin(pi * k / 3), 0] .* T(ANGSTROM_TO_BOHR)) for k in 1:6]
        for k in 1:6
            push!(atoms, Atom("H", T[(R + 1.08) * cos(pi * k / 3), (R + 1.08) * sin(pi * k / 3), 0] .* T(ANGSTROM_TO_BOHR)))
        end
        return Molecule(atoms)
    end

    # Two fused hexagons of side 1.40 Å: ten carbons.
    function naphthalene()
        r = 1.4
        c = r * cos(pi / 6)
        pts = Vector{Float64}[]
        for x0 in (-c, c), k in 0:5
            p = [x0 + r * cos(pi / 6 + k * pi / 3), r * sin(pi / 6 + k * pi / 3), 0.0]
            any(q -> sum(abs2, q - p) < 1.0e-6, pts) || push!(pts, p)
        end
        return Molecule([Atom("C", p .* ANGSTROM_TO_BOHR) for p in pts])
    end
end

@testitem "homa: benzene" setup = [HomaModels] begin
    using QuantumEngine.Analysis: homa
    r = homa(HomaModels.benzene(1.4))
    @test length(r) == 1
    @test r[1].ring == [1, 2, 3, 4, 5, 6]
    @test r[1].parameterized
    @test r[1].homa ≈ 1 - 257.7 * 0.012^2 atol = 1.0e-4
    @test r[1].geo < 1.0e-24
    @test r[1].homa ≈ 1 - r[1].en - r[1].geo
    @test eltype(r) === QuantumEngine.Analysis.RingHOMA{Float64}
    @test isconcretetype(eltype(r))
end

@testitem "homa: ideal length" tags = [:checks] setup = [HomaModels] begin
    using QuantumEngine.Analysis: homa
    @test only(homa(HomaModels.benzene(1.388))).homa ≈ 1 atol = 1.0e-12
    @test only(homa(HomaModels.benzene(1.388, Float32))).homa ≈ 1 atol = 1.0e-5
end

@testitem "homa: float32" tags = [:checks] setup = [HomaModels] begin
    using QuantumEngine.Analysis: homa, RingHOMA
    r = homa(HomaModels.benzene(1.4, Float32))
    @test r isa Vector{RingHOMA{Float32}}
    @test only(r).homa ≈ 1 - 257.7 * 0.012^2 atol = 1.0e-4
end

@testitem "homa: pyridine" setup = [HomaModels] begin
    using QuantumEngine.Analysis: homa
    mol = HomaModels.polygon(["N", "C", "C", "C", "C", "C"], 6, 1.4)
    r = only(homa(mol))
    @test r.ring == [1, 2, 3, 4, 5, 6]
    @test r.parameterized
    # Two CN bonds (1.334, 93.52) and four CC bonds (1.388, 257.7) at 1.40 Å.
    d = [sqrt(93.52) * (1.334 - 1.4), sqrt(257.7) * (1.388 - 1.4), sqrt(257.7) * (1.388 - 1.4), sqrt(257.7) * (1.388 - 1.4), sqrt(257.7) * (1.388 - 1.4), sqrt(93.52) * (1.334 - 1.4)]
    m = sum(d) / 6
    @test r.en ≈ m^2 rtol = 1.0e-9
    @test r.geo ≈ sum(abs2, d .- m) / 6 rtol = 1.0e-9
    @test r.homa ≈ 1 - m^2 - sum(abs2, d .- m) / 6 rtol = 1.0e-9
end

@testitem "homa: naphthalene" tags = [:checks] setup = [HomaModels] begin
    using QuantumEngine.Analysis: homa
    r = homa(HomaModels.naphthalene())
    @test length(r) == 2
    @test all(x -> length(x.ring) == 6 && x.parameterized, r)
    @test length(union(r[1].ring, r[2].ring)) == 10
    @test length(intersect(r[1].ring, r[2].ring)) == 2
end

@testitem "homa: not parameterized" tags = [:checks] setup = [HomaModels] begin
    using QuantumEngine.Analysis: homa
    r = only(homa(HomaModels.polygon(["B", "C", "C", "C", "C", "C"], 6, 1.4)))
    @test !r.parameterized
    @test r.ring == [1, 2, 3, 4, 5, 6]
    @test isnan(r.homa) && isnan(r.en) && isnan(r.geo)
end

@testitem "homa: ring sizes" tags = [:checks] setup = [HomaModels] begin
    using QuantumEngine.Analysis: homa
    for n in (3, 8)
        mol = HomaModels.polygon(["C"], n, 1.4)
        @test only(homa(mol; bonds = [(k, mod1(k + 1, n)) for k in 1:n])).ring == collect(1:n)
    end
    mol = HomaModels.polygon(["C"], 9, 1.4)
    @test isempty(homa(mol; bonds = [(k, mod1(k + 1, 9)) for k in 1:9]))
end

@testitem "homa: no rings" tags = [:checks] setup = [HomaModels] begin
    using QuantumEngine.Analysis: homa
    chain = Molecule([Atom("C", [0.0, 0.0, 0.0]), Atom("C", [2.7, 0.0, 0.0]), Atom("C", [5.4, 0.0, 0.0])])
    @test isempty(homa(chain))
    @test homa(chain) isa Vector
    @test isempty(homa(chain; bonds = Tuple{Int, Int}[]))
end

@testitem "homa: bond input" setup = [HomaModels] begin
    using QuantumEngine.Analysis: homa
    using OffsetArrays: OffsetVector
    mol = HomaModels.benzene(1.4)
    default = homa(mol)
    ring = [(k, mod1(k + 1, 6)) for k in 1:6]
    given = homa(mol; bonds = ring)
    @test given[1].ring == default[1].ring && given[1].homa == default[1].homa
    # Any order, direction and container of the pairs gives the same rings.
    @test homa(mol; bonds = reverse(ring))[1].homa == default[1].homa
    @test homa(mol; bonds = [(j, i) for (i, j) in reverse(ring)])[1].ring == default[1].ring
    @test homa(mol; bonds = OffsetVector(ring, -3))[1].ring == default[1].ring
    @test homa(mol; bonds = view([ring; ring], 1:6))[1].ring == default[1].ring
    # A bond given twice, also in both directions, counts once.
    @test [r.ring for r in homa(mol; bonds = [ring; [(j, i) for (i, j) in ring]])] == [default[1].ring]
    @test homa(mol; bonds = [[i, j] for (i, j) in ring])[1].ring == default[1].ring
    # Atoms 7 to 12 are hydrogens: with the ring bonds missing there is no ring.
    @test isempty(homa(mol; bonds = ring[1:5]))
end

@testitem "homa: bond order" tags = [:checks] setup = [HomaModels] begin
    using QuantumEngine.Analysis: homa
    using Random: Xoshiro, shuffle
    mol = HomaModels.naphthalene()
    bonds = [(i, j) for i in 1:10 for j in (i + 1):10 if sum(abs2, mol.atoms[i].position - mol.atoms[j].position) < 3.0^2]
    base = homa(mol; bonds)
    @test length(base) == 2
    for seed in 1:5
        r = homa(mol; bonds = shuffle(Xoshiro(seed), bonds))
        @test [x.ring for x in r] == [x.ring for x in base]
        @test [x.homa for x in r] == [x.homa for x in base]
    end
end

@testitem "homa: errors" tags = [:checks] setup = [HomaModels] begin
    using QuantumEngine.Analysis: homa
    mol = HomaModels.polygon(["C"], 6, 1.4)
    @test_throws "analysis: bond (1, 7) names an atom outside 1:6" homa(mol; bonds = [(1, 7)])
    @test_throws "analysis: bond (0, 2) names an atom outside 1:6" homa(mol; bonds = [(0, 2)])
    @test_throws "analysis: bond (3, 3) joins an atom to itself" homa(mol; bonds = [(3, 3)])
    @test_throws "analysis: a bond is a pair of atom indices, got 3 entries" homa(mol; bonds = [(1, 2, 3)])
    ghost = Molecule([Atom("C", [0.0, 0.0, 0.0]), Atom("H@", [2.0, 0.0, 0.0])])
    @test_throws "analysis: bond (1, 2) has a ghost atom" homa(ghost; bonds = [(1, 2)])
    @test isempty(homa(ghost))
end

@testitem "homa: bond types" tags = [:checks] setup = [HomaModels] begin
    using QuantumEngine.Analysis: homa
    # Optimal length (Å) and constant of each bond type of the table.
    table = Dict(
        "CC" => (1.388, 257.7), "CN" => (1.334, 93.52), "CO" => (1.265, 157.38),
        "CS" => (1.677, 94.09), "NN" => (1.309, 130.33), "NO" => (1.248, 57.21),
    )
    key(a, b) = join(sort([a, b]))
    # Hexagons whose bonds all have length 1.40 Å, in both atom orders where the elements differ.
    for syms in (
            ["C", "O"], ["O", "C"], ["C", "S"], ["S", "C"], ["N"], ["N", "O"], ["O", "N"],
            ["C", "C", "O", "N", "N", "O"], ["O", "N", "N", "O", "C", "C"], ["C", "S", "C", "N", "C", "N"], ["N", "C", "N", "C", "S", "C"],
        )
        full = [syms[mod1(k, length(syms))] for k in 1:6]
        mol = HomaModels.polygon(full, 6, 1.4)
        r = only(homa(mol; bonds = [(k, mod1(k + 1, 6)) for k in 1:6]))
        d = [sqrt(table[key(full[k], full[mod1(k + 1, 6)])][2]) * (table[key(full[k], full[mod1(k + 1, 6)])][1] - 1.4) for k in 1:6]
        m = sum(d) / 6
        @test r.parameterized
        @test r.en ≈ m^2 rtol = 1.0e-9
        @test r.geo ≈ sum(abs2, d .- m) / 6 atol = 1.0e-12
        @test r.homa ≈ 1 - m^2 - sum(abs2, d .- m) / 6 rtol = 1.0e-9
    end
end

@testitem "homa: several shortest rings" tags = [:checks] begin
    using QuantumEngine.Analysis: homa
    # Cube: each bond lies in two four-membered rings, the six faces.
    cube = Molecule([Atom("C", [1.4 * x, 1.4 * y, 1.4 * z]) for z in 0:1 for y in 0:1 for x in 0:1])
    edges = [(i, j) for i in 1:8 for j in (i + 1):8 if count_ones((i - 1) ⊻ (j - 1)) == 1]
    @test length(edges) == 12
    @test [r.ring for r in homa(cube; bonds = edges)] == [[1, 2, 4, 3], [1, 2, 6, 5], [1, 3, 7, 5], [2, 4, 8, 6], [3, 4, 8, 7], [5, 6, 8, 7]]
    # Carbon frame of norbornane: the two five-membered rings, not the six-membered one around the cage.
    nb = Molecule([Atom("C", [1.0 * k, k^2 % 7 * 0.3, 0.0]) for k in 1:7])
    frame = [(1, 2), (2, 3), (3, 4), (4, 5), (5, 6), (6, 1), (1, 7), (7, 4)]
    @test [r.ring for r in homa(nb; bonds = frame)] == [[1, 2, 3, 4, 7], [1, 6, 5, 4, 7]]
end

@testitem "homa: non-finite position" tags = [:checks] begin
    using QuantumEngine.Analysis: homa
    for bad in (NaN, Inf, -Inf)
        mol = Molecule([Atom("C", [0.0, 0.0, 0.0]), Atom("C", [bad, 0.0, 0.0])])
        @test_throws "analysis: atom 2 has a position that is not finite" homa(mol)
        @test_throws "analysis: atom 2 has a position that is not finite" homa(mol; bonds = [(1, 2)])
    end
end

@testmodule FukuiRuns begin
    using QuantumEngine.SCF: SCFResult

    # `scf` with other orbitals, orbital energies or occupations.
    function changed(scf::SCFResult; C = scf.mo_coefficients, energies = scf.mo_energies, occupations = scf.occupations)
        return SCFResult(
            scf.reference, scf.energy, scf.iterations, scf.density, scf.fock, C, energies, occupations, scf.n_alpha, scf.n_beta,
            scf.energy_components, scf.history,
        )
    end

    # `scf` with the orbitals `i` and `j` rotated into each other by the angle `t`.
    function rotated(scf, i, j, t)
        C = copy(scf.mo_coefficients[1])
        C[:, i], C[:, j] = cos(t) * C[:, i] + sin(t) * C[:, j], cos(t) * C[:, j] - sin(t) * C[:, i]
        return changed(scf; C = (C,))
    end
end

@testitem "fukui: water" setup = [Fixtures, AnalysisRuns] begin
    using QuantumEngine.Analysis: condensed_fukui
    using QuantumEngine.Integrals: overlap
    using QuantumEngine.Units: ANGSTROM_TO_BOHR
    using LinearAlgebra: Symmetric
    using OffsetArrays: OffsetMatrix
    # The geometry of the oracle's timing case, bench/oracle_cases/water.xyz.
    x, z = 0.75701483610432152, 0.58593220669305246
    mol = Molecule([Atom("O", zeros(3)), Atom("H", [x, 0, z] .* ANGSTROM_TO_BOHR), Atom("H", [-x, 0, z] .* ANGSTROM_TO_BOHR)])
    bs, scf = AnalysisRuns.rhf(:oracle_water, mol, "6-31g")
    S = overlap(bs)
    q = condensed_fukui(scf, S, bs, mol)
    # The oracle's values (kernel `dual_total` of the timing harness, bench/results/oracle_cache).
    oracle = (; f_plus = [-0.12365909794370927, 0.5618295489717378, 0.5618295489719723], f_minus = [1.0, 0.0, 0.0])
    println("fukui: water: ", q, ", against the oracle ", maximum(abs, q.f_plus - oracle.f_plus), " ", maximum(abs, q.f_minus - oracle.f_minus))
    @test q.f_plus ≈ oracle.f_plus atol = 1.0e-6
    @test q.f_minus ≈ oracle.f_minus atol = 1.0e-6
    l = condensed_fukui(scf, S, bs, mol; scheme = :lowdin)
    # The HOMO and LUMO are the orbitals 5 and 6; the functions of the atoms are 1:9, 10:11 and 12:13.
    share(k) = (x = abs2.(sqrt(Symmetric(S)) * scf.mo_coefficients[1][:, k]); [sum(x[r]) for r in (1:9, 10:11, 12:13)])
    println("fukui: water: Löwdin ", l)
    @test l.f_plus ≈ share(6) atol = 1.0e-12
    @test l.f_minus ≈ share(5) atol = 1.0e-12
    for x in (q, l)
        @test sum(x.f_plus) ≈ 1 atol = 1.0e-12
        @test sum(x.f_minus) ≈ 1 atol = 1.0e-12
        @test x.delta == x.f_plus - x.f_minus
    end
    @test condensed_fukui(scf, OffsetMatrix(S, -3:9, 2:14), bs, mol) == q
end

@testitem "dual: n2" setup = [Fixtures, AnalysisRuns, FukuiRuns] begin
    using QuantumEngine.Analysis: CubeGrid, condensed_fukui, dual_descriptor
    using QuantumEngine.Integrals: overlap
    mol = Fixtures.n2()
    bs, scf = AnalysisRuns.rhf(:n2, mol, "sto-3g")
    ε = scf.mo_energies[1]
    println("dual: n2: energies ", ε[5:9])
    # The LUMO is the π* pair, the orbitals 8 and 9.
    @test abs(ε[9] - ε[8]) < 1.0e-6
    g = CubeGrid([0.0, 0.0, 0.3], [0.3, 0.3, 0.9], (6, 6, 3))
    d = dual_descriptor(scf, bs, g)
    value(f, x, y, z) = f[(x * 6 + y) * 3 + z + 1]
    # Points at 1.5 bohr from the axis: (5, 0), (3, 4), (4, 3) and (0, 5) steps.
    spread = maximum(maximum(abs(value(f, x, y, z) - value(f, 5, 0, z)) for (x, y) in ((3, 4), (4, 3), (0, 5))) for f in (d.f_plus, d.delta), z in 0:2)
    println("dual: n2: spread around the axis ", spread, ", f⁺ there ", value(d.f_plus, 5, 0, 0))
    @test value(d.f_plus, 5, 0, 0) > 1.0e-3
    @test spread <= 1.0e-10
    @test d.delta == d.f_plus - d.f_minus
    @test all(>=(0), d.f_plus) && all(>=(0), d.f_minus)
    # Another choice of orbitals inside the pair changes nothing; one orbital of it alone does.
    r = dual_descriptor(FukuiRuns.rotated(scf, 8, 9, 0.7), bs, g)
    @test maximum(abs, r.f_plus - d.f_plus) <= 1.0e-13
    alone = scf.mo_coefficients[1][:, 8]
    @test maximum(abs, QuantumEngine.Analysis.evaluate_density((alone * alone',), bs, g).rho[1] - d.f_plus) > 1.0e-2
    @test condensed_fukui(scf, overlap(bs), bs, mol).f_plus ≈ [0.5, 0.5] atol = 1.0e-8
    @test dual_descriptor(scf, bs, g; nworkers = min(4, Threads.nthreads(:default))).delta == d.delta
end

@testitem "dual: files" setup = [Fixtures] begin
    using QuantumEngine.Analysis: CubeGrid, DualDescriptor, read_cube, write_dual_files
    mol = Fixtures.h2()
    g = CubeGrid([0.0, 0.0, 0.0], [0.5, 0.5, 0.5], (1, 1, 2))
    mktempdir() do dir
        write_dual_files(dir, DualDescriptor(g, [0.5, 0.25], [0.125, 1.0], [0.375, -0.75]), mol)
        @test sort(readdir(dir)) == ["dual_descriptor.cube", "fukui_minus.cube", "fukui_plus.cube"]
        for (name, data, title, subtitle) in (
                ("dual_descriptor.cube", [0.375, -0.75], "Tognetti-Joubert Dual Descriptor Delta f(r)", "> 0 (Blue): Electrophilic Site | < 0 (Red): Nucleophilic Site"),
                ("fukui_plus.cube", [0.5, 0.25], "Electrophilic Fukui Function f+(r) [LUMO Density]", "Propensity for nucleophilic attack"),
                ("fukui_minus.cube", [0.125, 1.0], "Nucleophilic Fukui Function f-(r) [HOMO Density]", "Propensity for electrophilic attack"),
            )
            c = read_cube(joinpath(dir, name))
            @test c.data == data
            @test (c.title, c.subtitle) == (title, subtitle)
        end
    end
end

@testitem "dual: integral" tags = [:checks] setup = [Fixtures, AnalysisRuns] begin
    using QuantumEngine.Analysis: cube_grid, dual_descriptor
    mol = Fixtures.water()
    bs, scf = AnalysisRuns.rhf(:water, mol, "6-31g")
    g = cube_grid(mol; resolution = 0.2, margin = 8.0)
    d = dual_descriptor(scf, bs, g; nworkers = min(4, Threads.nthreads(:default)))
    total(f) = sum(f) * prod(g.step)
    println("dual: integral: ", length(g), " points, Δf ", total(d.delta), " f⁺ - 1 ", total(d.f_plus) - 1, " f⁻ - 1 ", total(d.f_minus) - 1)
    # Measured: 5.4e-5, 3.0e-5 and -2.4e-5. At a spacing of 0.3 bohr Δf integrates to -2.9e-3.
    @test abs(total(d.delta)) <= 1.0e-4
    @test total(d.f_plus) ≈ 1 atol = 1.0e-4
    @test total(d.f_minus) ≈ 1 atol = 1.0e-4
end

# Both frontier orbitals of benzene are pairs. The oracle's shares of one orbital of the HOMO pair are 1/3, 1/12, 1/12, …
@testitem "fukui: benzene" tags = [:checks] setup = [Fixtures, AnalysisRuns, FukuiRuns] begin
    using QuantumEngine.Analysis: condensed_fukui
    using QuantumEngine.Integrals: overlap
    mol = Fixtures.benzene()
    bs, scf = AnalysisRuns.rhf(:benzene, mol, "sto-3g")
    S = overlap(bs)
    ε = scf.mo_energies[1]
    println("fukui: benzene: gap ", ε[22] - ε[21], " splittings ", ε[21] - ε[20], " ", ε[23] - ε[22], " next ", ε[20] - ε[19], " ", ε[24] - ε[23])
    expected = [a.Z == 6 ? 1 / 6 : 0.0 for a in mol.atoms]
    for scheme in (:mulliken, :lowdin), run in (scf, FukuiRuns.rotated(FukuiRuns.rotated(scf, 20, 21, 0.4), 22, 23, 1.1))
        q = condensed_fukui(run, S, bs, mol; scheme)
        println("fukui: benzene: ", scheme, " ", maximum(abs, q.f_plus - expected), " ", maximum(abs, q.f_minus - expected))
        @test q.f_plus ≈ expected atol = 1.0e-5
        @test q.f_minus ≈ expected atol = 1.0e-5
    end
end

@testitem "fukui: degeneracy limit" tags = [:checks] setup = [Fixtures, AnalysisRuns, FukuiRuns] begin
    using QuantumEngine.Analysis: _frontier_orbitals
    bs, scf = AnalysisRuns.rhf(:water, Fixtures.water(), "6-31g")
    C = scf.mo_coefficients[1]
    # Occupied: 1 to 5. The gap is 1, so neighbors up to 0.02 apart belong together; -0.034 is within 0.02 of -0.017 only.
    ε = [-20.0, -1.0, -0.034, -0.017, 0.0, 1.0, 1.019, 1.041, 2.0, 2.0, 3.0, 4.0, 5.0]
    homo, lumo = _frontier_orbitals(FukuiRuns.changed(scf; energies = (ε,)), bs)
    @test homo == C[:, 3:5]
    @test lumo == C[:, 6:7]
    # Sets that reach the first and the last orbital.
    homo, lumo = _frontier_orbitals(FukuiRuns.changed(scf; energies = ([zeros(5); ones(8)],)), bs)
    @test homo == C[:, 1:5] && lumo == C[:, 6:13]
end

@testitem "dual: float32" tags = [:checks] setup = [Fixtures] begin
    using QuantumEngine.Analysis: condensed_fukui, cube_grid, dual_descriptor
    using QuantumEngine.Integrals: overlap
    using QuantumEngine.SCF: HartreeFock, PackedJK, RestrictedReference, SCFOptions, run_scf
    a, b = map((Float64, Float32)) do T
        mol = Molecule([Atom(a.Z == 8 ? "O" : "H", T.(a.position)) for a in Fixtures.water().atoms])
        bs = build_basis(mol, "sto-3g", T)
        scf = run_scf(RestrictedReference(), mol, bs, HartreeFock(PackedJK()); options = SCFOptions{T}())
        d = dual_descriptor(scf, bs, cube_grid(mol; resolution = 0.8, margin = 2.0))
        (d.delta, condensed_fukui(scf, overlap(bs), bs, mol; scheme = :lowdin).delta)
    end
    println("dual: float32: ", maximum(abs, b[1] - a[1]), " ", maximum(abs, b[2] - a[2]))
    @test b[1] isa Vector{Float32} && b[2] isa Vector{Float32}
    @test b[1] ≈ a[1] atol = 1.0e-4
    @test b[2] ≈ a[2] atol = 1.0e-4
end

@testitem "dual: errors" tags = [:checks] setup = [Fixtures, AnalysisRuns, FukuiRuns] begin
    using QuantumEngine.Analysis: condensed_fukui, cube_grid, dual_descriptor
    using QuantumEngine.Integrals: overlap
    mol = Fixtures.water()
    bs, scf = AnalysisRuns.rhf(:water, mol, "6-31g")
    S, g = overlap(bs), cube_grid(mol; resolution = 2.0)
    @test_throws "analysis: the scheme of the condensed Fukui indices is :mulliken or :lowdin, got :npa" condensed_fukui(scf, S, bs, mol; scheme = :npa)
    @test_throws "analysis: the overlap matrix must be 13 × 13, got 12 × 13" condensed_fukui(scf, S[1:12, :], bs, mol)
    @test_throws "analysis: the molecule has 2 atoms, but the basis has functions on more" condensed_fukui(scf, S, bs, Molecule(mol.atoms[1:2]; multiplicity = 2))
    @test_throws "analysis: the condensed Fukui indices are not finite" condensed_fukui(scf, S .* NaN, bs, mol)
    @test_throws "above memory_limit_bytes = 100" dual_descriptor(scf, bs, g; memory_limit_bytes = 100)
    @test_throws "analysis: nworkers must be at least 1, got 0" dual_descriptor(scf, bs, g; nworkers = 0)
    @test_throws "analysis: the orbitals have 13 coefficients, but the basis has 7 functions" dual_descriptor(scf, build_basis(mol, "sto-3g"), g)
    broken(; kw...) = dual_descriptor(FukuiRuns.changed(scf; kw...), bs, g)
    @test_throws "full up to the HOMO and empty above it, but orbital 5 holds 1.5 electrons" broken(occupations = ([2.0, 2, 2, 2, 1.5, 0.5, 0, 0, 0, 0, 0, 0, 0],))
    @test_throws "full up to the HOMO and empty above it, but orbital 5 holds 0.0 electrons" broken(occupations = ([2.0, 2, 2, 2, 0, 2, 0, 0, 0, 0, 0, 0, 0],))
    @test_throws "analysis: the Fukui function f⁻ needs an occupied orbital" broken(occupations = (zeros(13),))
    @test_throws "analysis: the Fukui functions need a LUMO above the HOMO, but the gap is 0.0 hartree" broken(energies = (zeros(13),))
    # Helium in a minimal basis has no virtual orbital.
    he = Molecule([Atom("He", [0.0, 0.0, 0.0])])
    bs_he, scf_he = AnalysisRuns.rhf(:he, he, "sto-3g")
    @test_throws "analysis: the Fukui function f⁺ needs a virtual orbital, but the basis has none" condensed_fukui(scf_he, overlap(bs_he), bs_he, he)
    for run in (AnalysisRuns.uhf, AnalysisRuns.rohf)
        o2 = Fixtures.o2_triplet()
        b, r = run(:o2, o2, "sto-3g")
        @test_throws "analysis: the Fukui functions of the frontier orbitals are defined here for a closed shell only" condensed_fukui(r, overlap(b), b, o2)
        @test_throws "analysis: the Fukui functions of the frontier orbitals are defined here for a closed shell only" dual_descriptor(r, b, cube_grid(o2; resolution = 2.0))
    end
end
