# Aromaticity of the rings of planar model molecules.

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
