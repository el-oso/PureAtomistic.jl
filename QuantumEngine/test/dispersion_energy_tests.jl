# The D3(BJ) energy against published values (`test/reference/d3/values.toml`) and its limits.

@testitem "d3: published energies" setup = [D3Cases] begin
    using QuantumEngine.Dispersion: d3_parameters, dispersion_energy, dispersion_energy!, D3Workspace
    # Class (a): the printed digits, 1e-8.
    for name in ("ethene-ethyne", "ethene", "ethyne"), word in (:pbe, :b3lyp)
        c = D3Cases.entry(name)
        E = dispersion_energy(d3_parameters(word), D3Cases.molecule(c))
        @test abs(E - c["energy_$word"]) < 1.0e-8
    end
    c = D3Cases.entry("CO2, linear, 1 Å")
    @test abs(dispersion_energy(D3Cases.parameters(c), D3Cases.molecule(c)) - c["energy"]) < 1.0e-8
    # Energies per atom printed to 15 digits.
    for name in ("SiH4", "PbH4-BiH3", "MB16_43_01")
        c = D3Cases.entry(name)
        mol = D3Cases.molecule(c)
        ws = D3Workspace{Float64}(mol)
        E = dispersion_energy!(ws, D3Cases.parameters(c), mol)
        e = c["atom_energies"]
        println("d3 $(name): E − published $(E - sum(e)), max per atom $(maximum(abs, ws.energies - e))")
        @test abs(E - sum(e)) < 1.0e-9
        @test maximum(abs, ws.energies - e) < 1.0e-9
    end
end

@testitem "d3: coordination numbers" setup = [D3Cases] tags = [:checks] begin
    using QuantumEngine.Dispersion: D3Workspace, dispersion_energy!, _neighbor
    for name in ("SiH4", "PbH4-BiH3", "MB16_43_01")
        c = D3Cases.entry(name)
        mol = D3Cases.molecule(c)
        ws = D3Workspace{Float64}(mol)
        dispersion_energy!(ws, D3Cases.parameters(c), mol)
        println("d3 $(name): max |CN − published| = $(maximum(abs, ws.coordination - c["coordination"]))")
        @test maximum(abs, ws.coordination - c["coordination"]) < 1.0e-8
    end
    # The covalent radii carry a factor 4/3; without it the neighbors of a bonded atom count for a fraction.
    c = D3Cases.entry("SiH4")
    mol = D3Cases.molecule(c)
    ws = D3Workspace{Float64}(mol)
    r = [sqrt(sum(abs2, mol.atoms[1].position - mol.atoms[j].position)) for j in 2:5]
    unscaled = sum(_neighbor(r[j - 1], 3 * (ws.radii[1] + ws.radii[j]) / 4) for j in 2:5)
    @test abs(unscaled - c["coordination"][1]) > 0.1
end

@testitem "d3: c6" setup = [D3Cases] tags = [:checks] begin
    using QuantumEngine.Dispersion: D3Workspace, dispersion_energy!
    for name in ("SiH4", "PbH4-BiH3", "MB16_43_01")
        c = D3Cases.entry(name)
        mol = D3Cases.molecule(c)
        ws = D3Workspace{Float64}(mol)
        dispersion_energy!(ws, D3Cases.parameters(c), mol)
        published = reduce(hcat, c["c6"])
        d = maximum(abs.(D3Cases.c6_matrix(ws) ./ published .- 1))
        println("d3 $(name): max relative |C6 − published| = $(d)")
        @test d < 1.0e-8
    end
end

@testitem "d3: larger systems" setup = [D3Cases] tags = [:checks] begin
    using QuantumEngine.Dispersion: D3Workspace, dispersion_energy, dispersion_energy!, dispersion_gradient!
    c = D3Cases.entry("C120H28")
    mol = D3Cases.molecule(c)
    G = zeros(3, 148)
    E = dispersion_gradient!(G, D3Workspace{Float64}(mol), D3Cases.parameters(c), mol)
    println("d3 C120H28: E − published $(E - c["energy"])")
    # Class (a): the source compares the energy and the six printed components at 1e-7.
    @test abs(E - c["energy"]) < 1.0e-7
    @test all(abs(G[k, a] - x) < 1.0e-7 for ((a, k), x) in zip(c["gradient_entries"], c["gradient_values"]))
    c = D3Cases.entry("C6H5I-CH3SH")
    mol = D3Cases.molecule(c)
    E = dispersion_energy(D3Cases.parameters(c), mol)
    println("d3 C6H5I-CH3SH: E − published $(E - sum(c["atom_energies"]))")
    @test abs(E - sum(c["atom_energies"])) < 1.0e-9
end

# The coordination numbers of the lanthanum atoms in the cage are far above every reference, where the weights of the plain formula are 0/0.
@testitem "d3: metals in a cage" setup = [D3Cases] tags = [:checks] begin
    using QuantumEngine.Dispersion: D3Workspace, dispersion_energy!, dispersion_gradient!
    c = D3Cases.entry("La3N@C80")
    mol = D3Cases.molecule(c)
    ws = D3Workspace{Float64}(mol)
    E = dispersion_energy!(ws, D3Cases.parameters(c), mol)
    e = c["atom_energies"]
    println("d3 La3N@C80: CN $(maximum(ws.coordination)), E − published $(E - sum(e)), max relative per atom $(maximum(abs, ws.energies ./ e .- 1))")
    @test maximum(ws.coordination) > 17
    # Class (a): the relative tolerance of the source.
    @test maximum(abs, ws.energies ./ e .- 1) < 1.0e-6
    G = zeros(3, 84)
    dispersion_gradient!(G, ws, D3Cases.parameters(c), mol)
    @test all(isfinite, G)
    # In Float32 the exponents of the far references, down to about −370, lie below the smallest exponential.
    ws32 = D3Workspace{Float32}(mol)
    E32 = dispersion_energy!(ws32, QuantumEngine.Dispersion.D3BJ{Float32}(1, 2.4, 0.63, 5), mol)
    @test isapprox(E32, E; rtol = 1.0e-4)
end

@testitem "d3: limits" setup = [Fixtures, D3Cases] tags = [:checks] begin
    using QuantumEngine.Dispersion: D3BJ, D3Workspace, d3_parameters, dispersion_energy, dispersion_energy!
    # Two atoms far apart: the undamped series, with an `s6` that is not 1.
    d3, r = d3_parameters(:b2plyp), 200.0
    pair = Molecule([Atom("C", [0.0, 0.0, 0.0]), Atom("O", [0.0, 0.0, r])])
    ws = D3Workspace{Float64}(pair)
    E = dispersion_energy!(ws, d3, pair)
    c6 = D3Cases.c6_matrix(ws)[1, 2]
    q = (ws.root[1] * ws.root[2])^2
    f = d3.a1 * sqrt(q) + d3.a2
    @test isapprox(E, -d3.s6 * c6 / r^6 - d3.s8 * q * c6 / r^8; rtol = max(f^6 / r^6, 64 * eps()))
    # Linear in each weight; class (b), sums of 6 pairs.
    water = Fixtures.h3o_plus()
    e(s6, s8) = dispersion_energy(D3BJ(s6, s8, d3.a1, d3.a2), water)
    @test isapprox(e(0.64, 0.9147), 0.64 * e(1.0, 0.0) + 0.9147 * e(0.0, 1.0); rtol = 64 * eps())
    @test isapprox(dispersion_energy(d3, water), e(0.64, 0.9147); rtol = 8 * eps())
    @test iszero(dispersion_energy(d3, Molecule([Atom("H", [0.0, 0.0, 0.0])]; multiplicity = 2)))
    # Two heavy atoms far inside each other: the exponent of the coordination number is about −1000, and each counts as one full neighbor.
    for T in (Float64, Float32)
        close_pair = D3Workspace{T}(Molecule([Atom("Cs", [0.0, 0.0, 0.0]), Atom("Cs", [0.0, 0.0, 0.15])]))
        dispersion_energy!(close_pair, d3_parameters(:pbe, T), Molecule([Atom("Cs", [0.0, 0.0, 0.0]), Atom("Cs", [0.0, 0.0, 0.15])]))
        @test all(isapprox.(close_pair.coordination, 1; rtol = 8 * eps(T)))
    end
    # A ghost atom takes no part.
    ghost = Molecule([water.atoms; Atom("Bq-C", [1.0, 1.0, 1.0])]; charge = 1)
    @test isapprox(dispersion_energy(d3, ghost), dispersion_energy(d3, water); rtol = 8 * eps())
    @test_throws "dispersion: there are no D3 reference data for Fr (atom 2, Z = 87); they end at Z = 86" D3Workspace{Float64}(
        Molecule([Atom("H", [0.0, 0.0, 0.0]), Atom("Fr", [0.0, 0.0, 4.0])])
    )
    @test_throws "dispersion: atoms 1 and 2 lie at the same place" dispersion_energy(d3, Molecule([Atom("H", [0.0, 0.0, 0.0]), Atom("H", [0.0, 0.0, 0.0])]))
    @test_throws "dispersion: the D3Workspace was made for 2 atoms, the molecule has 4" dispersion_energy!(ws, d3, water)
    @test_throws "dispersion: the D3Workspace was made for another element at atom 2" dispersion_energy!(ws, d3, Molecule([Atom("C", [0.0, 0.0, 0.0]), Atom("N", [0.0, 0.0, r])]; multiplicity = 2))
end
