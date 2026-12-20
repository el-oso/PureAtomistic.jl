# The nuclear-repulsion gradient of `Gradients`: finite differences, a BigFloat formula, invariance,
# Float32, generic arrays, errors and the StrictMode policy.

@testmodule NuclearCheck begin
    using QuantumEngine: Atom, Molecule, PointCharge
    using StaticArrays: SVector

    # Water with two point charges (bohr), one on each side of the molecular plane.
    function water_charges(water)
        T = eltype(water.atoms[1].position)
        q = [PointCharge(T(-0.8), SVector{3, T}(3.0, 0.4, 0.2)), PointCharge(T(0.4), SVector{3, T}(-0.5, 2.5, 1.5))]
        return Molecule(water.atoms; point_charges = q)
    end

    # The number of pair terms of `nuclear_repulsion(mol)`.
    function nterms(mol)
        nz = count(a -> a.Z > 0, mol.atoms)
        nq = length(mol.point_charges)
        return nz * (nz - 1) ÷ 2 + nz * nq + nq * (nq - 1) ÷ 2
    end

    # `mol` with coordinate `k` of atom `A` moved by `s`, its point charges kept.
    function moved(mol, A, k, s)
        atoms = [Atom(a.symbol, i == A ? a.position + s * SVector(k == 1, k == 2, k == 3) : a.position) for (i, a) in enumerate(mol.atoms)]
        return Molecule(atoms; point_charges = mol.point_charges)
    end
end

@testitem "nuclear gradient: fd" setup = [Fixtures, NuclearCheck] begin
    using QuantumEngine: nuclear_repulsion
    using QuantumEngine.Gradients: nuclear_repulsion_gradient!
    # FD bound: g_FD(h) = (E(R + h e) − E(R − h e)) / 2h with h = 1e-4 bohr, the Richardson estimate
    # t = |g_FD(2h) − g_FD(h)| / 3 of its truncation error, and the rounding of one energy evaluation
    # δE = nterms · eps · |E|; each entry within 2(t + δE/h). Measured largest δE/h: 3.0e-8
    # (benzene), below the 1e-7 stop; largest |G − g_FD(h)| over the bound: 0.49 (water).
    h = 1.0e-4
    water = Fixtures.water()
    bad_entries = Tuple{Int,Int,Int}[]
    for (i, mol) in enumerate((water, Fixtures.benzene(), NuclearCheck.water_charges(water)))
        n = length(mol.atoms)
        G = zeros(n, 3)
        @test nuclear_repulsion_gradient!(G, mol) === G
        δE = NuclearCheck.nterms(mol) * eps(Float64) * abs(nuclear_repulsion(mol))
        @test δE / h <= 1.0e-7
        fd(A, k, s) = (nuclear_repulsion(NuclearCheck.moved(mol, A, k, s)) - nuclear_repulsion(NuclearCheck.moved(mol, A, k, -s))) / 2s
        for A in 1:n, k in 1:3
            g1 = fd(A, k, h)
            t = abs(fd(A, k, 2h) - g1) / 3
            abs(G[A, k] - g1) <= 2 * (t + δE / h) || push!(bad_entries, (i, A, k))
        end
    end
    @test isempty(bad_entries)
    # The gradient is added into G; the sums round differently. Measured largest difference: 2.2e-16.
    G = ones(3, 3)
    nuclear_repulsion_gradient!(G, water)
    @test maximum(abs, G - (nuclear_repulsion_gradient!(zeros(3, 3), water) .+ 1)) <= 8 * eps(Float64)
end

@testitem "nuclear gradient: bigfloat" setup = [Fixtures, NuclearCheck] begin
    using QuantumEngine: Atom, Molecule
    using QuantumEngine.Gradients: nuclear_repulsion_gradient!
    # ∂E/∂R_A = −Σ_B Z_A Z_B (R_A − R_B) / |R_A − R_B|³ − Σ_c Z_A q_c (R_A − r_c) / |R_A − r_c|³ in
    # BigFloat from the same positions; a ghost adds nothing. Class (b): each entry sums natom − 1 +
    # ncharge terms of a few roundings each, so the bound is 4 eps (natom + ncharge) times the largest
    # entry. Measured largest |G − G_big| / max|G_big|: water 1.5e-16, benzene 2.7e-16, water with
    # charges 1.3e-16.
    water = Fixtures.water()
    ghost = Molecule([water.atoms; Atom("H@", [1.0, 2.0, 3.0])])
    for mol in (water, Fixtures.benzene(), ghost, NuclearCheck.water_charges(water))
        n = length(mol.atoms)
        nq = length(mol.point_charges)
        G = nuclear_repulsion_gradient!(zeros(n, 3), mol)
        Gb = zeros(BigFloat, n, 3)
        for A in 1:n
            RA, ZA = big.(mol.atoms[A].position), mol.atoms[A].Z
            for B in 1:n
                A == B && continue
                d = RA - big.(mol.atoms[B].position)
                Gb[A, :] .-= ZA * mol.atoms[B].Z .* d ./ sqrt(sum(abs2, d))^3
            end
            for c in mol.point_charges
                d = RA - big.(c.position)
                Gb[A, :] .-= ZA * big(c.charge) .* d ./ sqrt(sum(abs2, d))^3
            end
        end
        r = maximum(abs, G - Gb) / maximum(abs, Gb)
        println("nuclear gradient: bigfloat, $(n) atoms, $(nq) charges, relative difference $(Float64(r))")
        @test r <= 4 * eps(Float64) * (n + nq)
    end
    @test nuclear_repulsion_gradient!(zeros(4, 3), ghost)[4, :] == zeros(3)
end

@testitem "nuclear gradient: invariance" setup = [Fixtures] begin
    using QuantumEngine.Gradients: nuclear_repulsion_gradient!
    # Each pair adds to one atom what it subtracts from the other. Measured largest |Σ_A G_A|: water
    # 0, benzene 4.0e-15; bound 1e-10 (spec).
    for mol in (Fixtures.water(), Fixtures.benzene())
        G = nuclear_repulsion_gradient!(zeros(length(mol.atoms), 3), mol)
        @test maximum(abs, sum(G; dims = 1)) <= 1.0e-10
    end
end

@testitem "nuclear gradient: Float32" setup = [Fixtures, NuclearCheck] begin
    using QuantumEngine: Atom, Molecule
    using QuantumEngine.Gradients: nuclear_repulsion_gradient!
    # Class (c), Float32 molecule and G against the Float64 gradient. Measured largest
    # |G32 − G64| / max|G64|: 1.5e-7 (1.3 eps(Float32), benzene); pin 4 eps(Float32).
    f32(mol) = Molecule([Atom(a.symbol, Float32.(a.position)) for a in mol.atoms])
    water = Fixtures.water()
    for (mol, mol32) in ((water, f32(water)), (Fixtures.benzene(), f32(Fixtures.benzene())), (NuclearCheck.water_charges(water), NuclearCheck.water_charges(f32(water))))
        n = length(mol.atoms)
        G = nuclear_repulsion_gradient!(zeros(n, 3), mol)
        G32 = nuclear_repulsion_gradient!(zeros(Float32, n, 3), mol32)
        @test eltype(G32) == Float32
        @test maximum(abs, G32 - G) / maximum(abs, G) <= 4 * eps(Float32)
    end
end

@testitem "nuclear gradient: generic arrays" setup = [Fixtures, NuclearCheck] begin
    using QuantumEngine: Molecule
    using QuantumEngine.Gradients: nuclear_repulsion_gradient!
    using OffsetArrays: OffsetArray, OffsetVector
    mol = NuclearCheck.water_charges(Fixtures.water())
    G0 = nuclear_repulsion_gradient!(zeros(3, 3), mol)
    big = zeros(5, 4)
    nuclear_repulsion_gradient!(view(big, 2:4, 2:4), mol)
    @test big[2:4, 2:4] == G0
    @test iszero(big[1, :]) && iszero(big[5, :]) && iszero(big[:, 1])
    GO = OffsetArray(zeros(3, 3), 0:2, -1:1)
    nuclear_repulsion_gradient!(GO, mol)
    @test parent(GO) == G0
    # Atoms in an offset vector: row 1 of G is the first atom.
    molO = Molecule(OffsetVector(mol.atoms, -1:1); point_charges = mol.point_charges)
    @test nuclear_repulsion_gradient!(zeros(3, 3), molO) == G0
end

@testitem "nuclear gradient: errors" setup = [Fixtures] begin
    using QuantumEngine: Atom, Molecule, PointCharge
    using QuantumEngine.Gradients: nuclear_repulsion_gradient!
    using StaticArrays: SVector
    water = Fixtures.water()
    @test_throws "gradients: G must be 3 × 3 for 3 atoms, got 3 × 4" nuclear_repulsion_gradient!(zeros(3, 4), water)
    @test_throws "gradients: G must be 3 × 3 for 3 atoms, got 2 × 3" nuclear_repulsion_gradient!(zeros(2, 3), water)
    twice = Molecule([water.atoms; water.atoms[2]])
    @test_throws "gradients: atoms 2 and 4 coincide" nuclear_repulsion_gradient!(zeros(4, 3), twice)
    on = Molecule(water.atoms; point_charges = [PointCharge(1.0, SVector(0.0, 0.0, 1.0)), PointCharge(0.5, water.atoms[3].position)])
    @test_throws "gradients: atom 3 sits on point charge 2" nuclear_repulsion_gradient!(zeros(3, 3), on)
    # Two coinciding point charges: their pair term does not depend on the nuclei, so no throw.
    twoq = Molecule(water.atoms; point_charges = [PointCharge(0.5, SVector(3.0, 0.0, 0.0)), PointCharge(0.5, SVector(3.0, 0.0, 0.0))])
    oneq = Molecule(water.atoms; point_charges = [PointCharge(1.0, SVector(3.0, 0.0, 0.0))])
    @test nuclear_repulsion_gradient!(zeros(3, 3), twoq) ≈ nuclear_repulsion_gradient!(zeros(3, 3), oneq) rtol = 8eps()
    # A ghost on a nucleus carries no nucleus.
    ghost = Molecule([water.atoms; Atom("H@", water.atoms[2].position)])
    @test nuclear_repulsion_gradient!(zeros(4, 3), ghost)[1:3, :] == nuclear_repulsion_gradient!(zeros(3, 3), water)
end

@testitem "nuclear gradient: StrictMode policy" tags = [:checks] setup = [Fixtures, NuclearCheck] begin
    using QuantumEngine: Atom, Molecule
    using QuantumEngine.Gradients: Gradients, nuclear_repulsion_gradient!
    using StrictModeTest: test_signatures, @test_noalloc
    using StaticArrays: SVector
    for T in (Float64, Float32)
        water = Fixtures.water()
        mol = NuclearCheck.water_charges(Molecule([Atom(a.symbol, T.(a.position)) for a in water.atoms]))
        G = zeros(T, 3, 3)
        @test (@test_noalloc nuclear_repulsion_gradient!(G, mol)) === G
        M = typeof(mol)
        sigs = Any[
            (nuclear_repulsion_gradient!, (Matrix{T}, M)),
            (nuclear_repulsion_gradient!, (SubArray{T, 2, Matrix{T}, Tuple{UnitRange{Int}, UnitRange{Int}}, false}, M)),
            (Gradients._pair_gradient, (T, SVector{3, T})),
        ]
        @test all(f -> f.status === :pass, test_signatures(sigs; guarantees = (:typestable, :noboxing)))
        @test all(f -> f.status === :pass, test_signatures(sigs[1:2]; guarantees = (:noalloc,)))
    end
end
