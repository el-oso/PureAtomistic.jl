# The exposed areas of a union of spheres and their gradient.

@testitem "surface areas: two spheres" begin
    using QuantumEngine.Solvation: surface_areas
    using QuantumEngine.Units: ANGSTROM_TO_BOHR as Å
    u = [0.48, 0.6, 0.64]
    # Spheres of radii 1.3 and 1 Å at 1.1 Å: each cap cut from a sphere of radius r has the height
    # r − (d² + r² − r'²)/(2d).
    r, d = [1.3, 1.0], 1.1
    exact = [2π * r[i] * (r[i] + (d^2 + r[i]^2 - r[3 - i]^2) / 2d) for i in 1:2]
    mol = Molecule([Atom("C", zeros(3)), Atom("H@", [0.1, 0, 0]), Atom("H", d * Å * u)])
    radii = Å * [1.3, 9.0, 1.0]
    for (switching, bound) in ((:none, 0.03), (:iswig, 0.006))
        A = surface_areas(mol, radii, 302; switching)
        @test A[[1, 3]] ≈ exact rtol = bound
        @test A[2] == 0
    end
    # A sphere inside another has no exposed area; spheres apart have all of theirs.
    pair(d) = Molecule([Atom("C", zeros(3)), Atom("H", d * u)])
    for switching in (:none, :iswig)
        A = surface_areas(pair(0.1), [4.0, 1.0], 110; switching)
        @test A[1] * Å^2 ≈ 4π * 16 rtol = 1.0e-6
        @test A[2] <= 1.0e-8
        @test surface_areas(pair(9.0), [4.0, 1.0], 110; switching) * Å^2 ≈ 4π * [16, 1] rtol = 1.0e-12
    end
end

# The areas of the oracle's `sasa` cells of water and benzene (bench/results/oracle_cache), on its SMD radii (H 1.20,
# C 1.85, O 1.52 Å) plus the probe of 0.4 Å. Its conversion factor of bohr differs from ours by 1e-7 relative.
@testitem "surface areas: oracle parity" begin
    using QuantumEngine.Solvation: surface_areas
    using QuantumEngine.IO: read_xyz
    using QuantumEngine.Units: ANGSTROM_TO_BOHR as Å
    radius = Dict("H" => 1.6, "C" => 2.25, "O" => 1.92)
    c1, c2, h2, h1 = 17.12765850499769, 13.194328045940274, 10.296805966013716, 11.19829106108917
    areas = (water = [26.736832411861652, 15.12157044676084, 15.12157044676084], benzene = [c1, c2, c2, c1, c2, c2, h1, h2, h2, h1, h2, h2])
    for (case, expected) in pairs(areas)
        frame = only(open(read_xyz, joinpath(pkgdir(QuantumEngine), "bench", "oracle_cases", string(case, ".xyz"))))
        A = surface_areas(Molecule(frame.atoms), [radius[a.symbol] * Å for a in frame.atoms], 110)
        @test A ≈ expected rtol = 5.0e-7
    end
end

@testitem "surface areas: gradient" setup = [Fixtures, FDHessian] begin
    using .FDHessian: fd_reference, with_positions
    using QuantumEngine.Solvation: surface_areas, surface_area_gradient!, AreaWorkspace
    using QuantumEngine.Units: ANGSTROM_TO_BOHR as Å
    using OffsetArrays: OffsetArray
    w = Fixtures.water()
    mol = Molecule([w.atoms; Atom("H@", [1.0, 0.0, 0.0])])
    radii, σ = Å * [1.92, 1.6, 1.6, 1.0], [0.7, -0.3, 1.1, 5.0]
    value(m) = sum(σ .* surface_areas(m, radii, 110; switching = :iswig))
    G = surface_area_gradient!(zeros(4, 3), σ, mol, radii, AreaWorkspace(110, 4, Float64))
    X = [mol.atoms[c].position[k] for k in 1:3, c in 1:4]
    function moved(j, s)
        Y = copy(X)
        Y[j] += s
        return with_positions(mol, Y)
    end
    h = 1.0e-3
    D(s) = [(value(moved(j, s)) - value(moved(j, -s))) / 2s for j in 1:12]
    R, bound = fd_reference(D(h), D(2h), D(4h), 1.0e3 * eps() * abs(value(mol)), h)
    @test all(abs.(vec(G') - R) .<= bound)
    @test maximum(bound) < 1.0e-5 * maximum(abs, G)
    @test maximum(abs, sum(G; dims = 1)) < 1.0e-12 * maximum(abs, G)
    Go = surface_area_gradient!(OffsetArray(ones(4, 3), 2, -3), OffsetArray(σ, 3), mol, OffsetArray(radii, -1), AreaWorkspace(110, 4, Float64))
    @test parent(Go) ≈ G .+ 1 rtol = 1.0e-13
    mol32 = Molecule([Atom(a.symbol, Float32.(a.position)) for a in mol.atoms])
    G32 = surface_area_gradient!(zeros(Float32, 4, 3), Float32.(σ), mol32, Float32.(radii), AreaWorkspace(110, 4, Float32))
    # The derivative of the switching function multiplies the rounding of a distance by its exponent.
    @test G32 ≈ G rtol = 1.0e-4
    @test surface_areas(mol32, Float32.(radii), 110) isa Vector{Float32}
    @test surface_areas(mol32, Float32.(radii), 110) ≈ surface_areas(mol, radii, 110) rtol = 1.0e-5
    @test surface_areas(Molecule(OffsetArray(mol.atoms, -2)), view(radii, :), 110) == surface_areas(mol, radii, 110)
    # A point of one sphere on the center of the other.
    pair = Molecule([Atom("H", [0.0, 0.0, 0.0]), Atom("H", [0.0, 0.0, 2.0])])
    @test all(isfinite, surface_area_gradient!(zeros(2, 3), ones(2), pair, [2.0, 2.0], AreaWorkspace(6, 2, Float64)))
    for r in (NaN, 0.0, -1.0, Inf)
        @test_throws "solvation: a radius must be finite and positive, got $r" surface_areas(mol, [r, 1, 1, 1], 110)
    end
    @test_throws "solvation: 3 radii for 4 atoms" surface_areas(mol, radii[1:3], 110)
    @test_throws "solvation: no cavity grid with 111 points per sphere" surface_areas(mol, radii, 111)
    @test_throws "solvation: switching must be :none or :iswig, got :swig" surface_areas(mol, radii, 110; switching = :swig)
    @test_throws "solvation: 2 surface tensions, a G of 4×3 and a workspace of 4 atoms for 4 atoms" surface_area_gradient!(G, σ[1:2], mol, radii, AreaWorkspace(110, 4, Float64))
end

@testitem "surface areas: hessian" setup = [Fixtures, FDHessian, FrozenDensity] begin
    using .FrozenDensity: differences
    using QuantumEngine.Solvation: surface_area_gradient!, surface_area_hessian!, AreaWorkspace
    using QuantumEngine.Units: ANGSTROM_TO_BOHR as Å
    using OffsetArrays: OffsetArray
    mol = Molecule([Fixtures.water().atoms; Atom("H@", [1.0, 0.0, 0.0]); Atom("H", [1.2, 1.4, 1.9])])
    radii, σ = Å * [1.92, 1.6, 1.6, 1.0, 1.6], [0.7, -0.3, 1.1, 5.0, 0.4]
    ws = AreaWorkspace(110, 5, Float64)
    H = surface_area_hessian!(zeros(15, 15), σ, mol, radii, ws)
    slope(m) = permutedims(surface_area_gradient!(zeros(5, 3), σ, m, radii, ws))
    R, bound = differences(slope, mol, 1.0e-13)
    println("surface areas: hessian, largest deviation $(maximum(abs, H - R)), bound $(maximum(bound))")
    @test all(abs.(H - R) .<= bound)
    @test maximum(bound) < 1.0e-5 * maximum(abs, H)
    @test H ≈ H' rtol = 1.0e-13
    @test iszero(H[10:12, :])
    @test maximum(maximum(abs, sum(H[:, k:3:15]; dims = 2)) for k in 1:3) < 1.0e-12 * maximum(abs, H)
    Ho = surface_area_hessian!(OffsetArray(ones(15, 15), 2, -3), OffsetArray(σ, 3), mol, OffsetArray(radii, -1), ws)
    @test parent(Ho) ≈ H .+ 1 rtol = 1.0e-13
    shifted = surface_area_hessian!(zeros(15, 15), σ, Molecule(OffsetArray(mol.atoms, -2)), radii, ws)
    @test shifted == H
    mol32 = Molecule([Atom(a.symbol, Float32.(a.position)) for a in mol.atoms])
    H32 = surface_area_hessian!(zeros(Float32, 15, 15), Float32.(σ), mol32, Float32.(radii), AreaWorkspace(110, 5, Float32))
    @test H32 ≈ H rtol = 1.0e-3
    # A point at the rounding of the center of another sphere, and on it.
    near(z) = Molecule([Atom("H", [0.0, 0.0, 0.1]), Atom("H", [0.0, 0.0, z])])
    small = AreaWorkspace(6, 2, Float64)
    on(z) = surface_area_hessian!(zeros(6, 6), ones(2), near(z), [0.7, 0.35], small)
    @test on(0.8) ≈ on(0.1 + 0.7) rtol = 1.0e-9
    @test on(0.8) ≈ on(0.8 + 1.0e-5) rtol = 1.0e-3
    @test_throws "an H of 15×12 and a workspace of 5 atoms for 5 atoms" surface_area_hessian!(zeros(15, 12), σ, mol, radii, ws)
end
