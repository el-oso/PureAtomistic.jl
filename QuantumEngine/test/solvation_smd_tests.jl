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
    using QuantumEngine.Input: WATER
    using QuantumEngine.Solvation: surface_area_gradient!, surface_area_hessian!, AreaWorkspace, smd_surface_term, smd_surface_gradient!, smd_surface_hessian!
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
    # The surface term of SMD, whose tension of the O–H pair moves with the atoms.
    water = Fixtures.water()
    G(m) = permutedims(smd_surface_gradient!(zeros(3, 3), smd_surface_term(m, WATER)))
    g, bound = differences(m -> [smd_surface_term(m, WATER).energy], water, 1.0e-15; h = 5.0e-4)
    @test all(abs.(vec(G(water)) - vec(g)) .<= vec(bound))
    @test maximum(bound) < 1.0e-4 * maximum(abs, g)
    R, bound = differences(G, water, 1.0e-15; h = 5.0e-4)
    @test all(abs.(smd_surface_hessian!(zeros(9, 9), smd_surface_term(water, WATER)) - R) .<= bound)
    @test maximum(bound) < 1.0e-4 * maximum(abs, R)
end

# The SMD model: the parameters as printed in M (J. Phys. Chem. B 113, 6378 (2009)) and part III of its supporting
# information, transcribed a second time from the pages, and the surface tensions written out from them.
@testmodule SMDReference begin
    using QuantumEngine
    using QuantumEngine.Input: solvent_table
    using QuantumEngine.Units: BOHR_TO_ANGSTROM

    export ROWS, SOLVENTS, cluster, T, smd_radii, smd_surface_tensions

    # The radii in bohr and the surface tensions in cal mol⁻¹ Å⁻² of the tables of `Solvation` for a solvent record.
    smd_radii(mol, solvent) = QuantumEngine.Solvation._smd_radii(mol, solvent.alpha)
    smd_surface_tensions(mol, solvent) =
        QuantumEngine.Solvation._surface_tensions(QuantumEngine.Solvation._smd_atoms(mol), QuantumEngine.Solvation._smd_parameters(solvent))

    const SOLVENTS = solvent_table()

    # The rows of `data/smd_parameters.txt` of one kind: the label and the numbers.
    const ROWS = Dict{String, Vector{Pair{String, Vector{Float64}}}}()
    for line in eachline(joinpath(@__DIR__, "data", "smd_parameters.txt"))
        startswith(line, '#') && continue
        w = split(line)
        push!(get!(ROWS, w[1], []), w[2] => parse.(Float64, w[3:end]))
    end

    # The numbers of the row `label`, zeros for one that is not printed (footnotes a of M Table 4 and of the table of pairs).
    function row(kind, label)
        i = findfirst(r -> r.first == label, ROWS[kind])
        return isnothing(i) ? zeros(4) : ROWS[kind][i].second
    end

    function parameter(label, s)
        p = row("tension", label)
        return s.name === :water ? p[1] : p[2] * s.n + p[3] * s.alpha + p[4] * s.beta
    end

    # The switching function of a pair at the distance `R` in Å.
    function T(R, label)
        r, Δr = row("cot", label)
        return R < r + Δr ? exp(Δr / (R - Δr - r)) : 0.0
    end

    # The surface tension of atom `k`, term by term as on pages S2 and S3 of the supporting information.
    function tension(mol, k, s)
        Z = [a.ghost ? "ghost" : a.symbol for a in mol.atoms]
        R(i, j) = BOHR_TO_ANGSTROM * sqrt(sum(abs2, mol.atoms[i].position - mol.atoms[j].position))
        S(z, label = "$(Z[k]),$z") = sum(T(R(k, j), label) for j in eachindex(Z) if Z[j] == z && j != k; init = 0.0)
        σ(z) = parameter("$(Z[k]),$z", s)
        own = parameter(Z[k], s)
        Z[k] == "H" && return own + σ("C") * S("C") + σ("O") * S("O")
        Z[k] == "C" && return own + σ("C") * S("C") + σ("N") * S("N")^2
        if Z[k] == "N"
            carbon(c) = sum(T(R(c, j), "C,$(Z[j])") for j in eachindex(Z) if j != c && j != k; init = 0.0)
            nc = sum(T(R(k, c), "N,C") * carbon(c)^2 for c in eachindex(Z) if Z[c] == "C"; init = 0.0)
            return own + σ("C") * nc^1.3 + σ("C(3)") * S("C", "N,C(3)")
        end
        Z[k] == "O" && return own + σ("C") * S("C") + σ("N") * S("N") + σ("O") * S("O") + σ("P") * S("P")
        return own
    end

    # Atoms at distances where every pair of the model is partly switched on, with a ghost and an atom without parameters.
    function cluster()
        symbols = ["N", "C", "C", "O", "O", "P", "H", "H", "Cl", "F", "H@", "Mg", "Br", "C", "N", "H", "O", "S", "I", "Si"]
        x = [
            0.0 0.0 0.0; 1.2 0.1 0.2; 2.0 1.3 0.4; 1.9 -0.8 0.9; -0.6 1.2 0.3; 0.4 2.4 1.0; -0.7 -0.8 0.4; 2.9 1.4 1.0;
            1.6 2.6 -0.9; 3.0 1.1 -0.8; 0.5 0.5 0.5; -2.2 0.4 -1.0; 0.9 -1.4 -0.9; -1.6 1.6 1.2; 1.1 0.9 1.9;
            2.6 -1.4 0.9; -1.6 2.0 0.3; 1.4 0.3 -1.6; -2.6 3.0 2.2; 4.5 -2.0 -2.0
        ]
        return Molecule([Atom(s, x[k, :] ./ BOHR_TO_ANGSTROM) for (k, s) in enumerate(symbols)]; multiplicity = 2)
    end
end

@testitem "smd: parameters" tags = [:checks] setup = [SMDReference] begin
    using .SMDReference
    using QuantumEngine: Solvation
    using QuantumEngine.Units: symbol_number
    using QuantumEngine.Units: ANGSTROM_TO_BOHR as Å, element
    # M p. 6385: 37 parameters were kept.
    @test sum(r -> count(!iszero, r.second), [ROWS["tension"]; ROWS["molecular"]]) == 37
    @test collect(values(Solvation.SMD_TENSIONS)) == [Tuple(last(r)) for r in ROWS["tension"]]
    @test collect(values(Solvation.SMD_MOLECULAR)) == [only(last(r)) for r in ROWS["molecular"]]
    # The distances and widths: those of the surface tensions, and those of a carbon and its neighbors in the "N, C" term.
    pairs = Dict(ROWS["cot"])
    @test length(pairs) == length(ROWS["cot"]) == 18
    for (label, key) in ("H,C" => :HC, "H,O" => :HO, "C,C" => :CC, "C,N" => :CN, "N,C" => :NC, "N,C(3)" => :NC3, "O,C" => :OC, "O,N" => :ON, "O,O" => :OO, "O,P" => :OP)
        @test collect(Solvation.SMD_PAIRS[key]) == pairs[label]
    end
    carbon = Dict(symbol_number(chopprefix(label, "C,")) => Tuple(p) for (label, p) in pairs if startswith(label, "C,"))
    @test Dict(Solvation.SMD_CARBON_PAIRS) == carbon
    @test Solvation.SMD_REACH == maximum(sum, values(pairs))
    # The radii in water and in dimethyl sulfoxide, which the table prints with two digits, and Bondi's.
    radius(symbol, s) = smd_radii(Molecule([Atom(symbol, zeros(3)), Atom("He", [9.0, 0, 0]), Atom("O@", [0, 9.0, 0])]; multiplicity = 1 + element(symbol).Z % 2), SOLVENTS[s]) ./ Å
    for (symbol, (aq, dmso, bondi)) in ROWS["radius"]
        @test radius(symbol, "water") ≈ [aq, 1.4, 0]
        @test round(radius(symbol, "dmso")[1]; digits = 2) == dmso
        @test element(symbol).bondi_radius == bondi
    end
    # M eq 16: from the acidity 0.43 on the radius of oxygen is that in water.
    r, slope, threshold = parse(Float64, only(ROWS["eq16"]).first), only(ROWS["eq16"]).second...
    @test radius("O", "methanol")[1] ≈ r
    @test radius("O", "ethanol")[1] ≈ r + slope * (threshold - 0.37)
    # An element of Bondi's table without a fitted radius, and one in neither.
    @test radius("Mg", "water")[1] ≈ 1.73
    @test radius("Ti", "water")[1] ≈ 2
end

@testitem "smd: surface tensions" tags = [:checks] setup = [SMDReference] begin
    using .SMDReference
    using QuantumEngine.Solvation: smd_surface_term, surface_areas
    using QuantumEngine.Units: ANGSTROM_TO_BOHR as Å, HARTREE_TO_KCAL
    using OffsetArrays: OffsetArray
    # Hydrogen cyanide, H–C 1.07 and C≡N 1.15 Å, by hand.
    hcn = Molecule([Atom("H", zeros(3)), Atom("C", [0, 0, 1.07 * Å]), Atom("N", [0, 0, 2.22 * Å])])
    t(R, r, Δr) = exp(Δr / (R - Δr - r))
    @test smd_surface_tensions(hcn, SOLVENTS["water"]) ≈ [
        48.69 - 60.77 * t(1.07, 1.55, 0.3), 129.74,
        -48.22 * (t(1.15, 1.84, 0.3) * t(1.07, 1.55, 0.3)^2)^1.3 + 84.1 * t(1.15, 1.225, 0.065),
    ]
    n, α, β = 1.3611, 0.37, 0.48
    @test smd_surface_tensions(hcn, SOLVENTS["ethanol"]) ≈ [
        -36.37n * t(1.07, 1.55, 0.3), 58.1n + 48.1α + 32.87β + (-99.76n + 152.2α) * t(1.15, 1.84, 0.3)^2,
        32.62n - 41α * (t(1.15, 1.84, 0.3) * t(1.07, 1.55, 0.3)^2)^1.3,
    ]
    mol = cluster()
    # Every pair of the model is partly switched on in the cluster.
    distance(a, b) = sqrt(sum(abs2, a.position - b.position)) / Å
    for (label, _) in ROWS["cot"]
        X, Y = split(replace(label, "(3)" => ""), ',')
        @test any(0.01 < T(distance(a, b), label) < 1 for a in mol.atoms, b in mol.atoms if a !== b && a.symbol == X && b.symbol == Y)
    end
    bondi = Dict("H" => 1.2, "C" => 1.7, "N" => 1.55, "O" => 1.52, "F" => 1.47, "P" => 1.8, "Cl" => 1.75, "Br" => 1.85, "Mg" => 1.73, "S" => 1.8, "I" => 1.98, "Si" => 2.1, "H@" => 1.0)
    for name in ("water", "ethanol", "acetonitrile", "chloroform", "benzene")
        s = SOLVENTS[name]
        x = smd_surface_tensions(mol, s)
        @test x ≈ [SMDReference.tension(mol, k, s) for k in eachindex(mol.atoms)] rtol = 1.0e-12
        @test iszero(x[[11, 12]])
        term = smd_surface_term(mol, s)
        M = s.name === :water ? 0.0 : 0.35 * s.gamma - 4.19 * s.phi^2 - 6.68 * s.psi^2
        @test term.tensions == x
        @test term.molecular ≈ M
        areas = surface_areas(mol, [(bondi[a.symbol] + 0.4) * Å for a in mol.atoms], 770; switching = :iswig)
        @test term.areas ≈ areas
        @test term.energy * HARTREE_TO_KCAL * 1000 ≈ sum((x .+ M) .* areas)
    end
    @test smd_surface_tensions(Molecule(OffsetArray(mol.atoms, -4); multiplicity = 2), SOLVENTS["water"]) == smd_surface_tensions(mol, SOLVENTS["water"])
    @test_throws "solvation: the solvent radius must be finite and not negative, got -0.1" smd_surface_term(hcn, SOLVENTS["water"]; solvent_radius = -0.1)
end

@testitem "smd: derivatives of the surface term" tags = [:checks] setup = [Fixtures, FDHessian, FrozenDensity, SMDReference] begin
    using .FrozenDensity: differences
    using .SMDReference
    using QuantumEngine.Solvation: smd_surface_term, smd_surface_gradient!, smd_surface_hessian!
    using OffsetArrays: OffsetArray
    mol = cluster()
    n = length(mol.atoms)
    for name in ("water", "ethanol")
        s = SOLVENTS[name]
        term = smd_surface_term(mol, s)
        G, H = smd_surface_gradient!(zeros(n, 3), term), smd_surface_hessian!(zeros(3n, 3n), term)
        R, bound = differences(m -> [smd_surface_term(m, s).energy], mol, 1.0e-15; h = 5.0e-4)
        RH, boundH = differences(m -> permutedims(smd_surface_gradient!(zeros(n, 3), smd_surface_term(m, s))), mol, 1.0e-15; h = 5.0e-4)
        g = vec(permutedims(G))
        println("smd: derivatives, $name, gradient $(maximum(abs, g - vec(R))) of $(maximum(abs, g)), Hessian $(maximum(abs, H - RH)) of $(maximum(abs, H)), bounds $(maximum(bound)), $(maximum(boundH))")
        @test all(abs.(g - vec(R)) .<= vec(bound))
        @test maximum(bound) < 1.0e-4 * maximum(abs, G)
        @test all(abs.(H - RH) .<= boundH)
        @test maximum(boundH) < 1.0e-4 * maximum(abs, H)
        @test H ≈ H' rtol = 1.0e-13
        @test iszero(G[11, :]) && iszero(H[31:33, :])
        @test maximum(abs, sum(G; dims = 1)) < 1.0e-13
        @test parent(smd_surface_gradient!(OffsetArray(ones(n, 3), 2, -3), term)) ≈ G .+ 1
        @test parent(smd_surface_hessian!(OffsetArray(ones(3n, 3n), 2, -3), term)) ≈ H .+ 1
        @test smd_surface_gradient!(zeros(Float32, n, 3), term) ≈ G rtol = 1.0e-5
        @test_throws DimensionMismatch smd_surface_gradient!(zeros(n, 2), term)
        @test_throws DimensionMismatch smd_surface_hessian!(zeros(3n, 3), term)
    end
end

@testitem "smd: solvated run" tags = [:checks] setup = [Fixtures, FDHessian, SolvatedGradients, SolvatedRuns, SMDReference] begin
    using .SolvatedRuns
    using .SolvatedGradients: evaluator, differences
    using .SMDReference: SOLVENTS, smd_radii
    using QuantumEngine.SCF: SolvationOptions, RestrictedReference
    using QuantumEngine.Solvation: CavityOptions, smd_surface_term, smd_surface_gradient!, smd_surface_hessian!
    using QuantumEngine.Vibrations: hessian
    mol, ethanol = Fixtures.water_rhf_sto3g_min(), SOLVENTS["ethanol"]
    cavity = CavityOptions(; switching = :iswig)
    smd = SolvationOptions(; model = :smd, solvent = ethanol, cavity)
    # The electrostatics of the model are those of the C-PCM on its radii.
    electrostatic = pcm(; epsilon = ethanol.epsilon, radii = smd_radii(mol, ethanol), switching = :iswig)
    term = smd_surface_term(mol, ethanol)
    r, e = (solvated(RestrictedReference(), mol, "sto-3g", o) for o in (smd, electrostatic))
    @test r.energy - e.energy ≈ term.energy atol = 1.0e-11
    @test r.energy_components.solvation - e.energy_components.solvation ≈ term.energy atol = 1.0e-11
    E, G = evaluator(smd)(mol)
    @test E ≈ r.energy
    R, bound = differences(evaluator(smd), mol, 1:9)
    @test all(abs.(vec(G) - R) .<= bound)
    @test maximum(bound) < 1.0e-6
    @test maximum(abs, G - evaluator(electrostatic)(mol)[2] - permutedims(smd_surface_gradient!(zeros(3, 3), term))) < 1.0e-9
    H = hessian(evaluator(smd), mol).hessian - hessian(evaluator(electrostatic), mol).hessian
    @test H ≈ smd_surface_hessian!(zeros(9, 9), term) atol = 1.0e-9
    wide = SolvationOptions(; model = :smd, solvent = ethanol, cavity, solvent_radius = 1.0)
    @test solvated(RestrictedReference(), mol, "sto-3g", wide).energy - e.energy ≈ smd_surface_term(mol, ethanol; solvent_radius = 1.0).energy atol = 1.0e-11
    @test_throws "solvation: the SMD model has radii of its own" SolvationOptions(; model = :smd, cavity = CavityOptions(; radii = [1.0, 1.0, 1.0]))
    @test_throws "solvation: the solvent radius must be finite and not negative, got NaN" SolvationOptions(; model = :smd, solvent_radius = NaN)
    @test_throws "solvation: the acidity of the solvent must be finite and not negative, got -1.0" CavityOptions(; radii = :smd, acidity = -1)
end

# The free energy of solvation M computed for dimethyl sulfoxide in its own liquid, in kcal/mol, in HF/6-31G*: the reference value of the
# solute (supporting information, part I, Table S1) plus the mean signed error of its class (part II, Tables S1 and
# S2), for a class of one member. M uses IEF-PCM, this package C-PCM. The geometry is a gas-phase one of this package in
# mPW1PW/MIDI!, a level of the solutes in the authors' database (docs/src/solvation.md).
@testitem "smd: published free energy" tags = [:checks] setup = [SMDReference] begin
    using .SMDReference: SOLVENTS
    using QuantumEngine.Input: Solvent
    using QuantumEngine.IO: read_xyz
    using QuantumEngine.SCF: run_scf, RestrictedReference, HartreeFock, PackedJK, SCFOptions, WithSolvation, SolvationOptions, DensityGuess
    using QuantumEngine.Units: HARTREE_TO_KCAL
    # The refractive index of the Minnesota Solvent Descriptor Database of July 9, 1999, the version M cites (ref 89)
    # (web.archive.org/web/20010603053812/http://comp.chem.umn.edu/solvation/mnsddb.pdf); the database corrected it to 1.4783 in 2021.
    # The other descriptors did not change.
    s = SOLVENTS["dmso"]
    dmso = Solvent(:dmso, s.epsilon, 1.417, s.alpha, s.beta, s.gamma, s.phi, s.psi)
    hf, options = HartreeFock(PackedJK()), SCFOptions(; energy_tol = 1.0e-7, nworkers = Threads.nthreads(:default))
    frames = Dict(f.comment => Molecule(f.atoms) for f in open(read_xyz, joinpath(@__DIR__, "data", "smd_solutes.xyz")))
    name, solvent, reference, error = "dimethyl sulfoxide", dmso, -7.63, -0.92
    mol = frames[name]
    bs = build_basis(mol, "6-31g*")
    gas = run_scf(RestrictedReference(), mol, bs, hf; options)
    # From the density of the gas phase, which saves iterations.
    guess = DensityGuess(gas.density, gas.mo_coefficients, gas.occupations)
    solvated = run_scf(RestrictedReference(), mol, bs, WithSolvation(hf, SolvationOptions(; model = :smd, solvent)); options, guess)
    ΔG = HARTREE_TO_KCAL * (solvated.energy - gas.energy)
    println("smd: $name in $(solvent.name): $(round(ΔG; digits = 3)) kcal/mol, published $(round(reference + error; digits = 2))")
    @test abs(ΔG - (reference + error)) < 0.3
end
