# The surface charges of the polarizable continuum: Gauss's law, the Born energy, the indefinite matrix
# of close points, and the errors.

# A charge inside a sphere induces the total charge −f Q. The smooth cavity meets it to 1e-6; the
# point charges of the hard one have a discretization error of 1.98e-3 at 302 points.
@testitem "cpcm: gauss law" setup = [CavityCheck] begin
    using QuantumEngine.Solvation: CavityOptions, build_cavity, CPCM, solve_charges!
    mol = Molecule(CavityCheck.atoms([0.0]))
    function excess(switching, epsilon)
        pcm = CPCM(build_cavity(mol, CavityOptions(; radii = [1.0], order = 302, switching)), epsilon)
        V = [1 / hypot(p[1], p[2], p[3] - 0.3) for p in eachcol(pcm.cavity.points)]
        solve_charges!(pcm, V)
        return -sum(pcm.q) / pcm.f - 1
    end
    for epsilon in (2, 78.39, Inf)
        @test abs(excess(:iswig, epsilon)) < 1.0e-6
        @test excess(:none, epsilon) ≈ 1.98e-3 rtol = 0.01
    end
end

# A charge Q at the center of a sphere of radius r: G = −½ f Q²/r.
@testitem "cpcm: born" setup = [CavityCheck] begin
    using QuantumEngine.Solvation: CavityOptions, build_cavity, CPCM, solve_charges!
    using QuantumEngine.DFT: lebedev_orders
    mol = Molecule(CavityCheck.atoms([0.0]))
    r, Q = 2.3, 1.5
    for order in (14, 110, 302), (epsilon, f) in ((2, 0.5), (Inf, 1.0))
        pcm = CPCM(build_cavity(mol, CavityOptions(; radii = [r], order, switching = :iswig)), epsilon)
        @test solve_charges!(pcm, fill(Q / r, order)) ≈ -f * Q^2 / 2r rtol = 1.0e-10
    end
    # Float32, and the energy against ε = Inf at ε = 1e12.
    pcm32 = CPCM(build_cavity(mol, CavityOptions(; radii = [r], switching = :iswig), Float32), Inf)
    @test solve_charges!(pcm32, fill(Float32(Q / r), 110)) ≈ -Q^2 / 2r rtol = 1.0e-5
    big = CPCM(build_cavity(mol, CavityOptions(; radii = [r])), 1.0e12)
    conductor = CPCM(build_cavity(mol, CavityOptions(; radii = [r])), Inf)
    @test solve_charges!(big, fill(1.0, 110)) ≈ solve_charges!(conductor, fill(1.0, 110)) rtol = 1.0e-10
end

@testitem "cpcm: indefinite" setup = [CavityCheck, Fixtures] begin
    using QuantumEngine.Solvation: CavityOptions, build_cavity, CPCM, solve_charges!
    using LinearAlgebra: Symmetric, eigmin, norm
    cavity = build_cavity(Fixtures.water(), CavityOptions())
    n = length(cavity.areas)
    closest = minimum(norm(cavity.points[:, i] - cavity.points[:, j]) for i in 1:n for j in 1:(i - 1) if cavity.atom[i] != cavity.atom[j])
    @test closest ≈ 0.138 atol = 1.0e-3
    A = CavityCheck.matrix(cavity)
    @test eigmin(Symmetric(A)) < 0
    V = [1 / norm(p) for p in eachcol(cavity.points)]
    # The matrix built on two threads gives the same charges.
    for nworkers in (Threads.nthreads(:default) >= 2 ? (1, 2) : (1,))
        pcm = CPCM(cavity, 78.39; nworkers)
        G = solve_charges!(pcm, V)
        @test norm(A * pcm.q + pcm.f * V) <= 1.0e-10 * norm(pcm.f * V)
        @test G ≈ pcm.q' * V / 2 rtol = 1.0e-14
        @test pcm.V == V
        # A view of the potential gives the same energy.
        @test solve_charges!(pcm, view([0; V], 2:(n + 1))) == G
    end
end

# H2 with spheres that touch at a Lebedev point: two points at one position.
@testitem "cavity: coincident points" setup = [CavityCheck] begin
    using QuantumEngine.Solvation: CavityOptions, build_cavity, CPCM, solve_charges!
    mol = Molecule(CavityCheck.atoms([9.0, -0.7, 0.7]))
    options(d; kw...) = CavityOptions(; radii = [0.5, 0.7 - d, 0.7], kw...)
    @test_throws "solvation: a point of the sphere of atom 2 coincides with one of atom 3" CPCM(build_cavity(mol, options(0.0)), 80)
    @test_throws "solvation: a point of the sphere of atom 2 coincides with one of atom 3" CPCM(build_cavity(mol, options(0.0), Float32), 80)
    # A close pair and the smooth cavity have an answer.
    for o in (options(1.0e-6), options(0.0; switching = :iswig))
        pcm = CPCM(build_cavity(mol, o), 80)
        @test -1 < solve_charges!(pcm, ones(length(pcm.q))) < 0
    end
end

@testitem "cpcm: errors" setup = [CavityCheck] begin
    using QuantumEngine.Solvation: Cavity, CavityOptions, build_cavity, CPCM, solve_charges!
    cavity = build_cavity(Molecule(CavityCheck.atoms([0.0])), CavityOptions(; order = 6))
    for epsilon in (1, 0.5, -Inf, NaN)
        @test_throws "solvation: epsilon must be above 1 (Inf for a conductor), got $(Float64(epsilon))" CPCM(cavity, epsilon)
    end
    @test_throws "solvation: nworkers must be at least 1, got 0" CPCM(cavity, 80; nworkers = 0)
    @test_throws "solvation: the surface matrix of 6 points needs 288 bytes, above memory_limit_bytes = 287" CPCM(cavity, 80; memory_limit_bytes = 287)
    @test_throws "solvation: V has 5 entries, the cavity has 6 points" solve_charges!(CPCM(cavity, 80), ones(5))
    # Two Gaussian charges at one position with F above 1 make the matrix indefinite.
    twice = Cavity{Float64}(zeros(3, 2), zeros(3, 2), ones(2), [1, 1], [1.0], ones(2), fill(2.0, 2))
    @test_throws "solvation: the surface matrix of the smooth cavity is not positive definite" CPCM(twice, 80)
    # A molecule of ghosts has no surface.
    empty = CPCM(build_cavity(Molecule([Atom("H@", zeros(3))]), CavityOptions()), 80)
    @test solve_charges!(empty, Float64[]) == 0
end
