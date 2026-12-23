# The charges fitted to the electrostatic potential: the point sets, the published charges of water (CHELPG) and acetic acid
# (RESP), the constraints, and the behavior under rigid motion.

@testmodule ESPCheck begin
    using QuantumEngine
    using QuantumEngine.Units: BOHR_TO_ANGSTROM
    using QuantumEngine.SCF: run_scf, RestrictedReference, UnrestrictedReference, HartreeFock, PackedJK, SCFOptions, total_density
    using QuantumEngine.Integrals: OneElectronWorkspace, nuclear_attraction!
    using LinearAlgebra: dot
    using StaticArrays: SVector

    const A = 1 / BOHR_TO_ANGSTROM
    options(tol, energy_tol) = SCFOptions(; energy_tol, commutator_tol = tol, max_iterations = 200)

    """`(r, bs)`: the converged Hartree–Fock run of `mol`."""
    function hf(mol, basis; ref = mol.multiplicity == 1 ? RestrictedReference() : UnrestrictedReference(), tol = 1.0e-9, energy_tol = 1.0e-11)
        bs = build_basis(mol, basis)
        return run_scf(ref, mol, bs, HartreeFock(PackedJK()); options = options(tol, energy_tol)), bs
    end

    # The water molecule of Breneman's manual: 0.956 Å, 104.5 degrees, the axis of symmetry along z, the plane yz.
    water() = Molecule(
        [Atom("O", [0.0, 0.0, 0.0]), (Atom("H", 0.956A .* [0.0, s * sind(52.25), -cosd(52.25)]) for s in (1, -1))...]
    )

    # The potential of the charges `q` at the atoms of `mol`, at the columns of `X`.
    distances(X, mol) = [1 / sqrt(sum(abs2, X[:, i] - a.position)) for i in axes(X, 2), a in mol.atoms]

    # The electrostatic potential of `r` at the columns of `X`, one matrix of nuclear-attraction integrals per point.
    function potential(X, r, bs, mol)
        P, V, ws = total_density(r), zeros(bs.nao, bs.nao), OneElectronWorkspace(bs)
        J = distances(X, mol)
        return map(axes(X, 2)) do i
            nuclear_attraction!(V, bs, Molecule([Atom("H", X[:, i])]; multiplicity = 2), ws)
            sum(J[i, k] * a.Z for (k, a) in enumerate(mol.atoms)) + dot(P, V)
        end
    end

    points(X) = [SVector{3, Float64}(x) for x in eachcol(X)]
    # The fit to the potential `V` at the columns of `X`.
    fit(X, V, mol; restraint = (0.0, 1.0, false), equal = Vector{Int}[], fixed = Pair{Int, Float64}[]) =
        QuantumEngine.SCF._esp_fit(points(X), V, mol, restraint, equal, fixed)
end

@testitem "esp: chelpg grid" setup = [ESPCheck] tags = [:checks] begin
    using QuantumEngine.SCF: CHELPG, MerzKollman, esp_points
    # The counts of the manual of Breneman's program: the program multiplies the numbers of intervals.
    mol, kind = ESPCheck.water(), CHELPG()
    _, _, n = QuantumEngine.SCF._chelpg_grid(kind, QuantumEngine.SCF._esp_spheres(kind, mol)[1])
    @test prod(n) == 8280
    X = esp_points(kind, mol)
    @test size(X) == (3, 3953)
    d(a) = [ESPCheck.BOHR_TO_ANGSTROM * sqrt(sum(abs2, x - mol.atoms[a].position)) for x in eachcol(X)]
    @test all(d(1) .> 1.7) && all(d(2) .> 1.45) && all(d(3) .> 1.45)
    @test all(min.(d(1), d(2), d(3)) .<= 2.8)
    # The Merz–Kollman points lie on the spheres and outside those of the other atoms at the same factor. One atom alone keeps every point:
    # at most the 48, 63, 79 and 98 that one per Å² allows on spheres of 1.4 to 2.0 times 1.4 Å, and at least 0.8 of them.
    oxygen = Molecule([Atom("O", [1.0, 2.0, 3.0])]; multiplicity = 3)
    Y = esp_points(MerzKollman(), oxygen)
    r = [ESPCheck.BOHR_TO_ANGSTROM * sqrt(sum(abs2, x - oxygen.atoms[1].position)) for x in eachcol(Y)]
    for (s, n) in ((1.4, 48), (1.6, 63), (1.8, 79), (2.0, 98))
        # Class (b): a square root of three squares.
        @test 0.8 * n < count(isapprox(1.4 * s; rtol = 32 * eps()), r) <= n
    end
    @test all(x -> any(s -> isapprox(x, 1.4 * s; rtol = 32 * eps()), (1.4, 1.6, 1.8, 2.0)), r)
    Z = esp_points(MerzKollman(; scales = (1.4,)), mol)
    ρ = (1.4, 1.2, 1.2)
    for x in eachcol(Z)
        s = [ESPCheck.BOHR_TO_ANGSTROM * sqrt(sum(abs2, x - a.position)) for a in mol.atoms] ./ ρ
        @test isapprox(minimum(s), 1.4; rtol = 32 * eps())
    end
    # A ghost atom has no sphere.
    ghost = Molecule([mol.atoms; Atom("Bq-O", [0.0, 0.0, 5.0])])
    @test size(esp_points(kind, ghost)) == size(X)
end

@testitem "esp: chelpg water" setup = [ESPCheck] begin
    using QuantumEngine.SCF: CHELPG, esp_charges
    mol = ESPCheck.water()
    r, bs = ESPCheck.hf(mol, "sto-3g")
    f = esp_charges(CHELPG(), r, bs, mol)
    println("esp chelpg water: ", f)
    _, _, n = QuantumEngine.SCF._chelpg_grid(CHELPG(), QuantumEngine.SCF._esp_spheres(CHELPG(), mol)[1])
    @test (prod(n), f.npoints) == (8280, 3953)
    # The charges the manual of Breneman's program prints; its two hydrogens differ by 1e-4, so class (a) is 2e-4.
    @test maximum(abs, f.charges - [-0.6182, 0.3091, 0.3092]) < 2.0e-4
    # Class (b): the multiplier's row of a solved system of four equations.
    @test abs(sum(f.charges)) < 64 * eps() * f.condition
    @test f.rrms < 0.1
end

@testitem "esp: constraints" setup = [ESPCheck] begin
    using QuantumEngine.SCF: MerzKollman, esp_points
    # The potential of given charges at the points of water: no SCF.
    mol = Molecule(ESPCheck.water().atoms; charge = 1, multiplicity = 2)
    X = esp_points(MerzKollman(), mol)
    q = [0.4, 0.5, 0.1]
    V = ESPCheck.distances(X, mol) * q
    fit(; kw...) = ESPCheck.fit(X, V, mol; kw...)
    # Class (b): the potential is exact, so the error is the rounding of the sums over the points, amplified by the condition number.
    f = fit()
    tol = 8 * eps() * size(X, 2) * f.condition
    println("esp constraints: condition $(f.condition), max |q − exact| = $(maximum(abs, f.charges - q)), bound $(tol)")
    @test maximum(abs, f.charges - q) < tol
    @test f.rms < tol
    e = fit(; equal = [[2, 3]])
    same(a, b) = isapprox(a, b; rtol = 8 * eps())
    @test same(e.charges[2], e.charges[3])
    @test abs(sum(e.charges) - 1) < tol
    @test e.rms > 1.0e-3
    g = fit(; fixed = [1 => 0.25])
    @test same(g.charges[1], 0.25) && abs(sum(g.charges) - 1) < tol
    # Fixed at its own value, a charge leaves the others where they are. The atom is a hydrogen: the potential of the oxygen charge
    # shifts the equations of both hydrogens alike, which the multiplier of the total charge takes up.
    @test maximum(abs, fit(; fixed = [2 => 0.5]).charges - q) < tol
    # A fixed atom of a group fixes the group; every charge known leaves nothing to fit.
    k = fit(; equal = [[1, 2]], fixed = [2 => 0.3])
    @test same(k.charges[1], 0.3) && same(k.charges[2], 0.3) && abs(k.charges[3] - 0.4) < tol
    @test all(same.(fit(; fixed = [1 => 0.5, 2 => 0.25, 3 => 0.25]).charges, [0.5, 0.25, 0.25]))
    # A restraint pulls the charges toward zero.
    c = fit(; restraint = (0.01, 0.1, true)).charges
    @test sum(abs2, c) < sum(abs2, q) && maximum(abs, c - q) > 1.0e-4
    # With a group and a restraint the derivative of the penalized sum of squares, averaged over the atoms of each unknown, is the multiplier of the total charge,
    # one number for all; class (c), the restraint is iterated until no charge changes by more than 1e-8.
    J = ESPCheck.distances(X, mol)
    for hydrogens in (true, false)
        c = fit(; restraint = (0.01, 0.1, hydrogens), equal = [[2, 3]]).charges
        d = J' * (J * c - V) + [0.01, hydrogens * 0.01, hydrogens * 0.01] .* c ./ sqrt.(c .^ 2 .+ 0.1^2)
        @test abs(d[1] - (d[2] + d[3]) / 2) < 1.0e-8 * sum(abs2, J)
        # The other setting of `hydrogens` is no solution.
        e = J' * (J * c - V) + [0.01, !hydrogens * 0.01, !hydrogens * 0.01] .* c ./ sqrt.(c .^ 2 .+ 0.1^2)
        @test abs(e[1] - (e[2] + e[3]) / 2) > 1.0e-4
    end
    @test_throws "scf: the ESP constraints give the atoms 1 and 3 one charge but fix it at 0.1 and 0.2" fit(; equal = [[1, 2], [2, 3]], fixed = [1 => 0.1, 3 => 0.2])
    @test_throws "scf: the ESP constraints fix all atoms 1, 2, 3 at charges that sum to 0.5, but the molecule has the charge 1.0" fit(; fixed = [1 => 0.5, 2 => 0.25, 3 => -0.25])
    @test_throws "scf: the ESP constraints fix atom 1 at 0.1 and at 0.2" fit(; fixed = [1 => 0.1, 1 => 0.2])
    @test_throws "scf: the ESP constraints name atom 4, the molecule has atoms 1 to 3" fit(; equal = [[1, 4]])
    @test_throws "scf: the RESP restraint needs a ≥ 0 and b > 0" fit(; restraint = (0.1, 0.0, true))
end

# A group and a fixed charge against the bordered system with a multiplier for every constraint.
@testitem "esp: multipliers" setup = [Fixtures, ESPCheck] tags = [:checks] begin
    using QuantumEngine.SCF: MerzKollman, esp_points
    using LinearAlgebra: cond
    mol = Fixtures.h3o_plus()
    r, bs = ESPCheck.hf(mol, "sto-3g")
    X = esp_points(MerzKollman(), mol)
    V, J = ESPCheck.potential(X, r, bs, mol), ESPCheck.distances(X, mol)
    f = ESPCheck.fit(X, V, mol; equal = [[2, 4]], fixed = [3 => 0.55])
    C = [1.0 1.0 1.0 1.0; 0.0 1.0 0.0 -1.0; 0.0 0.0 1.0 0.0]
    B = [J' * J C'; C zeros(3, 3)]
    q = (B \ [J' * V; 1.0; 0.0; 0.55])[1:4]
    # Class (b): the rounding of the sums over the points and of the solution, amplified by the condition number of the bordered system.
    tol = eps() * size(X, 2) * cond(B)
    println("esp multipliers: max |q − bordered| = $(maximum(abs, f.charges - q)), bound $(tol)")
    @test maximum(abs, f.charges - q) < tol < 1.0e-6
end

@testitem "esp: recovers point charges" setup = [Fixtures, ESPCheck] tags = [:checks] begin
    using QuantumEngine.SCF: CHELPG, MerzKollman, esp_points
    using LinearAlgebra: svdvals, nullspace
    mol = Fixtures.nh3_cation()
    q = [-0.7, 0.6, 0.45, 0.65]
    for kind in (CHELPG(), MerzKollman())
        X = esp_points(kind, mol)
        J = ESPCheck.distances(X, mol)
        f = ESPCheck.fit(X, J * q, mol)
        tol = 8 * eps() * size(X, 2) * f.condition
        println("esp $(typeof(kind)): $(size(X, 2)) points, condition $(f.condition), max |q − exact| = $(maximum(abs, f.charges - q)), bound $(tol)")
        @test maximum(abs, f.charges - q) < tol
        # The condition number from the singular values of the distances on the charges that sum to zero.
        s = svdvals(J * nullspace(ones(1, 4)))
        @test isapprox(f.condition, (first(s) / last(s))^2; rtol = tol)
        @test maximum(abs, ESPCheck.fit(X, J * q, mol; restraint = (0.0005, 0.1, true)).charges - q) > 1.0e-6
    end
end

# Acetic acid, RHF/6-31G*, both stages of RESP: `test_resp.py` of github.com/cdsgroup/resp at e0da367e (BSD-3-Clause), whose reference
# is R.E.D. III.5 on GAMESS potentials, at its tolerance 5e-4; measured 3.5e-6.
@testitem "esp: resp acetic acid" setup = [ESPCheck] tags = [:checks] begin
    using QuantumEngine.SCF: MerzKollman, esp_charges
    mol = Molecule(
        [
            Atom(s, ESPCheck.A .* x) for (s, x) in (
                    ("C", [1.45051389, -0.06628932, 0.0]), ("H", [1.75521613, -0.62865986, -0.87500146]), ("H", [1.75521613, -0.62865986, 0.87500146]),
                    ("H", [1.92173244, 0.90485897, 0.0]), ("C", [-0.04233122, 0.09849378, 0.0]), ("O", [-0.67064817, -1.07620915, 0.0]),
                    ("H", [-1.60837259, -0.91016601, 0.0]), ("O", [-0.62675864, 1.1316051, 0.0]),
                )
        ]
    )
    r, bs = ESPCheck.hf(mol, "6-31g*")
    first_stage = [-0.294974, 0.107114, 0.107114, 0.084795, 0.803999, -0.661279, 0.45327, -0.600039]
    second_stage = [-0.290893, 0.098314, 0.098314, 0.098314, 0.803999, -0.661279, 0.45327, -0.600039]
    one = esp_charges(MerzKollman(), r, bs, mol; restraint = (0.0005, 0.1, false))
    two = esp_charges(MerzKollman(), r, bs, mol; restraint = (0.001, 0.1, false), equal = [[2, 3, 4]], fixed = [a => one.charges[a] for a in 5:8])
    println("esp resp: $(one.npoints) points, rrms $(one.rrms), condition $(one.condition)")
    println("  stage 1 − reference: ", one.charges - first_stage)
    println("  stage 2 − reference: ", two.charges - second_stage)
    @test one.npoints == 534
    @test maximum(abs, one.charges - first_stage) < 5.0e-4
    @test maximum(abs, two.charges - second_stage) < 5.0e-4
    @test all(isapprox.(two.charges[5:8], one.charges[5:8]; rtol = 8 * eps()))
end

@testitem "esp: unrestricted" setup = [Fixtures, ESPCheck] tags = [:checks] begin
    using QuantumEngine.SCF: esp_charges, MerzKollman, esp_points
    # The total density of a doublet: the potential from one matrix of nuclear-attraction integrals per point, a separate route.
    mol = Fixtures.oh_radical()
    r, bs = ESPCheck.hf(mol, "sto-3g")
    X = esp_points(MerzKollman(), mol)
    f = esp_charges(X, r, bs, mol)
    g = ESPCheck.fit(X, ESPCheck.potential(X, r, bs, mol), mol)
    println("esp OH: ", f.charges, ", difference ", f.charges - g.charges)
    # Class (b): the rounding of the potentials, sums of nao² terms, amplified by the condition number.
    @test maximum(abs, f.charges - g.charges) < 64 * eps() * bs.nao^2 * f.condition
    @test f.charges[1] < -0.05
end

@testitem "esp: radii" setup = [ESPCheck] tags = [:checks] begin
    using QuantumEngine.SCF: CHELPG, MerzKollman, esp_charges, esp_points
    # Linear HO–Zn–OH, Zn–O 1.79 Å, O–H 0.95 Å, the hydrogens bent off the axis: test values, not an optimized structure.
    zinc = Molecule(
        [
            Atom("Zn", [0.0, 0.0, 0.0]), Atom("O", ESPCheck.A .* [0.0, 0.0, 1.79]), Atom("H", ESPCheck.A .* [0.85, 0.0, 2.2]),
            Atom("O", ESPCheck.A .* [0.0, 0.0, -1.79]), Atom("H", ESPCheck.A .* [-0.85, 0.1, -2.2]),
        ]
    )
    for kind in (CHELPG(), MerzKollman())
        @test_throws "publishes no radius for Zn (atom 1); take radii = :bondi or give one radius per atom" esp_points(kind, zinc)
        @test_throws "publishes no radius for Cu (atom 1); take radii = :bondi" esp_points(kind, Molecule([Atom("Cu", [0.0, 0.0, 0.0])]; multiplicity = 2))
    end
    @test_throws "scf: no van der Waals radius is tabulated for Fe (atom 1)" esp_points(CHELPG(; radii = :bondi), Molecule([Atom("Fe", [0.0, 0.0, 0.0])]))
    r, bs = ESPCheck.hf(zinc, "sto-3g"; energy_tol = 1.0e-9)
    for kind in (CHELPG(; radii = :bondi), MerzKollman(; radii = [1.39, 1.4, 1.2, 1.4, 1.2]))
        f = esp_charges(kind, r, bs, zinc)
        println("esp Zn(OH)₂ $(typeof(kind)): ", f)
        @test abs(sum(f.charges)) < 64 * eps() * f.condition
        @test f.charges[1] > 0 > f.charges[2]
    end
    # The same radii as a word and as numbers.
    @test esp_points(CHELPG(; radii = [1.39, 1.52, 1.2, 1.52, 1.2]), zinc) ≈ esp_points(CHELPG(; radii = :bondi), zinc) rtol = 8 * eps()
    @test_throws DimensionMismatch esp_points(CHELPG(; radii = [1.0]), zinc)
end

@testitem "esp: errors" setup = [ESPCheck] tags = [:checks] begin
    using QuantumEngine.SCF: CHELPG, MerzKollman, esp_charges, esp_points
    @test_throws "scf: the spacing of the ESP points must be finite and positive, got 0.0" CHELPG(; spacing = 0)
    @test_throws "scf: the margin of the ESP points" CHELPG(; margin = -1)
    @test_throws "scf: the radius of the ESP points" CHELPG(; radii = [1.0, NaN])
    @test_throws "scf: the radii of the ESP points must be :method, :bondi or a vector of radii in Å" MerzKollman(; radii = :sas)
    @test_throws "scf: the radii of the ESP points must be" CHELPG(; radii = :given)
    @test_throws "scf: the density of the ESP points" MerzKollman(; density = 0)
    @test_throws "scf: the scale of the ESP points" MerzKollman(; scales = (1.4, Inf))
    @test_throws "scf: MerzKollman needs at least one factor in scales" MerzKollman(; scales = ())
    mol = ESPCheck.water()
    @test_throws "fewer than two ESP points" esp_points(MerzKollman(; density = 0.01), mol)
    @test_throws "scf: ESP points need an atom that is no ghost" esp_points(CHELPG(), Molecule([Atom("Bq-O", [0.0, 0.0, 0.0])]))
    r, bs = ESPCheck.hf(mol, "sto-3g")
    @test_throws "scf: the ESP points must be 3 × npoints, got 2 × 5" esp_charges(zeros(2, 5), r, bs, mol)
    @test_throws "scf: the ESP fit has no points" esp_charges(zeros(3, 0), r, bs, mol)
    @test_throws "scf: the ESP constraints fix atom 1 at NaN" esp_charges(CHELPG(), r, bs, mol; fixed = [1 => NaN])
    @test_throws "scf: the ESP point 2 lies on atom 1" esp_charges([5.0 0.0; 0.0 0.0; 0.0 0.0], r, bs, mol)
    # One point does not determine three charges, whether or not symmetry makes a pivot exactly zero.
    for x in ([5.0; 0.0; 0.0;;], [1.3; 2.2; 4.4;;])
        @test_throws "the ESP fit is singular" ESPCheck.fit(x, [0.1], mol)
    end
    ghost = Molecule([mol.atoms; Atom("Bq-H", [0.0, 0.0, 40.0])])
    @test_throws "scf: the ESP constraints name atom 4, a ghost, which has no charge" ESPCheck.fit([5.0; 0.0; 0.0;;], [0.1], ghost; equal = [[1, 4]])
end

@testitem "esp: float32 and axes" setup = [Fixtures, ESPCheck] tags = [:checks] begin
    using QuantumEngine.SCF: CHELPG, MerzKollman, esp_charges, esp_points, run_scf, RestrictedReference, HartreeFock, PackedJK, SCFOptions
    using OffsetArrays: OffsetArray
    mol = Fixtures.h3o_plus()
    r, bs = ESPCheck.hf(mol, "sto-3g")
    X = esp_points(MerzKollman(), mol)
    f = esp_charges(MerzKollman(), r, bs, mol)
    same(a, b) = all(isapprox.(a, b; rtol = 8 * eps()))
    @test same(esp_charges(OffsetArray(X, -1, 10), r, bs, mol).charges, f.charges)
    @test same(esp_charges(view(X, :, :), r, bs, mol; equal = view([[2, 3, 4]], 1:0)).charges, f.charges)
    Threads.nthreads() >= 2 && @test same(esp_charges(X, r, bs, mol; nworkers = 2).charges, f.charges)
    bs32 = build_basis(mol, "sto-3g", Float32)
    r32 = run_scf(RestrictedReference(), mol, bs32, HartreeFock(PackedJK()); options = SCFOptions{Float32}())
    f32 = esp_charges(MerzKollman(), r32, bs32, mol)
    @test f32.charges isa Vector{Float32}
    d = maximum(abs, f32.charges - f.charges)
    println("esp float32: max |Δq| = $(d)")
    @test d < 1.0e-3
    # A ghost atom gets no charge and changes nothing but the size of the basis.
    ghost = Molecule([mol.atoms; Atom("Bq-H", [0.0, 0.0, 40.0])]; charge = 1)
    rg, bg = ESPCheck.hf(ghost, "sto-3g")
    fg = esp_charges(MerzKollman(), rg, bg, ghost)
    @test iszero(fg.charges[5]) && fg.npoints == f.npoints
    @test maximum(abs, fg.charges[1:4] - f.charges) < 1.0e-7
    # A point may lie on a ghost.
    @test isfinite(esp_charges([X [0.0, 0.0, 40.0]], rg, bg, ghost).rms)
end

@testitem "esp: rigid motion" setup = [Fixtures, ESPCheck] tags = [:checks] begin
    using QuantumEngine.SCF: CHELPG, MerzKollman, esp_charges, esp_points
    using LinearAlgebra: I, inv, norm, nullspace, qr, det
    mol = Fixtures.h3o_plus()
    moved(Q, t) = Molecule([Atom(a.symbol, Q * a.position + t) for a in mol.atoms]; charge = 1)
    function charges(m, points; tol = 1.0e-8)
        r, bs = ESPCheck.hf(m, "sto-3g"; tol)
        return esp_charges(points, r, bs, m), r, bs
    end
    cycle = [0.0 0.0 1.0; 1.0 0.0 0.0; 0.0 1.0 0.0]
    Q = Matrix(qr([0.3 -1.1 0.4; 0.9 0.2 -0.7; -0.5 0.6 1.3]).Q)
    Q .*= sign(det(Q))
    t = [1.7, -0.9, 2.3]
    for kind in (CHELPG(), MerzKollman())
        f, = charges(mol, kind)
        # The error of the SCF itself, from a run at a tighter threshold.
        scf_error = maximum(abs, charges(mol, kind; tol = 1.0e-11)[1].charges - f.charges)
        # Class (b): the rounding of the potentials and of the solution, amplified by the condition number.
        bound = 64 * f.condition * eps() * maximum(abs, f.charges) + scf_error
        for (what, m, points) in (
                ("translation", moved(Matrix(1.0I, 3, 3), t), kind), ("cyclic rotation", moved(cycle, zeros(3)), kind),
                ("points turned with the molecule", moved(Q, t), Q * esp_points(kind, mol) .+ t),
            )
            # The circles of latitude have the z axis as their pole, so no exchange of the axes keeps them.
            what == "cyclic rotation" && kind isa MerzKollman && continue
            g, = charges(m, points)
            d = maximum(abs, g.charges - f.charges)
            println("esp rigid motion, $(nameof(typeof(kind))), $(what): $(g.npoints) points, max |Δq| = $(d), bound $(bound)")
            @test g.npoints == f.npoints
            @test d <= bound
        end
        # A grid that stays: `q′ − q = C Jᵀ (V − J q)` with the new points' distances `J` and potential `V`, `C` the inverse of
        # the normal matrix on the charges that sum to zero, so `|q′_a − q_a| ≤ √C_aa ‖V − J q‖` by the Cauchy–Schwarz inequality.
        m = moved(Q, zeros(3))
        g, r, bs = charges(m, kind)
        X = esp_points(kind, m)
        J, Z = ESPCheck.distances(X, m), nullspace(ones(1, 4))
        C = Z * inv(Z' * J' * J * Z) * Z'
        change = g.charges - f.charges
        residual = ESPCheck.potential(X, r, bs, m) - J * f.charges
        limit = sqrt.([C[a, a] for a in 1:4]) .* norm(residual)
        println("esp rigid motion, $(nameof(typeof(kind))), fixed grid: Δq = $(change), limit $(limit)")
        @test all(abs.(change) .<= limit .+ bound)
        @test maximum(abs, change) > bound
        # The change is the least-squares correction itself.
        @test maximum(abs, C * J' * residual - change) <= bound
    end
end
