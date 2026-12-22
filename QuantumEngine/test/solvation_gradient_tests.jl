# The gradient of the solvated energy against differences of the energy, its invariances, and the
# smoothness of the energy that the smooth cavity gives.

@testmodule SolvatedGradients begin
    using QuantumEngine
    using QuantumEngine.SCF: HartreeFock, PackedJK, SCFOptions, SolvationOptions, WithSolvation
    using QuantumEngine.Solvation: CavityOptions, build_cavity
    using QuantumEngine.Gradients: Evaluator
    using ..FDHessian: fd_reference, with_positions

    export evaluator, options, differences, positions, kept_points

    options(; epsilon = 78.39, kw...) = SolvationOptions(; model = :cpcm, epsilon, cavity = CavityOptions(; kw...))

    evaluator(o; method = HartreeFock(PackedJK()), basis = "sto-3g", energy_tol = 1.0e-12, scf...) =
        Evaluator(WithSolvation(method, o), basis; scf_options = SCFOptions(; energy_tol, max_iterations = 200, scf...))

    positions(mol) = [mol.atoms[c].position[k] for k in 1:3, c in eachindex(mol.atoms)]

    # The energy displaced by `s` along coordinate `j`.
    function displaced(mol, j, s)
        X = positions(mol)
        X[j] += s
        return with_positions(mol, X)
    end

    # The points the hard cavity keeps, each by its atom and its direction from it.
    kept_points(mol, o) = (c = build_cavity(mol, o.cavity); (c.atom, c.normals))

    # The central differences of the energy, extrapolated, and their error bound, at the coordinates `js`;
    # `δ` bounds the error of one energy.
    function differences(ev, mol, js; h = 2.5e-4, δ = 1.0e-12)
        D(s) = [(ev(displaced(mol, j, s))[1] - ev(displaced(mol, j, -s))[1]) / 2s for j in js]
        return fd_reference(D(h), D(2h), D(4h), δ, h)
    end
end

@testitem "solvation gradient: smooth" setup = [Fixtures, FDHessian, SolvatedGradients] begin
    using .SolvatedGradients
    ev = evaluator(options(; switching = :iswig))
    mol = Fixtures.water_rhf_sto3g_min()
    E, G = ev(mol)
    R, bound = differences(ev, mol, 1:9)
    println("solvation gradient: smooth, largest deviation $(maximum(abs, vec(G) - R)), bound $(maximum(bound))")
    @test all(abs.(vec(G) - R) .<= bound)
    @test maximum(bound) < 1.0e-6
    @test all(k -> abs(sum(G[k, :])) < 1.0e-10, 1:3)
end

@testitem "solvation gradient: fixed points" setup = [Fixtures, FDHessian, SolvatedGradients] begin
    using .SolvatedGradients
    using .SolvatedGradients: displaced
    o = options()
    mol, h = Fixtures.water_rhf_sto3g_min(), 2.5e-4
    points = kept_points(mol, o)
    @test all(kept_points(displaced(mol, j, s), o) == points for j in 1:9 for s in (h, -h, 2h, -2h, 4h, -4h))
    ev = evaluator(o)
    E, G = ev(mol)
    R, bound = differences(ev, mol, 1:9; h)
    println("solvation gradient: fixed points, largest deviation $(maximum(abs, vec(G) - R)), bound $(maximum(bound))")
    @test all(abs.(vec(G) - R) .<= bound)
    @test maximum(bound) < 1.0e-6
    @test all(k -> abs(sum(G[k, :])) < 1.0e-10, 1:3)
end

@testitem "solvation gradient: uhf" setup = [Fixtures, FDHessian, SolvatedGradients] begin
    using .SolvatedGradients
    using QuantumEngine: PointCharge
    using StaticArrays: SVector
    for switching in (:none, :iswig)
        # The external charge beside OH separates its two π orbitals.
        ev = evaluator(options(; switching); newton_below = 1.0e-2)
        oh = Fixtures.oh_radical()
        mol = Molecule(oh.atoms; multiplicity = 2, point_charges = [PointCharge(0.3, SVector(5.0, 0.0, 0.5))])
        E, G = ev(mol)
        R, bound = differences(ev, mol, 1:6; δ = 1.0e-11)
        @test all(abs.(vec(G) - R) .<= bound)
        @test maximum(bound) < 1.0e-6
    end
end

@testitem "solvation gradient: ks" tags = [:checks] setup = [Fixtures, FDHessian, SolvatedGradients] begin
    using .SolvatedGradients
    using QuantumEngine.SCF: KohnSham, PackedJK
    using QuantumEngine.DFT: resolve_functional, grid_level_spec
    lda = KohnSham(resolve_functional(Val(:lda)), PackedJK(); grid = grid_level_spec(1))
    ev = evaluator(options(; switching = :iswig); method = lda)
    mol = Fixtures.water_rhf_sto3g_min()
    E, G = ev(mol)
    R, bound = differences(ev, mol, [3, 5, 6]; δ = 1.0e-11)
    @test all(abs.(vec(G)[[3, 5, 6]] - R) .<= bound)
    @test maximum(bound) < 1.0e-6
end

# The component against differences of the solvation energy at a fixed density matrix, with ghosts and
# external point charges, for an arbitrary symmetric density.
@testitem "solvation gradient: component" setup = [Fixtures, FDHessian, SolvatedGradients] begin
    using .SolvatedGradients
    using .SolvatedGradients: displaced
    using QuantumEngine: PointCharge
    using QuantumEngine.Integrals: PotentialWorkspace
    using QuantumEngine.Solvation: build_cavity, CPCM, solvation_fock!, solvation_gradient!
    using OffsetArrays: OffsetArray
    using StaticArrays: SVector
    using Random: Xoshiro
    w = Fixtures.water_rhf_sto3g_min()
    mol = Molecule([w.atoms; Atom("H@", [2.0, 0.5, 0.3])]; point_charges = [PointCharge(0.4, SVector(6.0, 1.0, -7.0))])
    o = options(; switching = :iswig, order = 26)
    n = build_basis(mol, "sto-3g").nao
    A = randn(Xoshiro(5), n, n)
    P = (A + A') / 2
    function parts(m; f = (pcm, bs, ws) -> solvation_fock!(zeros(n, n), pcm, bs, P, m, ws))
        bs = build_basis(m, "sto-3g")
        pcm = CPCM(build_cavity(m, o.cavity), o.epsilon)
        return f(pcm, bs, PotentialWorkspace(bs, length(pcm.q)))
    end
    G = zeros(4, 3)
    E = parts(mol; f = (pcm, bs, ws) -> solvation_gradient!(G, pcm, bs, P, mol, ws))
    @test E ≈ parts(mol) rtol = 1.0e-13
    h, js = 1.0e-3, 1:12
    D(s) = [(parts(displaced(mol, j, s)) - parts(displaced(mol, j, -s))) / 2s for j in js]
    R, bound = FDHessian.fd_reference(D(h), D(2h), D(4h), 1.0e4 * eps() * abs(E), h)
    @test all(abs.(vec(G') - R) .<= bound)
    @test maximum(bound) < 1.0e-4 * maximum(abs, G)
    # The gradient is added to `G`, whatever its axes.
    Go = OffsetArray(ones(4, 3), -2, 5)
    parts(mol; f = (pcm, bs, ws) -> solvation_gradient!(Go, pcm, bs, P, mol, ws))
    @test parent(Go) ≈ G .+ 1 rtol = 1.0e-13
    @test_throws "solvation: the cavity has 4 atoms, the molecule 3, and G is 4×3" parts(mol; f = (pcm, bs, ws) -> solvation_gradient!(G, pcm, bs, P, w, ws))
end

# H2 with unequal radii, stretched by 0.05 bohr around a distance at which a Lebedev point of the first
# sphere is uncovered: the hard cavity's energy jumps there, the smooth one's does not.
@testitem "pcm: smooth scan" setup = [Fixtures, FDHessian, SolvatedGradients] begin
    using .SolvatedGradients
    using QuantumEngine.DFT: lebedev_rule
    using QuantumEngine.Units: ANGSTROM_TO_BOHR as Å
    r1, r2 = 1.2Å, 1.3Å
    # The point r1 u is on the second sphere when r1² − 2 r1 u_z d + d² = r2².
    uz = lebedev_rule(110, Float64)[1][3, :]
    events = [r1 * u + sqrt(r2^2 - r1^2 * (1 - u^2)) for u in uz if r2^2 > r1^2 * (1 - u^2)]
    d0 = events[argmin(abs.(events .- 2.2))]
    @test abs(d0 - 2.2) < 0.5
    function largest_second_difference(switching)
        ev = evaluator(options(; switching, radii = [r1, r2]))
        E = [ev(Molecule([Atom("H", zeros(3)), Atom("H", [0, 0, d])]))[1] for d in range(d0 - 0.025, d0 + 0.025; length = 51)]
        return maximum(abs, E[3:end] - 2 * E[2:(end - 1)] + E[1:(end - 2)])
    end
    smooth, hard = largest_second_difference(:iswig), largest_second_difference(:none)
    println("pcm: smooth scan at $d0 bohr: largest second difference $smooth (smooth), $hard (hard)")
    @test smooth < 3.0e-7
    @test hard > 3.0e-6
end

@testitem "pcm: optimize" tags = [:checks] setup = [Fixtures, FDHessian, SolvatedGradients] begin
    using .SolvatedGradients
    using QuantumEngine.Geometry: optimize, OptimizationOptions
    using .FDHessian: with_positions
    ev = evaluator(options(; switching = :iswig); energy_tol = 1.0e-9)
    start = Fixtures.water_rhf_sto3g_min()
    r = optimize(ev, start)
    @test r.converged
    @test r.energy < ev(start)[1]
    @test maximum(abs, ev(with_positions(start, r.geometry))[2]) < 1.0e-3
    # In the hard cavity the energy can jump under a step, so the run need not converge.
    hard = evaluator(options(); energy_tol = 1.0e-9)
    @test optimize(hard, start; options = OptimizationOptions{Float64}(; max_steps = 30)).energy < hard(start)[1]
end

@testitem "solvation gradient: refusals" setup = [Fixtures, FDHessian, SolvatedGradients] begin
    using .SolvatedGradients
    using QuantumEngine.SCF: WithField, HartreeFock, PackedJK
    using StaticArrays: SVector
    @test_throws NotImplemented evaluator(options(); method = WithField(HartreeFock(PackedJK()), SVector(0.0, 0.0, 0.1)))
end

# An input wraps every method in `WithSolvation`; with the inert model the Hessian is that of the method.
@testitem "solvation hessian: inert model" tags = [:checks] setup = [Fixtures, FDHessian, SolvatedGradients] begin
    using QuantumEngine.SCF: HartreeFock, PackedJK, WithSolvation, SolvationOptions
    using QuantumEngine.Gradients: Evaluator
    using QuantumEngine.Vibrations: hessian
    hf = HartreeFock(PackedJK())
    a = hessian(Evaluator(hf, "sto-3g"), Fixtures.h2())
    b = hessian(Evaluator(WithSolvation(hf, SolvationOptions()), "sto-3g"), Fixtures.h2())
    @test a.hessian == b.hessian
    @test_throws NotImplemented hessian(evaluator(options()), Fixtures.h2())
end

# The methods of a solvated builder and evaluator that a run of a restricted Hartree–Fock energy does not reach.
@testitem "solvation: passed through or refused" setup = [Fixtures, FDHessian, SolvatedGradients] begin
    using .SolvatedGradients: options, evaluator
    using QuantumEngine.Gradients: GradientWorkspace, unsolvated
    using QuantumEngine.SCF: fock_builder, exact_exchange, on_iteration!, HartreeFock, PackedJK, RIJK, RestrictedReference, WithField, WithSolvation
    using QuantumEngine.Vibrations: hessian
    using StaticArrays: SVector
    mol = Fixtures.h2()
    bs = build_basis(mol, "sto-3g")
    Z = zeros(2, 2)
    in_field = WithSolvation(WithField(HartreeFock(PackedJK()), SVector(0.0, 0.0, 0.1)), options())
    b = fock_builder(in_field, RestrictedReference(), bs, mol, Z, Z; nworkers = 1, memory_limit_bytes = 10^7)
    @test exact_exchange(b) == 1
    @test isnothing(on_iteration!(b, (Z,), Z, 1))
    @test_throws "not a FieldBuilder" GradientWorkspace(mol, bs, b)
    close(b)
    ev = evaluator(options(); method = HartreeFock(RIJK(bs)))
    @test unsolvated(ev).method === ev.method.method
    @test_throws NotImplemented hessian(ev, mol)
end
