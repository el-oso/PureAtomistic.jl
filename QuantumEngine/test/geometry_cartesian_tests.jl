# The Cartesian optimizers of `Geometry`, `CartesianBFGS` and `CartesianLBFGS`, on the model evaluators
# of `GeometryModels` and on H2 with a self-consistent field.

@testitem "cartesian: morse" setup = [GeometryModels, RICCheck] begin
    using QuantumEngine.Geometry: optimize, CartesianBFGS, CartesianLBFGS, OptimizationOptions, OptimizationResult
    De, a, re = 0.2, 1.0, 2.9
    # Float64 here; Float32 in "cartesian: morse float32". m = 2 wraps the L-BFGS history.
    T = Float64
    for opt in (CartesianBFGS{T}(), CartesianLBFGS{T}(), CartesianLBFGS{T}(; m = 2))
        # At the minimum each pair is within grad_tol / (2 De a²) of re (see "ric: morse").
        bound = OptimizationOptions{T}().grad_tol / (2 * De * a^2)
        for X0 in (RICCheck.triangle(re), RICCheck.tetrahedron(re))
            res = optimize(GeometryModels.MorsePairs{T}(De, a, re), RICCheck.carbons(T, X0); optimizer = opt)
            @test res isa OptimizationResult{T}
            @test res.converged && res.reason === :converged
            @test res.evaluations >= res.steps == length(res.energies)
            @test all(abs.(RICCheck.distances(res.geometry) .- re) .<= bound)
            @test issorted(res.energies; rev = true)
        end
    end
end

@testitem "cartesian: morse float32" tags = [:checks] setup = [GeometryModels, RICCheck] begin
    using QuantumEngine.Geometry: optimize, CartesianBFGS, CartesianLBFGS, OptimizationOptions
    De, a, re = 0.2f0, 1.0f0, 2.9f0
    bound = OptimizationOptions{Float32}().grad_tol / (2 * De * a^2)
    for opt in (CartesianBFGS{Float32}(), CartesianLBFGS{Float32}()), X0 in (RICCheck.triangle(re), RICCheck.tetrahedron(re))
        res = optimize(GeometryModels.MorsePairs{Float32}(De, a, re), RICCheck.carbons(Float32, X0); optimizer = opt)
        @test res.converged
        @test all(abs.(RICCheck.distances(res.geometry) .- re) .<= bound)
    end
end

@testitem "cartesian: oracle criteria" setup = [GeometryModels, RICCheck] begin
    using LinearAlgebra: norm
    using QuantumEngine.Geometry: optimize, CartesianBFGS, CartesianLBFGS, OptimizationOptions
    re = 2.9
    mol = RICCheck.carbons(Float64, RICCheck.tetrahedron(re))
    opts = OptimizationOptions{Float64}(; require_all = false)
    for opt in (CartesianBFGS(), CartesianLBFGS())
        rec = RICCheck.Recording(GeometryModels.MorsePairs{Float64}(0.2, 1.0, re))
        res = optimize(rec, mol; optimizer = opt, options = opts)
        # The oracle's Cartesian test: the run stops at the first accepted point whose gradient norm is
        # below grad_tol.
        @test res.converged
        @test res.gnorms[end] < opts.grad_tol <= minimum(res.gnorms[1:(end - 1)])
        @test norm(rec.gradients[end]) ≈ res.gnorms[end]
    end
end

@testitem "cartesian: step cap" setup = [RICCheck, Fixtures] begin
    using QuantumEngine.System: Atom, Molecule
    using QuantumEngine.Geometry: Geometry, CartesianBFGS, OptimizationOptions, OptimizationState
    p = [0.3, 0.0, 0.4, 0.05, 0.0, 0.0]
    @test Geometry._cap_atoms!(p, 0.1) ≈ [0.06, 0.0, 0.08, 0.01, 0.0, 0.0]
    @test Geometry._cap_atoms!([0.05, 0.0, 0.0], 0.1) == [0.05, 0.0, 0.0]
    # A target 0.5 bohr away: the first step moves no atom more than 0.10 bohr.
    mol = Fixtures.water()
    X0 = Geometry._coordinates(mol)
    model = RICCheck.BufferedHarmonic(0.5, X0 .+ 0.5 .* [1 -1 0; 0 1 -1; 1 0 1])
    opt = Geometry._bind(CartesianBFGS(), model, mol, OptimizationOptions{Float64}(), 2^31)
    E, G = model(mol)
    state = OptimizationState(copy(X0), E, copy(G))
    @test Geometry.step!(opt, state) === :stepped
    moves = [sqrt(sum(abs2, state.X[:, a] - X0[:, a])) for a in 1:3]
    @test maximum(moves) <= 0.1 * (1 + 4eps())
    @test maximum(moves) ≈ 0.1
end

@testitem "cartesian: contract" setup = [Throws] begin
    using QuantumEngine.Geometry: AbstractOptimizer, CartesianBFGS, CartesianLBFGS, OptimizationOptions, OptimizationState, converged, step!
    using TypeContracts: @verify
    @test CartesianBFGS{Float32}() isa AbstractOptimizer
    @test CartesianLBFGS{Float32}() isa AbstractOptimizer
    @test (@verify CartesianBFGS{Float64, Nothing}).passed
    @test (@verify CartesianLBFGS{Float64, Nothing}).passed
    s = OptimizationState{Float64}(zeros(3, 2), -1.0, fill(1.0e-5, 3, 2), 3, 1.0e-9, 1.0e-4)
    @test converged(CartesianBFGS(), s) == converged(OptimizationOptions{Float64}(), s) == true
    @test converged(CartesianLBFGS(), s)
    @test_throws "geometry: CartesianBFGS has the initial Hessian :lindh_simplified or :lindh, got :identity" CartesianBFGS(; initial_hessian = :identity)
    @test_throws "geometry: CartesianLBFGS needs m of at least 1, got 0" CartesianLBFGS(; m = 0)
    @test_throws "geometry: this CartesianBFGS is not bound" step!(CartesianBFGS(), s)
    @test_throws "geometry: this CartesianLBFGS is not bound" step!(CartesianLBFGS(), s)
end

@testitem "cartesian: memory budget" setup = [Fixtures, GeometryModels] begin
    using QuantumEngine.System: Atom, Molecule
    using QuantumEngine.Geometry: Geometry, CartesianBFGS, CartesianLBFGS, OptimizationOptions, optimize
    In = QuantumEngine.Input
    for T in (Float64, Float32)
        model = GeometryModels.MorsePairs{T}(0.2, 1.0, 2.9)
        mol = Molecule([Atom(a.symbol, T.(a.position)) for a in Fixtures.water().atoms])
        o = Geometry._bind(CartesianBFGS{T}(), model, mol, OptimizationOptions{T}(), 2^31)
        @test Geometry._cartesian_bfgs_bytes(T, 3, 0) == sum(sizeof, (o.H, o.H0, o.g, o.g0, o.p, o.s, o.y, o.v, o.Xt, o.Gp))
        l = Geometry._bind(CartesianLBFGS{T}(; m = 4), model, mol, OptimizationOptions{T}(), 2^31)
        @test Geometry._cartesian_lbfgs_bytes(T, 3, 4) == sum(sizeof, (l.S, l.Y, l.ρ, l.α, l.g, l.g0, l.p, l.Xt, l.Gp))
        # With a frozen atom (3 rows) and a bond: H only, and the two constraint workspaces.
        cs = [Geometry.Constraint(In.Constraint(In.FreezeAtom, (1, 0, 0, 0), nothing), mol), Geometry.Constraint(In.Constraint(In.FreezeBond, (1, 2, 0, 0), nothing), mol)]
        c = Geometry._bind(CartesianBFGS{T}(), model, mol, OptimizationOptions{T}(), 2^31, cs)
        arrays = (c.H, c.H0, c.g, c.g0, c.p, c.s, c.y, c.v, c.Xt, c.Gp, c.cws.Bc, c.cws.r, c.cws.A, c.cws.λ, c.qws.W, c.qws.S, c.qws.u, c.qws.λ, c.cws.cols, c.cws.ncol, c.qws.cols, c.qws.ncol)
        @test isempty(c.H0) && Geometry._cartesian_bfgs_bytes(T, 3, 4) == sum(sizeof, arrays)
    end
    println("CartesianBFGS bytes, benzene (N = 12): ", Geometry._cartesian_bfgs_bytes(Float64, 12, 0), "; 100 atoms: ", Geometry._cartesian_bfgs_bytes(Float64, 100, 0))
    println("CartesianLBFGS bytes (m = 10), benzene: ", Geometry._cartesian_lbfgs_bytes(Float64, 12, 10), "; 100 atoms: ", Geometry._cartesian_lbfgs_bytes(Float64, 100, 10))
    model = GeometryModels.MorsePairs{Float64}(0.2, 1.0, 2.9)
    mol = Fixtures.water()
    total = Geometry._cartesian_bfgs_bytes(Float64, 3, 0)
    @test_throws "geometry: optimize needs $(total) bytes, above memory_limit_bytes = $(total - 1)" optimize(model, mol; optimizer = CartesianBFGS(), memory_limit_bytes = total - 1)
end

@testitem "cartesian: h2 rhf" tags = [:checks] setup = [Fixtures] begin
    using QuantumEngine.System: Atom, Molecule
    using QuantumEngine.SCF: HartreeFock, PackedJK
    using QuantumEngine.Gradients: Evaluator
    using QuantumEngine.Geometry: optimize, CartesianBFGS, CartesianLBFGS, OptimizationOptions
    mol = Molecule([Atom("H", [0.0, 0.0, -0.8]), Atom("H", [0.0, 0.0, 0.8])])
    ev = Evaluator(HartreeFock(PackedJK()), "sto-3g")
    for opt in (CartesianBFGS(), CartesianLBFGS()), options in (OptimizationOptions{Float64}(), OptimizationOptions{Float64}(; require_all = false))
        res = optimize(ev, mol; optimizer = opt, options)
        r = res.geometry[3, 2] - res.geometry[3, 1]
        # The oracle's h2_opt (Cartesian BFGS, its own criteria) takes 5 evaluations.
        println("h2 rhf: $(nameof(typeof(opt))), require_all = $(options.require_all): r = $(r) bohr, E = $(res.energy), steps = $(res.steps), evaluations = $(res.evaluations) (oracle: 5)")
        @test res.converged
        @test abs(r - 1.346) <= 5.0e-3
        @test abs(res.energy + 1.117) <= 1.0e-3
        @test res.steps <= 10
        # The oracle's own path: its algorithm at its criteria takes its 5 evaluations to its final
        # bond length (r = 1.34601076 bohr, printed to 8 decimals; measured here 1.34601077).
        if opt isa CartesianBFGS && !options.require_all
            @test res.evaluations == 5
            @test abs(r - 1.34601076) <= 1.0e-6
        end
    end
end

@testitem "step!: allocation-free" tags = [:checks] setup = [RICCheck, Fixtures] begin
    using StrictModeTest: @test_noalloc
    using QuantumEngine.System: Atom, Molecule
    using QuantumEngine.Geometry: Geometry, CartesianBFGS, CartesianLBFGS, OptimizationOptions, OptimizationState, step!
    for T in (Float64, Float32), opt0 in (CartesianBFGS{T}(), CartesianLBFGS{T}(; m = 3))
        mol = Molecule([Atom(a.symbol, T.(a.position)) for a in Fixtures.water().atoms])
        X0 = Geometry._coordinates(mol)
        model = RICCheck.BufferedHarmonic(T(0.5), X0 .+ T(0.05) .* T[1 -1 0; 0 1 -1; 1 0 1])
        opt = Geometry._bind(opt0, model, mol, OptimizationOptions{T}(), 2^31)
        E, G = model(mol)
        state = OptimizationState(copy(X0), E, copy(G))
        @test (@test_noalloc step!(opt, state)) === :stepped
        @test state.step == 2
    end
    # With constraints: the range-space step from the inverse Hessian and the restore.
    for T in (Float64, Float32)
        mol = Molecule([Atom(a.symbol, T.(a.position)) for a in Fixtures.water().atoms])
        X0 = Geometry._coordinates(mol)
        model = RICCheck.BufferedHarmonic(T(0.5), X0 .+ T(0.05) .* T[1 -1 0; 0 1 -1; 1 0 1])
        In = QuantumEngine.Input
        cs = [Geometry.Constraint(In.Constraint(In.FreezeBond, (1, 2, 0, 0), nothing), mol)]
        opt = Geometry._bind(CartesianBFGS{T}(), model, mol, OptimizationOptions{T}(), 2^31, cs)
        E, G = model(mol)
        copyto!(opt.g, G)
        state = OptimizationState(copy(X0), E, copy(G))
        @test (@test_noalloc step!(opt, state)) === :stepped
    end
end

@testitem "cartesian: lindh initial hessian" tags = [:checks] setup = [Fixtures, RICCheck] begin
    using QuantumEngine.SCF: HartreeFock, PackedJK
    using QuantumEngine.Gradients: Evaluator
    using QuantumEngine.Geometry: Geometry, optimize, CartesianBFGS, OptimizationOptions
    using QuantumEngine.System: Atom, Molecule
    using LinearAlgebra: I, diagind
    using StrictModeTest: test_signatures
    mol = Fixtures.water()
    ev = Evaluator(HartreeFock(PackedJK()), "sto-3g")
    tight = OptimizationOptions{Float64}(; grad_tol = 1.0e-7, rms_grad_tol = 1.0e-7, energy_tol = 1.0e-12, step_tol = 1.0e-5)
    optimize(ev, mol; optimizer = CartesianBFGS(; initial_hessian = :lindh), options = tight)
    t = @elapsed res = optimize(ev, mol; optimizer = CartesianBFGS(; initial_hessian = :lindh), options = tight)
    ref = optimize(ev, mol; optimizer = CartesianBFGS(), options = tight)
    println("water RHF/STO-3G from :lindh: $(res.steps) steps, $(res.evaluations) evaluations, E = $(res.energy), $(round(t; digits = 2)) s; from :lindh_simplified: $(ref.steps) steps, E = $(ref.energy)")
    @test res.converged && ref.converged
    @test abs(res.energy - ref.energy) <= 1.0e-9
    @test maximum(abs, RICCheck.distances(res.geometry) .- RICCheck.distances(ref.geometry)) <= 1.0e-4
    # The budget of the :lindh start exceeds the default's by the Lindh workspace (n² + 3n + 24 entries, n + 4 integers).
    @test Geometry._cartesian_bfgs_bytes(Float64, 3, 0, :lindh) - Geometry._cartesian_bfgs_bytes(Float64, 3, 0) == 8 * (9 + 9 + 24) + 8 * (3 + 4)
    # The start inverse Hessian is the inverse of the Lindh model plus 0.05 on the diagonal.
    for T in (Float64, Float32)
        m = Molecule([Atom(a.symbol, T.(a.position)) for a in mol.atoms])
        o = Geometry._bind(CartesianBFGS{T}(; initial_hessian = :lindh), nothing, m, OptimizationOptions{T}(), 2^31)
        H = Geometry.model_hessian(m, Val(:lindh))
        H[diagind(H)] .+= T(0.05)
        @test o.H * H ≈ I atol = 100 * eps(T) * 9
        @test o.H0 == o.H
        sigs = Any[(Geometry._lindh_start!, (Matrix{T}, typeof(o.mol))), (Geometry._cartesian_bfgs, (Type{T}, Symbol, Nothing, typeof(o.mol), OptimizationOptions{T}, Vector{Geometry.Constraint{T}}, Int))]
        @test all(f -> f.status === :pass, test_signatures(sigs; guarantees = (:typestable, :noboxing)))
    end
end
