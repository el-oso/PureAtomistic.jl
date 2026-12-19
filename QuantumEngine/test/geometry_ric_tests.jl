# The redundant-internal optimizer of `Geometry` and the `optimize` driver, on the model evaluators of
# `GeometryModels` and on H2 with a self-consistent field.

@testmodule RICCheck begin
    using LinearAlgebra: norm
    using QuantumEngine.System: Atom, Molecule
    using QuantumEngine.Errors: SCFNotConverged

    export carbons, triangle, tetrahedron, distances, BufferedHarmonic, FailsAt, Recording

    """The molecule of carbon atoms at the columns of `X` (bohr), in precision `T`."""
    carbons(::Type{T}, X) where {T} = Molecule([Atom("C", T.(X[:, c])) for c in axes(X, 2)])

    """An equilateral triangle of edge `re`, every coordinate then shifted by a fixed distortion."""
    function triangle(re)
        X = [0.0 re re / 2; 0.0 0.0 re * sqrt(3) / 2; 0.0 0.0 0.0]
        return X .+ 0.25 .* [0.0 0.3 -0.2; 0.0 -0.1 0.4; 0.0 0.2 0.1]
    end

    """A regular tetrahedron of edge `re`, every coordinate then shifted by a fixed distortion."""
    function tetrahedron(re)
        s = re / (2 * sqrt(2))
        X = s .* [1.0 1.0 -1.0 -1.0; 1.0 -1.0 1.0 -1.0; 1.0 -1.0 -1.0 1.0]
        return X .+ 0.25 .* [0.1 -0.3 0.2 0.4; -0.2 0.1 0.3 -0.1; 0.3 0.2 -0.4 0.1]
    end

    """The distances between every pair of the columns of `X`."""
    distances(X) = [norm(X[:, i] - X[:, j]) for j in axes(X, 2) for i in 1:(j - 1)]

    """
        BufferedHarmonic{T}(K, X0)

    The energy `K/2 Σ |x − x0|²` with the gradient written into a buffer the callable returns, so a
    call allocates nothing.
    """
    struct BufferedHarmonic{T}
        K::T
        X0::Matrix{T}
        G::Matrix{T}
    end
    BufferedHarmonic(K::T, X0::Matrix{T}) where {T} = BufferedHarmonic{T}(K, X0, zeros(T, size(X0)))

    function (h::BufferedHarmonic{T})(mol::Molecule) where {T}
        E = zero(T)
        for (c, i) in enumerate(eachindex(mol.atoms))
            p = mol.atoms[i].position
            for k in 1:3
                d = p[k] - h.X0[k, c]
                h.G[k, c] = h.K * d
                E += h.K * d * d / 2
            end
        end
        return E, h.G
    end

    """An evaluator that throws an `SCFNotConverged` on its `n`th call and otherwise calls `inner`."""
    mutable struct FailsAt{F}
        n::Int
        calls::Int
        inner::F
    end
    FailsAt(n, inner) = FailsAt(n, 0, inner)
    function (f::FailsAt)(mol)
        f.calls += 1
        f.calls == f.n && throw(SCFNotConverged("no convergence"))
        return f.inner(mol)
    end

    """An evaluator that records the energy and gradient of every call."""
    struct Recording{F}
        inner::F
        energies::Vector{Float64}
        gradients::Vector{Matrix{Float64}}
    end
    Recording(inner) = Recording(inner, Float64[], Matrix{Float64}[])
    function (r::Recording)(mol)
        E, G = r.inner(mol)
        push!(r.energies, E)
        push!(r.gradients, copy(G))
        return E, G
    end
end

@testitem "ric: morse" setup = [GeometryModels, RICCheck] begin
    using QuantumEngine.Geometry: optimize, OptimizationOptions, OptimizationResult
    De, a, re = 0.2, 1.0, 2.9
    for T in (Float64, Float32)
        o = OptimizationOptions{T}()
        # At the minimum the gradient is 2 De a² (r − re) along each pair; the run stops when its largest
        # component is below grad_tol, so each pair is within grad_tol / (2 De a²) of re.
        bound = o.grad_tol / (2 * De * a^2)
        for X0 in (RICCheck.triangle(re), RICCheck.tetrahedron(re))
            mol = RICCheck.carbons(T, X0)
            res = optimize(GeometryModels.MorsePairs{T}(De, a, re), mol)
            @test res isa OptimizationResult{T}
            @test res.converged && res.reason === :converged
            @test res.steps == length(res.energies) == length(res.gnorms)
            @test res.evaluations >= res.steps
            @test all(abs.(RICCheck.distances(res.geometry) .- re) .<= bound)
            @test issorted(res.energies; rev = true)
            @test res.energy == res.energies[end]
        end
    end
end

@testitem "ric: oracle criteria" setup = [GeometryModels, RICCheck] begin
    using QuantumEngine.Geometry: optimize, converged, OptimizationOptions, OptimizationState
    re = 2.9
    mol = RICCheck.carbons(Float64, RICCheck.tetrahedron(re))
    rec = RICCheck.Recording(GeometryModels.MorsePairs{Float64}(0.2, 1.0, re))
    opts = OptimizationOptions{Float64}(; require_all = false)
    res = optimize(rec, mol; options = opts)
    full = optimize(GeometryModels.MorsePairs{Float64}(0.2, 1.0, re), mol)
    @test res.converged && res.evaluations == res.steps == length(rec.energies)
    # The run stops at the first point that satisfies the oracle's rule and not before it.
    states = [
        OptimizationState{Float64}(zeros(3, 4), rec.energies[k], rec.gradients[k], k, k == 1 ? 0.0 : rec.energies[k] - rec.energies[k - 1], 0.0)
            for k in 1:res.steps
    ]
    @test converged(opts, states[end])
    @test !any(s -> converged(opts, s), states[1:(end - 1)])
    @test res.steps <= full.steps
end

@testitem "ric: topology change" setup = [GeometryModels, RICCheck] begin
    using LinearAlgebra: Diagonal, diag
    using QuantumEngine.Geometry: Geometry, optimize, step!, OptimizationState, OptimizationOptions, RICOptimizer
    # Three carbon atoms whose model minimum, 4.2 bohr, lies beyond the bond limit 1.30 (2 R_C) = 3.73
    # bohr: the two bonds of the start break as the pairs separate.
    X0 = [0.0 3.5 1.4286; 0.0 0.0 3.3042; 0.0 0.0 0.0]
    mol = RICCheck.carbons(Float64, X0)
    model = GeometryModels.MorsePairs{Float64}(0.2, 1.0, 4.2)
    E, G = model(mol)
    state = OptimizationState(copy(X0), E, G)
    function drive(bound, state)
        start = copy(bound.ri.primitives)
        changed = 0
        for _ in 1:30
            X, E0, k = copy(state.X), state.E, state.step
            if step!(bound, state) === :topology_changed
                changed += 1
                @test (state.X, state.E, state.step) == (X, E0, k)      # nothing moved
                bound = Geometry._rebuild(bound, state.X, 2^31)
                @test bound.ri.primitives != start
                # The restarted inverse Hessian is the diagonal of the initial values.
                @test bound.Hinv == Diagonal(diag(bound.Hinv))
                @test all(in((2.0, 5.0, 8.0)), diag(bound.Hinv))
                @test step!(bound, state) === :stepped
                start = copy(bound.ri.primitives)
            end
        end
        return changed
    end
    bound = Geometry._bind(RICOptimizer{Float64}(), model, mol, OptimizationOptions{Float64}(), 2^31)
    @test drive(bound, state) >= 1
    res = optimize(model, mol)
    @test res.converged
    @test issorted(res.energies; rev = true)
    @test all(abs.(RICCheck.distances(res.geometry) .- 4.2) .<= 4.5e-4 / (2 * 0.2))
end

@testitem "optimize: failures" setup = [GeometryModels, RICCheck] begin
    using QuantumEngine.Errors: OptimizationFailed, SCFNotConverged
    using QuantumEngine.Geometry: Geometry, optimize, OptimizationOptions, OptimizationState, RICOptimizer
    re = 2.9
    mol = RICCheck.carbons(Float64, RICCheck.triangle(re))
    model = GeometryModels.MorsePairs{Float64}(0.2, 1.0, re)
    # An error of the evaluator stops the run: the failure itself, after an error naming the step.
    caught(f) = try
        f()
        nothing
    catch e
        e
    end
    for (n, k) in ((3, 3), (1, 1))
        err = caught(() -> optimize(RICCheck.FailsAt(n, model), mol))
        @test err isa Geometry.OptimizationStepError
        @test err.failure isa OptimizationFailed
        @test sprint(showerror, err.failure) == "optimization: failed at step $(k)"
        @test err.cause isa SCFNotConverged
    end
    # A bad evaluator result is an error at step 1 as well.
    err = caught(() -> optimize(m -> (NaN, zeros(3, 3)), mol))
    @test err isa Geometry.OptimizationStepError && err.cause isa ArgumentError
    @test occursin("geometry: the evaluator returned the energy NaN", err.cause.msg)
    err = caught(() -> optimize(m -> (0.0, zeros(3, 2)), mol))
    @test err isa Geometry.OptimizationStepError && err.cause isa DimensionMismatch
    @test occursin("geometry: the evaluator's gradient must be 3 × 3, got 3 × 2", err.cause.msg)
    # Running out of steps returns the last point.
    res = optimize(model, mol; options = OptimizationOptions{Float64}(; max_steps = 2))
    @test !res.converged && res.reason === :max_steps
    @test res.steps == 3 && length(res.energies) == 3 && length(res.gnorms) == 3
    @test res.energy == res.energies[end] && size(res.geometry) == (3, 3)
    @test res.energy < res.energies[1]
    # Bad arguments fail before any evaluation.
    @test_throws "geometry: optimize has no constrained step: 1 constraints were given" optimize(model, mol; constraints = [1])
    @test_throws "geometry: internals needs" optimize(model, mol; memory_limit_bytes = 1000)
    @test_throws "geometry: this RICOptimizer is not bound to an evaluator" Geometry.step!(RICOptimizer{Float64}(), OptimizationState(zeros(3, 3), 0.0, zeros(3, 3)))
    @test_throws "geometry: initial_inverse must be three positive numbers" RICOptimizer{Float64}(; initial_inverse = (2.0, 0.0, 8.0))
    @test_throws "geometry: caps must be two positive numbers" RICOptimizer{Float64}(; caps = (0.3,))
    # A state of another size.
    bound = Geometry._bind(RICOptimizer{Float64}(), model, mol, OptimizationOptions{Float64}(), 2^31)
    @test_throws "geometry: the state must be 3 × 3 for 3 atoms, got 3 × 2" Geometry.step!(bound, OptimizationState(zeros(3, 2), 0.0, zeros(3, 2)))
end

@testitem "optimize: generic" setup = [GeometryModels, RICCheck] begin
    using OffsetArrays: OffsetVector
    using QuantumEngine.System: Molecule
    using QuantumEngine.Geometry: optimize
    re = 2.9
    mol = RICCheck.carbons(Float64, RICCheck.tetrahedron(re))
    model = GeometryModels.MorsePairs{Float64}(0.2, 1.0, re)
    ref = optimize(model, mol)
    for other in (Molecule(OffsetVector(mol.atoms, -3:0)), Molecule(view([mol.atoms; mol.atoms], 1:4)))
        res = optimize(model, other)
        @test res.geometry == ref.geometry
        @test (res.energies, res.gnorms, res.steps, res.evaluations) == (ref.energies, ref.gnorms, ref.steps, ref.evaluations)
    end
end

@testitem "optimize: single atom" begin
    using QuantumEngine.System: Atom, Molecule
    using QuantumEngine.Geometry: optimize, OptimizationOptions
    one = Molecule([Atom("H", [0.0, 0.0, 0.0])])
    # No internal coordinate: a zero gradient is converged at once, a nonzero one cannot be reduced.
    res = optimize(m -> (1.0, zeros(3, 1)), one)
    @test res.converged && res.steps == 1
    res = optimize(m -> (1.0, fill(0.1, 3, 1)), one; options = OptimizationOptions{Float64}(; max_steps = 3))
    @test !res.converged && res.reason === :max_steps && res.steps == 4
    @test res.geometry == zeros(3, 1)
end

@testitem "optimize: log and trajectory" setup = [GeometryModels, RICCheck] begin
    using QuantumEngine.Geometry: optimize, write_opt_line
    re = 2.9
    mol = RICCheck.carbons(Float64, RICCheck.triangle(re))
    log, traj = IOBuffer(), IOBuffer()
    res = optimize(GeometryModels.MorsePairs{Float64}(0.2, 1.0, re), mol; log, trajectory = traj)
    expected = IOBuffer()
    for k in 1:res.steps
        write_opt_line(expected, k, res.energies[k], res.gnorms[k])
    end
    @test String(take!(log)) == String(take!(expected))
    text = String(take!(traj))
    @test count("E = ", text) == res.steps
    @test endswith(strip(split(text, "E = ")[end][1:(findfirst('\n', split(text, "E = ")[end]) - 1)]), string(res.energies[end]))
end

@testitem "ric: contract" begin
    using QuantumEngine.Geometry: AbstractOptimizer, RICOptimizer, OptimizationOptions, OptimizationState, converged
    using TypeContracts: @verify
    @test RICOptimizer{Float32}() isa AbstractOptimizer
    @test (@verify RICOptimizer{Float64, Nothing}).passed
    # Before optimize binds it, the optimizer's own test is that of the default options.
    s = OptimizationState{Float64}(zeros(3, 2), -1.0, fill(1.0e-5, 3, 2), 3, 1.0e-9, 1.0e-4)
    @test converged(RICOptimizer{Float64}(), s) == converged(OptimizationOptions{Float64}(), s) == true
end

@testitem "ric: bfgs update" begin
    using LinearAlgebra: I, isposdef, Symmetric
    using QuantumEngine.Geometry: Geometry
    for T in (Float64, Float32)
        n = 5
        A = T[1 0.2 0 0 0.1; 0.2 2 0.3 0 0; 0 0.3 3 0.1 0; 0 0 0.1 1.5 0.2; 0.1 0 0 0.2 2.5]
        H = copy(A)
        s = T[0.3, -0.1, 0.2, 0.05, -0.2]
        y = T[0.5, -0.2, 0.6, 0.1, -0.3]
        ρ = 1 / (s' * y)
        expected = (I - ρ * s * y') * A * (I - ρ * y * s') + ρ * s * s'
        Geometry._bfgs_update!(H, zeros(T, n), s, y)
        @test H ≈ expected rtol = 20 * eps(T)
        @test H * y ≈ s rtol = 100 * eps(T)         # the secant condition
        @test isposdef(Symmetric(H))
        # sᵀy ≤ 1e-8: no update.
        H2 = copy(A)
        Geometry._bfgs_update!(H2, zeros(T, n), s, -y)
        @test H2 == A
    end
end

@testitem "ric: step caps" setup = [GeometryModels, RICCheck] begin
    using LinearAlgebra: Diagonal
    using QuantumEngine.Geometry: Geometry, RICOptimizer, OptimizationOptions, Stretch, Bend
    mol = RICCheck.carbons(Float64, RICCheck.triangle(2.9))
    model = GeometryModels.MorsePairs{Float64}(0.2, 1.0, 2.9)
    opt = Geometry._bind(RICOptimizer{Float64}(), model, mol, OptimizationOptions{Float64}(), 2^31)
    kinds = [p.kind for p in opt.ri.primitives]
    # Caps are 0.30 for a stretch and 0.50 for the others; the largest ratio to its cap scales the step.
    fill!(opt.dq, 0.0)
    @test iszero(Geometry._cap_ratio(opt))
    i = findfirst(==(Stretch), kinds)
    j = findfirst(==(Bend), kinds)
    @test !isnothing(i) && !isnothing(j)
    opt.dq[i] = 0.6
    @test Geometry._cap_ratio(opt) == 2.0
    opt.dq[j] = -0.75
    @test Geometry._cap_ratio(opt) == 2.0       # 0.6 / 0.30 = 2 exceeds 0.75 / 0.50 = 1.5
    opt.dq[j] = -1.5
    @test Geometry._cap_ratio(opt) == 3.0
    capped = RICOptimizer{Float64}(; caps = (0.1, 0.2))
    @test capped.caps == (0.1, 0.2) && capped.initial_inverse == (2.0, 5.0, 8.0)
    # The inverse Hessian starts at the diagonal of the initial values of each kind.
    tet = RICCheck.carbons(Float64, RICCheck.tetrahedron(2.9))
    wide = RICOptimizer{Float64}(; initial_inverse = (7.0, 11.0, 13.0))
    opt = Geometry._bind(wide, model, tet, OptimizationOptions{Float64}(), 2^31)
    expected = [p.kind === Stretch ? 7.0 : p.kind === Bend ? 11.0 : 13.0 for p in opt.ri.primitives]
    @test Set(expected) == Set([7.0, 11.0, 13.0])
    @test opt.Hinv == Diagonal(expected)
end

@testitem "ric: line search" setup = [GeometryModels, RICCheck] begin
    using QuantumEngine.Geometry: optimize
    re = 2.9
    # A stiff model: the first internal step, taken with the initial inverse Hessian, overshoots, and the
    # backtracking brings the energy down at every step.
    for De in (2.0, 20.0), X0 in (RICCheck.triangle(re), RICCheck.tetrahedron(re))
        res = optimize(GeometryModels.MorsePairs{Float64}(De, 1.0, re), RICCheck.carbons(Float64, X0))
        @test res.converged
        @test res.evaluations > res.steps
        @test all(diff(res.energies) .< 0)
    end
end

@testitem "ric: memory budget" setup = [Fixtures, GeometryModels] begin
    using QuantumEngine.System: Atom, Molecule
    using QuantumEngine.Geometry: Geometry, RICOptimizer, OptimizationOptions, internals
    for T in (Float64, Float32)
        mol = Molecule([Atom(a.symbol, T.(a.position)) for a in Fixtures.h2o2().atoms])
        opt = Geometry._bind(RICOptimizer{T}(), GeometryModels.MorsePairs{T}(0.2, 1.0, 2.9), mol, OptimizationOptions{T}(), 2^31)
        arrays = (
            opt.Z, opt.Hinv, opt.nbr, opt.cnt, opt.g, opt.p, opt.Xn, opt.Xt, opt.gq, opt.gq0, opt.q0, opt.dq, opt.v, opt.s, opt.y,
        )
        @test Geometry._ric_bytes(T, length(opt.ri.primitives), 4) == sum(sizeof, arrays)
    end
    # The evaluation form: the workspaces of the optimizer, those of the internals included.
    println("optimizer bytes, benzene (nq = 54, N = 12): ", Geometry._internals_bytes(Float64, 54, 12) + Geometry._ric_bytes(Float64, 54, 12))
    println("optimizer bytes, 100 atoms (nq = 500): ", Geometry._internals_bytes(Float64, 500, 100) + Geometry._ric_bytes(Float64, 500, 100))
    model = GeometryModels.MorsePairs{Float64}(0.2, 1.0, 2.9)
    mol = Fixtures.h2o2()
    nq = length(internals(mol).primitives)
    total = Geometry._internals_bytes(Float64, nq, 4) + Geometry._ric_bytes(Float64, nq, 4)
    @test Geometry.optimize(model, mol; options = OptimizationOptions{Float64}(; max_steps = 1), memory_limit_bytes = total) isa Geometry.OptimizationResult
    @test_throws "geometry: optimize needs $(total) bytes, above memory_limit_bytes = $(total - 1)" Geometry.optimize(model, mol; memory_limit_bytes = total - 1)
end

@testitem "ric: h2 rhf" setup = [Fixtures] begin
    using QuantumEngine.System: Atom, Molecule
    using QuantumEngine.SCF: HartreeFock, PackedJK
    using QuantumEngine.Gradients: Evaluator
    using QuantumEngine.Geometry: optimize
    mol = Molecule([Atom("H", [0.0, 0.0, -0.8]), Atom("H", [0.0, 0.0, 0.8])])
    log = IOBuffer()
    res = optimize(Evaluator(HartreeFock(PackedJK()), "sto-3g"), mol; log)
    r = res.geometry[3, 2] - res.geometry[3, 1]
    println("h2 rhf: r = $(r) bohr, E = $(res.energy), steps = $(res.steps), evaluations = $(res.evaluations)")
    println(String(take!(log)))
    @test res.converged
    @test abs(r - 1.346) <= 5.0e-3
    @test abs(res.energy + 1.117) <= 1.0e-3
    @test res.steps <= 10
end

@testitem "step!: allocation-free" tags = [:checks] setup = [RICCheck, Fixtures] begin
    using QuantumEngine.System: Atom, Molecule
    using QuantumEngine.Geometry: Geometry, RICOptimizer, OptimizationOptions, OptimizationState
    using StrictModeTest: @test_noalloc
    for T in (Float64, Float32)
        mol = Molecule([Atom(a.symbol, T.(a.position)) for a in Fixtures.water().atoms])
        X0 = Geometry._coordinates(mol)
        model = RICCheck.BufferedHarmonic(T(0.5), X0 .+ T(0.05) .* T[1 -1 0; 0 1 -1; 1 0 1])
        opt = Geometry._bind(RICOptimizer{T}(), model, mol, OptimizationOptions{T}(), 2^31)
        E, G = model(mol)
        state = OptimizationState(copy(X0), E, copy(G))
        @test (@test_noalloc Geometry.step!(opt, state)) === :stepped
        @test (@test_noalloc Geometry.step!(opt, state)) === :stepped
        @test state.step == 3
        # A stiff model makes the line search backtrack: more than one evaluation in a step.
        stiff = RICCheck.BufferedHarmonic(T(400), X0 .+ T(0.05) .* T[1 -1 0; 0 1 -1; 1 0 1])
        sopt = Geometry._bind(RICOptimizer{T}(), stiff, mol, OptimizationOptions{T}(), 2^31)
        Es, Gs = stiff(mol)
        sstate = OptimizationState(copy(X0), Es, copy(Gs))
        before = sopt.evaluations
        @test (@test_noalloc Geometry.step!(sopt, sstate)) === :stepped
        @test sopt.evaluations - before > 1
        # A geometry with other primitives: the step reports it and moves nothing.
        far = copy(X0)
        far[1, 3] += 20
        fstate = OptimizationState(far, Es, copy(Gs))
        @test (@test_noalloc Geometry.step!(sopt, fstate)) === :topology_changed
        @test isnothing(@test_noalloc Geometry._bfgs_update!(opt.Hinv, opt.v, opt.s, opt.y))
        @test (@test_noalloc Geometry._same_primitives!(opt.sink, state.X, opt.Z, true, opt.nbr, opt.cnt)) isa Bool
        @test isnothing(@test_noalloc Geometry._refresh!(opt, state.X))
        @test isnothing(@test_noalloc Geometry._set_atoms!(opt, state.X))
        @test (@test_noalloc Geometry._evaluate!(opt, state.X)) isa Tuple
    end
end

@testitem "ric: StrictMode policy" tags = [:checks] setup = [RICCheck, Fixtures] begin
    using QuantumEngine.System: Atom, Molecule
    using QuantumEngine.Errors: OptimizationFailed, SCFNotConverged
    using QuantumEngine.Geometry: Geometry, RICOptimizer, OptimizationOptions, OptimizationState, RedundantInternals, converged, step!
    using StrictModeTest: test_signatures
    sigs = Any[]
    for T in (Float64, Float32)
        M = Molecule{T, Vector{Atom{T}}}
        F = RICCheck.BufferedHarmonic{T}
        O = RICOptimizer{T, F}
        S = OptimizationState{T}
        append!(
            sigs, [
                (step!, (O, S)),
                (Geometry._step!, (O, S)),
                (converged, (O, S)),
                (converged, (RICOptimizer{T, Nothing}, S)),
                (Geometry._ric, (Type{T}, F, M, RedundantInternals{T}, Bool, NTuple{3, T}, NTuple{2, T}, OptimizationOptions{T})),
                (Geometry._ric_bytes, (Type{T}, Int, Int)),
                (Geometry._bind, (RICOptimizer{T, Nothing}, F, M, OptimizationOptions{T}, Int)),
                (Geometry._rebuild, (O, Matrix{T}, Int)),
                (Geometry._set_atoms!, (O, Matrix{T})),
                (Geometry._evaluate!, (O, Matrix{T})),
                (Geometry._cap_ratio, (O,)),
                (Geometry._refresh!, (O, Matrix{T})),
                (Geometry._bfgs_update!, (Matrix{T}, Vector{T}, Vector{T}, Vector{T})),
                (Geometry._same_primitives!, (Geometry._CompareSink, Matrix{T}, Vector{Int}, Bool, Matrix{Int}, Vector{Int})),
                (Geometry._traverse, (Geometry._CollectSink, Matrix{T}, Vector{Int}, Bool, Matrix{Int}, Vector{Int})),
                (Geometry._traverse, (Geometry._CompareSink, Matrix{T}, Vector{Int}, Bool, Matrix{Int}, Vector{Int})),
                (Geometry._emit, (Geometry._CollectSink, Geometry.Primitive)),
                (Geometry._emit, (Geometry._CompareSink, Geometry.Primitive)),
                (Geometry._primitives, (Matrix{T}, Vector{Int}, Bool)),
                (Geometry.optimize, (F, M)),
                (Geometry.optimize, (RICCheck.FailsAt{F}, M)),
                (Geometry.OptimizationStepError, (OptimizationFailed, SCFNotConverged)),
                (Geometry.OptimizationStepError, (OptimizationFailed, ErrorException)),
                (Geometry._report, (Nothing, Nothing, M, S, T)),
                (Geometry._report, (IOBuffer, IOBuffer, M, S, T)),
            ]
        )
    end
    # The keyword forms, through wrappers that pass the keywords.
    optimize_constraints(ev, mol, c) = Geometry.optimize(ev, mol; constraints = c)
    ric_kw(::Type{T}) where {T} = RICOptimizer{T}(; torsions = false, caps = (0.2, 0.4))
    optimize_kw(ev, mol, opt, log, traj) = Geometry.optimize(ev, mol; optimizer = opt, log, trajectory = traj)
    for T in (Float64, Float32)
        M = Molecule{T, Vector{Atom{T}}}
        push!(sigs, (ric_kw, (Type{T},)), (RICOptimizer{T}, ()))
        push!(sigs, (optimize_kw, (RICCheck.BufferedHarmonic{T}, M, RICOptimizer{T, Nothing}, IOBuffer, IOBuffer)))
        push!(sigs, (optimize_constraints, (RICCheck.BufferedHarmonic{T}, M, Vector{Int})))
    end
    @test all(f -> f.status === :pass, test_signatures(sigs; guarantees = (:typestable, :noboxing)))
    noalloc = filter(s -> endswith(string(nameof(s[1])), "!"), sigs)
    @test all(f -> f.status === :pass, test_signatures(noalloc; guarantees = (:noalloc,)))
end
