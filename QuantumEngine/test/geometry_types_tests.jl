# The options, state, result, convergence test and contract of `Geometry`, the oracle's `[OPT]` log
# line and the trajectory frame, and the model evaluators of `GeometryModels`.

@testmodule GeometryOracleLines begin
    using QuantumEngine

    export opt_lines

    """The `[OPT]` lines of the captured oracle stdout `name` (a file of `test/oracle/captured`)."""
    function opt_lines(name)
        path = joinpath(pkgdir(QuantumEngine), "test", "oracle", "captured", name * ".stdout")
        return filter(startswith("[OPT] Step"), readlines(path))
    end
end

@testitem "opt line: oracle bytes" setup = [GeometryOracleLines] begin
    using QuantumEngine.Geometry: write_opt_line
    # The energy and the gradient norm are read back from each captured line; the line written from
    # them is the captured line, byte for byte.
    for (name, n) in (("h2_opt", 5), ("water_pbe_631g_opt_1e10", 4))
        lines = GeometryOracleLines.opt_lines(name)
        @test length(lines) == n
        bad_match = String[]
        bad_bytes = String[]
        for line in lines
            m = match(r"^\[OPT\] Step +(\d+): E = +(-?\d+\.\d+) \|grad\| = (\S+)$", line)
            if isnothing(m)
                push!(bad_match, line)
                continue
            end
            io = IOBuffer()
            write_opt_line(io, parse(Int, m[1]), parse(Float64, m[2]), parse(Float64, m[3]))
            String(take!(io)) == line * "\n" || push!(bad_bytes, line)
        end
        @test isempty(bad_match)
        @test isempty(bad_bytes)
    end
    # Float32 values print through the same format.
    io = IOBuffer()
    write_opt_line(io, 12, -1.5f0, 2.5f-4)
    @test String(take!(io)) == "[OPT] Step  12: E =     -1.5000000000 |grad| = 2.500e-4\n"
end

@testitem "options: checks" setup = [Throws] begin
    using QuantumEngine.Geometry: OptimizationOptions
    for T in (Float64, Float32)
        o = OptimizationOptions{T}()
        @test o isa OptimizationOptions{T}
        @test (o.max_steps, o.grad_tol, o.rms_grad_tol, o.energy_tol, o.step_tol, o.require_all) ==
            (100, T(4.5e-4), T(3.0e-4), T(1.0e-6), T(1.8e-3), true)
        @test OptimizationOptions{T}(; max_steps = 7, require_all = false).max_steps == 7
        bad_positive = [(k, bad) for k in (:grad_tol, :rms_grad_tol, :energy_tol, :step_tol), bad in (zero(T), -one(T), T(NaN)) if !Throws.raises("geometry: $(k) must be positive", () -> OptimizationOptions{T}(; k => bad))]
        @test isempty(bad_positive)
        @test_throws "geometry: max_steps must be at least 1, got 0" OptimizationOptions{T}(; max_steps = 0)
    end
end

@testitem "converged: both criteria" begin
    using QuantumEngine.Geometry: OptimizationOptions, OptimizationState, converged
    # One gradient component g gives g_max = g and g_rms = g / √6 on a 3 × 2 gradient; with `all`,
    # every component is g and g_rms = g_max = g.
    function state(g; step = 3, ΔE = 1.0e-7, dx_max = 1.0e-3, all = false)
        G = zeros(3, 2)
        G[1] = g
        all && fill!(G, g)
        return OptimizationState{Float64}(zeros(3, 2), -1.0, G, step, ΔE, dx_max)
    end
    strict = OptimizationOptions{Float64}()
    @test converged(strict, state(1.0e-4))
    # Each clause of the require_all criterion false in turn.
    @test !converged(strict, state(5.0e-4))                 # g_max ≥ grad_tol
    @test !converged(strict, state(4.0e-4; all = true))     # g_max < grad_tol, g_rms ≥ rms_grad_tol
    @test !converged(strict, state(1.0e-4; ΔE = 2.0e-6))    # |ΔE| ≥ energy_tol after the first step
    @test converged(strict, state(1.0e-4; ΔE = 2.0e-6, step = 1))
    @test !converged(strict, state(1.0e-4; dx_max = 2.0e-3)) # dx_max ≥ step_tol
    # The oracle's criterion.
    loose = OptimizationOptions{Float64}(; require_all = false)
    @test converged(loose, state(1.0e-4; ΔE = 1.0, dx_max = 1.0))   # gradient clause alone
    @test converged(loose, state(1.0e-3))                           # energy clause alone, step > 1
    @test !converged(loose, state(1.0e-3; step = 1))                # no energy clause at step 1
    @test !converged(loose, state(1.0e-3; step = 2))                # none at step 2 either: the oracle's `step > 1` counts from 0
    @test !converged(loose, state(1.0e-3; ΔE = 1.0e-5))             # neither clause
    @test !converged(loose, state(5.0e-4; all = true, ΔE = 1.0e-5)) # g_rms = g_max = 5e-4 ≥ grad_tol
    @test converged(loose, state(4.0e-4; all = true, ΔE = 1.0e-5))  # g_rms = g_max = 4e-4 < grad_tol
    # An empty gradient has no component above any tolerance.
    none = OptimizationState{Float64}(zeros(3, 0), 0.0, zeros(3, 0), 1, 0.0, 0.0)
    @test converged(strict, none)
end

@testitem "state and result: construction" begin
    using QuantumEngine.Geometry: OptimizationState, OptimizationResult
    s = OptimizationState(zeros(3, 2), -1.0, ones(3, 2))
    @test (s.step, s.ΔE, s.dx_max) == (1, 0.0, 0.0)
    s32 = OptimizationState(zeros(Float32, 3, 2), -1.0f0, ones(Float32, 3, 2))
    @test s32 isa OptimizationState{Float32}
    @test_throws "geometry: X and G must both be 3 × natom, got 3 × 2 and 3 × 3" OptimizationState(zeros(3, 2), -1.0, ones(3, 3))
    @test_throws "geometry: X and G must both be 3 × natom, got 2 × 3 and 2 × 3" OptimizationState(zeros(2, 3), -1.0, ones(2, 3))
    r = OptimizationResult{Float64}(true, :converged, -1.0, zeros(3, 2), 4, 5, [-0.5, -1.0], [0.1, 1.0e-4])
    @test (r.converged, r.reason, r.energy, r.steps, r.evaluations) == (true, :converged, -1.0, 4, 5)
    @test r.energies == [-0.5, -1.0] && r.gnorms == [0.1, 1.0e-4]
end

@testitem "contract: AbstractOptimizer" begin
    using QuantumEngine.Geometry: Geometry, AbstractOptimizer, OptimizationState
    using TypeContracts: @verify
    struct Whole <: AbstractOptimizer end
    Geometry.step!(::Whole, ::OptimizationState) = :stepped
    Geometry.converged(::Whole, ::OptimizationState) = true
    struct NoStep <: AbstractOptimizer end
    Geometry.converged(::NoStep, ::OptimizationState) = true
    struct NoConverged <: AbstractOptimizer end
    Geometry.step!(::NoConverged, ::OptimizationState) = :stepped
    @test (@verify Whole).passed
    @test_throws ["NoStep does not satisfy interface contract", "step!("] @verify NoStep
    @test_throws ["NoConverged does not satisfy interface contract", "converged("] @verify NoConverged
end

@testitem "trajectory frame" setup = [Fixtures] begin
    using QuantumEngine: read_xyz
    using QuantumEngine.Geometry: write_trajectory_frame
    mol = Fixtures.water()
    X = [mol.atoms[a].position[k] + 0.1 * k for k in 1:3, a in 1:3]
    io = IOBuffer()
    write_trajectory_frame(io, mol, X, -76.5)
    text = String(take!(io))
    @test split(text, '\n')[2] == "E = -76.5"
    frame = only(read_xyz(IOBuffer(text)))
    @test [a.symbol for a in frame.atoms] == ["O", "H", "H"]
    @test maximum(abs, [frame.atoms[a].position[k] - X[k, a] for k in 1:3, a in 1:3]) < 1.0e-14
    # A view gives the same frame.
    io2 = IOBuffer()
    write_trajectory_frame(io2, mol, view(X, :, 1:3), -76.5)
    @test String(take!(io2)) == text
    @test_throws "geometry: X must be 3 × 3 for 3 atoms, got 3 × 2" write_trajectory_frame(io, mol, X[:, 1:2], 0.0)
    @test_throws "geometry: X must be 3 × 3 for 3 atoms, got 2 × 3" write_trajectory_frame(io, mol, X[1:2, :], 0.0)
end

@testitem "models: gradients" setup = [GeometryModels, Fixtures] begin
    using LinearAlgebra: I
    using QuantumEngine.System: Atom, Molecule
    using Random: Xoshiro
    using .GeometryModels: MorsePairs, Harmonic, positions

    moved(mol, a, k, s) = Molecule(
        [Atom(x.symbol, [x.position[i] + (n == a && i == k ? s : 0.0) for i in 1:3]) for (n, x) in enumerate(mol.atoms)]
    )
    # The central difference at h and at 2h: |G − g_h| must be within 2 (t + δE/h), with the
    # truncation estimate t = |g_h − g_2h| and δE the rounding of the energy, 4 eps max(|E|, 1).
    # Measured largest ratio over the six cases below: 0.24 (the bound is 1).
    function worst_ratio(model, mol; h = 1.0e-6)
        E, G = model(mol)
        ratio = 0.0
        for a in axes(G, 2), k in 1:3
            g(s) = (model(moved(mol, a, k, s))[1] - model(moved(mol, a, k, -s))[1]) / (2s)
            gh, g2h = g(h), g(2h)
            δ = 4 * eps() * max(abs(E), 1) / h
            ratio = max(ratio, abs(G[k, a] - gh) / (2 * (abs(gh - g2h) + δ)))
        end
        return ratio
    end
    for mol in (Fixtures.water(), Fixtures.h2o2(), Fixtures.benzene())
        n = length(mol.atoms)
        r = worst_ratio(MorsePairs{Float64}(0.2, 1.1, 2.3), mol)
        println("morse fd ratio ($(n) atoms): $(r)")
        @test r <= 1
        X0 = positions(Float64, mol) .+ 0.05 .* randn(Xoshiro(3), 3, n)
        A = randn(Xoshiro(4), 3n, 3n)
        r = worst_ratio(Harmonic{Float64}(A * A' + I, X0), mol)
        println("harmonic fd ratio ($(n) atoms): $(r)")
        @test r <= 1
    end
    # The gradient vanishes at the Morse minimum of a diatomic.
    d = Molecule([Atom("H", [0.0, 0.0, 0.0]), Atom("H", [0.0, 0.0, 2.3])])
    E, G = MorsePairs{Float64}(0.2, 1.1, 2.3)(d)
    @test iszero(E) && iszero(G)
    # Float32 evaluates in Float32 and agrees with Float64 within 8 eps(Float32) times the larger of 1
    # and the magnitude. Measured on this case: the energy differs by 0.91 and the gradient by 2.5
    # of those units of eps(Float32) (a few roundings in each pair term).
    mol = Fixtures.h2o2()
    mol32 = Molecule([Atom(a.symbol, Float32.(a.position)) for a in mol.atoms])
    E64, G64 = MorsePairs{Float64}(0.2, 1.1, 2.3)(mol)
    E32, G32 = MorsePairs{Float32}(0.2, 1.1, 2.3)(mol32)
    @test E32 isa Float32 && G32 isa Matrix{Float32}
    @test abs(E32 - E64) <= 8 * eps(Float32) * max(abs(E64), 1)
    @test maximum(abs, G32 - G64) <= 8 * eps(Float32) * max(maximum(abs, G64), 1)
    E, G = Harmonic{Float32}(Matrix{Float32}(I, 12, 12), positions(Float32, mol32))(mol32)
    @test E isa Float32 && G isa Matrix{Float32} && iszero(E) && iszero(G)
end

@testitem "geometry types: StrictMode policy" tags = [:checks] setup = [Fixtures, GeometryModels] begin
    using QuantumEngine.System: Atom, Molecule
    using QuantumEngine.Geometry: Geometry, OptimizationOptions, OptimizationState, converged, write_opt_line, write_trajectory_frame
    using StrictModeTest: test_signatures
    mol = Fixtures.water()
    sigs = Any[
        (write_opt_line, (IOBuffer, Int, Float64, Float64)),
        (write_opt_line, (IOBuffer, Int, Float32, Float32)),
        (write_trajectory_frame, (IOBuffer, typeof(mol), Matrix{Float64}, Float64)),
        (Geometry._check_tolerance, (String, Float64)),
        (Geometry._check_tolerance, (String, Float32)),
    ]
    for T in (Float64, Float32)
        push!(sigs, (converged, (OptimizationOptions{T}, OptimizationState{T})))
    end
    for T in (Float64, Float32)
        M = Molecule{T, Vector{Atom{T}}}
        push!(sigs, (GeometryModels.MorsePairs{T}(T(0.2), T(1.1), T(2.3)), (M,)))
        push!(sigs, (GeometryModels.Harmonic{T}(zeros(T, 12, 12), zeros(T, 3, 4)), (M,)))
    end
    @test all(f -> f.status === :pass, test_signatures(sigs; guarantees = (:typestable, :noboxing)))
end

@testitem "errors: geometry prefix" begin
    using QuantumEngine.Geometry: OptimizationOptions, OptimizationState, write_trajectory_frame
    using QuantumEngine.System: Atom, Molecule
    # Every error of the module starts with `geometry:`.
    mol = Molecule([Atom("H", [0.0, 0.0, 0.0])])
    for thrower in (
            () -> OptimizationOptions{Float64}(; max_steps = 0),
            () -> OptimizationOptions{Float64}(; grad_tol = 0.0),
            () -> OptimizationState(zeros(3, 1), 0.0, zeros(3, 2)),
            () -> write_trajectory_frame(IOBuffer(), mol, zeros(3, 2), 0.0),
        )
        err = try
            thrower()
            nothing
        catch e
            e
        end
        @test err isa Union{ArgumentError, DimensionMismatch}
        @test startswith(err.msg, "geometry:")
    end
end
