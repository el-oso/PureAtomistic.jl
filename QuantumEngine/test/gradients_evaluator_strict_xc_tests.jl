# The StrictMode proofs of the constructors of the exchange-correlation workspaces, which the whole-package sweep does not judge.

@testitem "evaluator: strict exchange-correlation workspaces" tags = [:checks] setup = [Fixtures] begin
    using StrictModeTest: test_signatures
    using QuantumEngine.DFT: XCWorkspace, XCGradientWorkspace, resolve_functional, build_grid, grid_level_spec
    water = Fixtures.water()
    bs = build_basis(water, "sto-3g")
    spec = resolve_functional(Val(:pbe), Float64)
    grid = build_grid(water, bs, grid_level_spec(1))
    energy_ws(s, g, b, nw) = XCWorkspace{Float64}(s, g, b; nworkers = nw)
    gradient_ws(s, g, b, m, nw) = XCGradientWorkspace{Float64}(s, g, b, m; nworkers = nw)
    G, S, B, M = typeof(grid), typeof(spec), typeof(bs), typeof(water)
    @test all(f -> f.status === :pass, test_signatures(Any[(energy_ws, (S, G, B, Int)), (gradient_ws, (S, G, B, M, Int))]; guarantees = (:typestable, :noboxing)))
    # One and two workers give one type, with a pool only for two.
    for (make, args) in ((energy_ws, (spec, grid, bs)), (gradient_ws, (spec, grid, bs, water)))
        serial, threaded = make(args..., 1), make(args..., 2)
        try
            @test typeof(serial) === typeof(threaded)
            @test isnothing(serial.pool) && !isnothing(threaded.pool)
        finally
            close(serial)
            close(threaded)
        end
    end
end
