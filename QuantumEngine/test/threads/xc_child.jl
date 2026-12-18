# The checks of the item "xc: determinism", run as a script on four default threads (`-t 4,0`):
#
#   <julia> -t 4,0 --project=<test environment> xc_child.jl
#
# The restricted exchange-correlation energy and potential of water at four workers are equal across
# runs and across two workspaces, and within 1e-13 of the one-worker result. The script exits with a
# failure when a check fails.
using Test, QuantumEngine
using QuantumEngine: build_basis, Molecule, Atom
using QuantumEngine.Units: ANGSTROM_TO_BOHR
using QuantumEngine.DFT: build_grid, grid_level_spec, resolve_functional, XCWorkspace, xc_energy_potential!

run_xc = (spec, grid, bs, P, nworkers) -> begin
    ws = XCWorkspace{Float64}(spec, grid, bs; nworkers)
    try
        V = zeros(bs.nao, bs.nao)
        E = xc_energy_potential!(V, ws, P)
        V2 = zeros(bs.nao, bs.nao)
        E2 = xc_energy_potential!(V2, ws, P)
        return (E, V, E2, V2)
    finally
        close(ws)
    end
end

@testset "xc workers" begin
    @test Threads.nthreads(:default) == 4
    mol = Molecule(
        [
            Atom("O", [0.0, 0.0, 0.1173] .* ANGSTROM_TO_BOHR),
            Atom("H", [0.0, 0.7572, -0.4692] .* ANGSTROM_TO_BOHR),
            Atom("H", [0.0, -0.7572, -0.4692] .* ANGSTROM_TO_BOHR),
        ]
    )
    bs = build_basis(mol, "6-31g")
    grid = build_grid(mol, bs, grid_level_spec(1))
    # A positive semi-definite density matrix of occupied-orbital form from fixed columns.
    C = [sin(i * j + 0.3) / (i + j) for i in 1:bs.nao, j in 1:5]
    P = 2 .* (C * C')
    spec = resolve_functional(Val(:pbe), Float64)
    E1, V1, _, _ = run_xc(spec, grid, bs, P, 1)
    E4, V4, E4b, V4b = run_xc(spec, grid, bs, P, 4)
    Ea, Va, _, _ = run_xc(spec, grid, bs, P, 4)
    @test E4 == E4b && V4 == V4b
    @test E4 == Ea && V4 == Va
    @test abs(E4 - E1) <= 1.0e-13 && maximum(abs, V4 .- V1) <= 1.0e-13
end
