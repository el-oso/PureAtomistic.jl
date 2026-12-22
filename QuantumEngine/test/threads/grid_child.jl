# The check of the item "grid: determinism at four threads", run as a script under `julia -t 4,0`:
#
#   julia -t 4,0 --project=<test environment> grid_child.jl
#
# The molecular grid of water built by 1, 2, 4 and 30 workers is equal, field by field, to the
# grid of one worker. The script exits with a failure when a check fails.
using Test, QuantumEngine
using QuantumEngine: build_basis, Molecule, Atom
using QuantumEngine.DFT: build_grid, grid_level_spec

@testset "grid workers" begin
    @test Threads.nthreads(:default) == 4
    mol = Molecule([Atom("O", [0.0, 0.0, 0.2217]), Atom("H", [0.0, 1.4309, -0.8867]), Atom("H", [0.0, -1.4309, -0.8867])])
    bs = build_basis(mol, "6-31g")
    spec = grid_level_spec(0)
    g = build_grid(mol, bs, spec)
    for nworkers in (2, 4, 30), _ in 1:3
        @test build_grid(mol, bs, spec; nworkers) == g
    end
end
