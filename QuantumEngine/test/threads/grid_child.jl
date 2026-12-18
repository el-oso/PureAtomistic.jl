# The check of the item "grid: determinism at four threads", run as a script under `julia -t 4,0`:
#
#   julia -t 4,0 --project=<test environment> grid_child.jl
#
# The molecular grid of benzene built by 1, 2, 4 and 30 workers is equal, field by field, to the
# grid of one worker. The script exits with a failure when a check fails.
using Test, QuantumEngine
using QuantumEngine: build_basis, Molecule, Atom
using QuantumEngine.DFT: build_grid, grid_level_spec

@testset "grid workers" begin
    @test Threads.nthreads(:default) == 4
    ring = Molecule(
        vcat(
            [Atom("C", [2.6 * cos(k * pi / 3), 2.6 * sin(k * pi / 3), 0.0]) for k in 0:5],
            [Atom("H", [4.6 * cos(k * pi / 3), 4.6 * sin(k * pi / 3), 0.0]) for k in 0:5],
        )
    )
    bs = build_basis(ring, "6-31g")
    spec = grid_level_spec(0)
    g = build_grid(ring, bs, spec)
    for nworkers in (2, 4, 30), _ in 1:3
        @test build_grid(ring, bs, spec; nworkers) == g
    end
end
