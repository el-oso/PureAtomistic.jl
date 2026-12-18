# The checks of the item "xc gradient: determinism", run as a script on four default threads (`-t 4,0`):
#
#   <julia> -t 4,0 --project=<test environment> gradients_child.jl
#
# The restricted exchange-correlation gradient of water at four workers is equal across runs and
# across two workspaces, and within 1e-12 of the one-worker result. The script exits with a failure
# when a check fails.
using Test, QuantumEngine
using QuantumEngine: build_basis, Molecule, Atom
using QuantumEngine.Units: ANGSTROM_TO_BOHR
using QuantumEngine.DFT: build_grid, grid_level_spec, resolve_functional, XCGradientWorkspace, xc_gradient!

run_grad = (spec, grid, bs, mol, P, nworkers) -> begin
    ws = XCGradientWorkspace{Float64}(spec, grid, bs, mol; nworkers)
    try
        G = zeros(length(mol.atoms), 3)
        xc_gradient!(G, ws, P)
        G2 = zeros(length(mol.atoms), 3)
        xc_gradient!(G2, ws, P)
        return (G, G2)
    finally
        close(ws)
    end
end

@testset "xc gradient workers" begin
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
    C = [sin(i * j + 0.3) / (i + j) for i in 1:bs.nao, j in 1:5]
    P = 2 .* (C * C')
    spec = resolve_functional(Val(:pbe), Float64)
    G1, _ = run_grad(spec, grid, bs, mol, P, 1)
    G4, G4b = run_grad(spec, grid, bs, mol, P, 4)
    Ga, _ = run_grad(spec, grid, bs, mol, P, 4)
    @test G4 == G4b
    @test G4 == Ga
    # Measured max |G4 − G1| is recorded by the item; the bound is the rounding of the reordered
    # sums over the batches.
    println("xc gradient workers: max |G4 - G1| = ", maximum(abs, G4 .- G1))
    @test maximum(abs, G4 .- G1) <= 1.0e-12
end
