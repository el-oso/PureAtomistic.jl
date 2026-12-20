# The checks of the item "xc: determinism", run as a script on four default threads (`-t 4,0`):
#
#   <julia> -t 4,0 --project=<test environment> xc_child.jl
#
# The restricted exchange-correlation energy and potential of water at four workers are equal across
# runs and across two workspaces, and within 1e-13 of the one-worker result; a closed pooled workspace
# refuses to run; the unrestricted potential of the O2 triplet at two workers is within 1e-13 of the
# one-worker result. The script exits with a failure when a check fails.
using Test, QuantumEngine
using QuantumEngine: build_basis, Molecule, Atom
using QuantumEngine.Units: ANGSTROM_TO_BOHR
using QuantumEngine.DFT: build_grid, grid_level_spec, resolve_functional, XCWorkspace, xc_energy_potential!
using QuantumEngine.SCF: run_scf, UnrestrictedReference, HartreeFock, DirectJK, SCFOptions, alpha_density, beta_density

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
    # A pooled workspace refuses to run after `close`.
    ws = XCWorkspace(spec, grid, bs; nworkers = 2)
    close(ws)
    @test_throws "closed" xc_energy_potential!(zeros(bs.nao, bs.nao), ws, zeros(bs.nao, bs.nao))
end

# The unrestricted potential of the O2 triplet at two workers: two workers add the batches in a
# different order than one, so the energy and the potentials agree to rounding, not bitwise.
@testset "uxc workers" begin
    mol = Molecule(
        [
            Atom("O", [0.0, 0.0, 0.0] .* ANGSTROM_TO_BOHR),
            Atom("O", [1.208, 0.0, 0.0] .* ANGSTROM_TO_BOHR),
        ]; multiplicity = 3,
    )
    bs = build_basis(mol, "6-31g")
    r = run_scf(UnrestrictedReference(), mol, bs, HartreeFock(DirectJK()); options = SCFOptions(energy_tol = 1.0e-10))
    Pα, Pβ = alpha_density(r), beta_density(r)
    grid = build_grid(mol, bs, grid_level_spec(0))
    spec = resolve_functional(Val(:pbe), Float64)
    function evaluate(nworkers)
        ws = XCWorkspace{Float64}(spec, grid, bs; nworkers)
        try
            Vα, Vβ = zeros(bs.nao, bs.nao), zeros(bs.nao, bs.nao)
            return xc_energy_potential!(Vα, Vβ, ws, Pα, Pβ), Vα, Vβ
        finally
            close(ws)
        end
    end
    E1, Vα1, Vβ1 = evaluate(1)
    E2, Vα2, Vβ2 = evaluate(2)
    # Rounding of a sum reordered over the batches; measured at most 1e-13 across runs.
    @test abs(E1 - E2) <= 1.0e-13
    @test maximum(abs.(Vα1 .- Vα2)) <= 1.0e-13
    @test maximum(abs.(Vβ1 .- Vβ2)) <= 1.0e-13
end
