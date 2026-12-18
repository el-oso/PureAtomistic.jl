# The checks of the item "ks: threads", run as a script on four default threads (`-t 4,0`):
#
#   <julia> -t 4,0 --project=<test environment> ks_child.jl
#
# A Kohn–Sham run of water at four workers (the exchange-correlation pool and the pool of J and K
# together) equals itself across runs and the one-worker run within 1e-10, and the builders close
# their pools. The script exits with a failure when a check fails.
using Test, QuantumEngine
using QuantumEngine: build_basis, Molecule, Atom
using QuantumEngine.Units: ANGSTROM_TO_BOHR
using QuantumEngine.SCF: KohnSham, DirectJK, PackedJK, RestrictedReference, run_scf, SCFOptions
using QuantumEngine.DFT: resolve_functional

@testset "ks workers" begin
    @test Threads.nthreads(:default) == 4
    mol = Molecule(
        [
            Atom("O", [0.0, 0.0, 0.1173] .* ANGSTROM_TO_BOHR),
            Atom("H", [0.0, 0.7572, -0.4692] .* ANGSTROM_TO_BOHR),
            Atom("H", [0.0, -0.7572, -0.4692] .* ANGSTROM_TO_BOHR),
        ]
    )
    bs = build_basis(mol, "6-31g")
    method = KohnSham(resolve_functional(Val(:pbe0), Float64), DirectJK())
    run_ks = w -> run_scf(RestrictedReference(), mol, bs, method; options = SCFOptions(energy_tol = 1.0e-10, nworkers = w))
    r1 = run_ks(1)
    r4 = run_ks(4)
    r4b = run_ks(4)
    @test r4.energy == r4b.energy
    @test abs(r4.energy - r1.energy) <= 1.0e-10
    # The pools are closed: the same configuration starts again.
    @test run_ks(4).energy == r4.energy
end
