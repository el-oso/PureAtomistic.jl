# The checks of the items "ks: threads" and "ks: signatures at three workers", run as a script on four
# default threads (`-t 4,0`); the argument `signatures` selects the second item's check:
#
#   <julia> -t 4,0 --project=<test environment> ks_child.jl [signatures]
#
# A Kohn–Sham run of water at four workers (the exchange-correlation pool and the pool of J and K
# together) equals itself across runs and the one-worker run within 1e-10, and the builders close
# their pools. The script exits with a failure when a check fails.
using Test, QuantumEngine
using QuantumEngine: build_basis, Molecule, Atom
using QuantumEngine.Units: ANGSTROM_TO_BOHR
using QuantumEngine.SCF: SCF, KohnSham, DirectJK, PackedJK, RestrictedReference, run_scf, SCFOptions, fock_builder, fock!,
    exact_exchange, on_iteration!
using QuantumEngine.DFT: resolve_functional
using StrictModeTest: test_signatures

"signatures" in ARGS || @testset "ks workers" begin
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

# The builder of a PBE run on the integral-direct path at three workers (a pool for the exchange-
# correlation term and one for J and K), on the signatures of the builder's kernels that the item
# "ks: kernels hold the StrictMode policy" proves at one worker.
"signatures" in ARGS && @testset "ks signatures at three workers" begin
    @test Threads.nthreads(:default) == 4
    mol = Molecule(
        [
            Atom("O", [0.0, 0.0, 0.1173] .* ANGSTROM_TO_BOHR),
            Atom("H", [0.0, 0.7572, -0.4692] .* ANGSTROM_TO_BOHR),
            Atom("H", [0.0, -0.7572, -0.4692] .* ANGSTROM_TO_BOHR),
        ]
    )
    bs = build_basis(mol, "6-31g")
    S, H = QuantumEngine.Integrals.overlap(bs), QuantumEngine.Integrals.core_hamiltonian(bs, mol)
    M = Matrix{Float64}
    V = Vector{Float64}
    T1, T2 = Tuple{M}, NTuple{2, M}
    m = KohnSham(resolve_functional(Val(:pbe), Float64), DirectJK())
    b = fock_builder(m, RestrictedReference(), bs, mol, S, H; nworkers = 3, memory_limit_bytes = 10^8)
    B, X, I = typeof(b), typeof(b.xc), typeof(b.hf)
    sigs = Any[
        (fock!, (T1, B, T1, T1, Tuple{V})), (fock!, (T2, B, T2, T2, NTuple{2, V})),
        (SCF._fock!, (T1, I, T1, T1, Tuple{V}, Float64, X)), (SCF._fock!, (T2, I, T2, T2, NTuple{2, V}, Float64, X)),
        (SCF._xc!, (X, T2, Val{1})), (SCF._xc!, (X, T2, Val{2})), (SCF._add_xc!, (M, X, Int)),
        (SCF._xc_shares_memory, (M, X)), (SCF._close_xc, (X,)), (close, (B,)), (exact_exchange, (B,)),
        (on_iteration!, (B, M, M, Int)), (SCF._densities, (B,)), (SCF._ks_exchange, (Type{Float64}, typeof(m.spec))),
        (SCF._check_builder, (typeof(m), typeof(bs), Int, Int, Int)), (SCF._ks_builder, (I, X, Float64)),
    ]
    close(b)
    @test all(f -> f.status === :pass, test_signatures(sigs; guarantees = (:typestable, :noboxing)))
end
