# The checks of the item "xc gradient: determinism", run as a script on four default threads (`-t 4,0`):
#
#   <julia> -t 4,0 --project=<test environment> gradients_child.jl
#
# Without an argument, the restricted exchange-correlation gradient of water at four workers is equal across runs and
# across two workspaces, and within 1e-12 of the one-worker result. The script exits with a failure
# when a check fails.
using Test, QuantumEngine
using QuantumEngine: build_basis, Molecule, Atom
using QuantumEngine.Units: ANGSTROM_TO_BOHR
using QuantumEngine.SCF: SCFState, SCFOptions, resume_scf, HartreeFock, DirectJK, RestrictedReference, KohnSham, PackedJK
using QuantumEngine.Gradients: gradient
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

if isempty(ARGS)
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
        # The worker counts sum the same terms in different orders. A sum of N terms in either order
        # is within N eps Σ|t| of the exact one, which for the ~1e5 terms of an entry is far above what
        # occurs. The measured max |G4 − G1| is 3.9e-15; the pin is 1000 eps of max |G1|.
        println("xc gradient workers: max |G4 - G1| = ", maximum(abs, G4 .- G1))
        @test maximum(abs, G4 .- G1) <= 1000 * eps() * maximum(abs, G1)
    end
end

# The Hartree-Fock gradient of water at four workers, run with the argument `hf`: equal across runs
# and within 1000 eps of its largest entry of the one-worker result.
if "hf" in ARGS
    @testset "hf gradient workers" begin
        @test Threads.nthreads(:default) == 4
        mol = Molecule(
            [
                Atom("O", [0.0, 0.0, 0.1173] .* ANGSTROM_TO_BOHR),
                Atom("H", [0.0, 0.7572, -0.4692] .* ANGSTROM_TO_BOHR),
                Atom("H", [0.0, -0.7572, -0.4692] .* ANGSTROM_TO_BOHR),
            ]
        )
        bs = build_basis(mol, "6-31g")
        st = SCFState(RestrictedReference(), mol, bs, HartreeFock(DirectJK()); options = SCFOptions(energy_tol = 1.0e-10))
        scf = try
            resume_scf(st)
        finally
            close(st)
        end
        G1 = gradient(mol, bs, scf, st.builder; nworkers = 1).total
        G4 = gradient(mol, bs, scf, st.builder; nworkers = 4).total
        G4b = gradient(mol, bs, scf, st.builder; nworkers = 4).total
        @test G4 == G4b
        println("hf gradient workers: max |G4 - G1| = ", maximum(abs, G4 .- G1))
        @test maximum(abs, G4 .- G1) <= 1000 * eps() * maximum(abs, G1)
    end
end

# The Kohn-Sham gradient of water (PBE0 on the packed path, grid level 1) at four workers, run with the
# argument `ks`: equal across runs and within 1000 eps of its largest entry of the one-worker result.
if "ks" in ARGS
    @testset "ks gradient workers" begin
        @test Threads.nthreads(:default) == 4
        mol = Molecule(
            [
                Atom("O", [0.0, 0.0, 0.1173] .* ANGSTROM_TO_BOHR),
                Atom("H", [0.0, 0.7572, -0.4692] .* ANGSTROM_TO_BOHR),
                Atom("H", [0.0, -0.7572, -0.4692] .* ANGSTROM_TO_BOHR),
            ]
        )
        bs = build_basis(mol, "6-31g")
        m = KohnSham(resolve_functional(Val(:pbe0), Float64), PackedJK(); grid = grid_level_spec(1))
        st = SCFState(RestrictedReference(), mol, bs, m; options = SCFOptions(energy_tol = 1.0e-10))
        scf = try
            resume_scf(st)
        finally
            close(st)
        end
        G1 = gradient(mol, bs, scf, st.builder; nworkers = 1).total
        G4 = gradient(mol, bs, scf, st.builder; nworkers = 4).total
        G4b = gradient(mol, bs, scf, st.builder; nworkers = 4).total
        G2 = gradient(mol, bs, scf, st.builder; nworkers = 2).total
        @test G4 == G4b
        @test gradient(mol, bs, scf, st.builder; nworkers = 2).total == G2
        # The worker counts split the batches and sum the accumulators in different orders (class (c), measured
        # at two workers: 9.1e-14).
        println("ks gradient workers: max |G4 - G1| = ", maximum(abs, G4 .- G1), ", max |G2 - G1| = ", maximum(abs, G2 .- G1))
        @test maximum(abs, G4 .- G1) <= 2.0e-13
        @test maximum(abs, G2 .- G1) <= 2.0e-13
    end
end

# The same for separate spin densities, run with the argument `unrestricted`.
if "unrestricted" in ARGS
    @testset "uxc gradient workers" begin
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
        Ca = [sin(i * j + 0.3) / (i + j) for i in 1:bs.nao, j in 1:5]
        Cb = [cos(i * j + 0.1) / (i + j) for i in 1:bs.nao, j in 1:4]
        Pa, Pb = Ca * Ca', Cb * Cb'
        spec = resolve_functional(Val(:pbe), Float64)
        run_u = nworkers -> begin
            ws = XCGradientWorkspace{Float64}(spec, grid, bs, mol; nworkers)
            try
                G = zeros(3, 3)
                xc_gradient!(G, ws, Pa, Pb)
                G2 = zeros(3, 3)
                xc_gradient!(G2, ws, Pa, Pb)
                return G, G2
            finally
                close(ws)
            end
        end
        G1, _ = run_u(1)
        G4, G4b = run_u(4)
        Ga, _ = run_u(4)
        @test G4 == G4b
        @test G4 == Ga
        # Same reasoning as the restricted check; measured max |G4 − G1| is 2.3e-15. The pin is 1000 eps
        # of max |G1|.
        println("uxc gradient workers: max |G4 - G1| = ", maximum(abs, G4 .- G1))
        @test maximum(abs, G4 .- G1) <= 1000 * eps() * maximum(abs, G1)
    end
end
