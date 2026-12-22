# The checks of the item "ks gradient: worker shares", a section of `merged_child.jl` on four default threads: the pools of one
# gradient workspace together hold one thread fewer than its workers, the larger two-electron part takes the share the
# exchange-correlation term leaves, and the results of one and four workers agree within the rounding of the sums.
using Test, QuantumEngine
using QuantumEngine: build_basis, Molecule, Atom
using QuantumEngine.DFT: grid_level_spec, resolve_functional
using QuantumEngine.Gradients: GradientWorkspace, GradientResult, gradient!
using QuantumEngine.SCF: SCFState, SCFOptions, resume_scf, RestrictedReference, KohnSham, PackedJK, RIJ, RIJK

@testset "gradient worker shares" begin
    @test Threads.nthreads(:default) == 4
    mol = Molecule([Atom("O", [0.0, 0.0, 0.2217]), Atom("H", [0.0, 1.4309, -0.8867]), Atom("H", [0.0, -1.4309, -0.8867])])
    bs, aux = build_basis(mol, "sto-3g"), build_basis(mol, "def2-universal-jkfit")
    # (functional, J/K path, whether the Hartree-Fock builder inside is taken, the workers of the exact and the three-center part)
    for (name, path, hf, shares) in (
            (:pbe0, PackedJK(), true, (4, 0)), (:pbe0, PackedJK(), false, (2, 0)),
            (:pbe0, RIJ(aux), false, (2, 1)), (:pbe, RIJ(aux), false, (1, 2)), (:pbe0, RIJK(aux), false, (0, 2)),
        )
        m = KohnSham(resolve_functional(Val(name), Float64), path; grid = grid_level_spec(1))
        st = SCFState(RestrictedReference(), mol, bs, m; options = SCFOptions(; energy_tol = 1.0e-10))
        scf = try
            resume_scf(st)
        finally
            close(st)
        end
        G = map((1, 4)) do nworkers
            ws = GradientWorkspace(mol, bs, hf ? st.builder.hf : st.builder; nworkers)
            nworkers == 4 && @test (isnothing(ws.two.exact) ? 0 : ws.two.exact.nworkers, isnothing(ws.two.ri) ? 0 : ws.two.ri.three.nworkers) == shares
            res = gradient!(GradientResult{Float64}(3), ws, scf)
            close(ws)
            res
        end
        @test all(isapprox.(G[1].components.two_electron, G[2].components.two_electron; rtol = 8 * eps()))
        @test maximum(abs, G[1].total - G[2].total) < 1.0e-11
    end
end
