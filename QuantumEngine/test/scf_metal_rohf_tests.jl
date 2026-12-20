# [CuCl4]2− doublet (def2-SVP, `bench/survey/inputs/cucl4.inp`), restricted open-shell Hartree–Fock,
# on the in-core integral store. Roothaan–DIIS alone does not converge it from the default guess
# (200 iterations end at ‖[F,P]‖ = 5.5e-4, E = -3476.33416 Ha); the Newton iteration switched on at
# ‖[F,P]‖ < 1e-2 converges it to the stable state below. Tolerances as in "metal: cu" (scf_metal_tests.jl):
# the energy by `energy_tol`, the d population (12 Cartesian d AOs of Cu) by 12 n `density_tol`.
# The run and its stability analysis take about 15 minutes under coverage, so the item runs in the
# nightly CI job (`:nightly`).
@testitem "metal: cu rohf" tags = [:nightly] setup = [Metal] begin
    using QuantumEngine.SCF: run_scf, stability, SCFOptions, RestrictedOpenReference, HartreeFock, PackedJK
    mol, bs, _ = survey_case("cucl4")
    S = QuantumEngine.Integrals.overlap(bs)
    m = HartreeFock(PackedJK())
    o = SCFOptions(; energy_tol = 1.0e-8, max_iterations = 200, newton_below = 1.0e-2)
    t = @elapsed r = run_scf(RestrictedOpenReference(), mol, bs, m; options = o, S)
    println("metal: cu rohf: $(r.iterations) iterations, $(round(t; digits = 1)) s")
    @test r.iterations < 200
    @test r.history[end].commutator < o.commutator_tol
    # Above the unrestricted energy of "metal: cu": the restricted open-shell determinants are among
    # the unrestricted ones.
    @test r.energy >= -3476.337303774 - o.energy_tol
    @test abs(r.energy - -3476.334166300848) <= o.energy_tol
    metal = findfirst(at -> at.symbol == "Cu", mol.atoms)
    @test abs(shell_population(sum(r.density), S, bs, metal, 2) - 9.1898) <= 12 * bs.nao * o.density_tol + 5.0e-5
    rep = stability(r, mol, bs, m)
    println("metal: cu rohf: lowest Hessian eigenvalue $(rep.eigenvalues[1]), peak RSS $(Sys.maxrss() / 2^20) MiB")
    @test rep.stable
    @test rep.eigenvalues[1] > 0
end
