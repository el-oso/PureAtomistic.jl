# The Zn and Cu target class (def2-SVP, geometries of `bench/survey/inputs/*.inp`, except [CuF4]2−): [CuCl4]2−
# is the case Roothaan–DIIS does not converge, and converges with the Newton iteration from the
# superposition-of-atomic-densities start (the `:nightly` item below runs its default-run failure); the tests
# of that convergence use the smaller d9 case [CuF4]2−, whose unrestricted Roothaan–DIIS run fails the same way;
# [ZnCl4]2− converges to its closed-shell state with the
# defaults. All run on the in-core integral store (`PackedJK`: 0.59 s per iteration at 112 AOs
# against 3.1 s on `DirectJK`, on one thread). The [CuCl4]2− and [ZnCl4]2− values are those of the survey
# (`docs/src/scf.md`, "Survey of the Zn and Cu target class").

@testmodule Metal begin
    using QuantumEngine
    using QuantumEngine: Basis, Input, Integrals

    export survey_case, cuf4_case, shell_population

    # Idealized square-planar test geometry, Cu–F 1.93 Å; not an experimental structure.
    const CUF4_INP = """
        charge -2
        multiplicity 2
        basis def2-svp
        method uhf
        geometry angstrom
        Cu   0.00   0.00   0.00
        F    1.93   0.00   0.00
        F   -1.93   0.00   0.00
        F    0.00   1.93   0.00
        F    0.00  -1.93   0.00
        end
        """

    "The molecule, basis and input of the [CuF4]2− doublet test case (96 AOs)."
    function cuf4_case()
        inp = Input.parse_inp(CUF4_INP; source = "cuf4").input
        mol = Input.molecule(inp)
        return mol, Basis.build_basis(mol, inp.basis), inp
    end

    "The molecule, basis and input of the survey case `name`."
    function survey_case(name)
        path = joinpath(pkgdir(QuantumEngine), "bench", "survey", "inputs", name * ".inp")
        inp = Input.parse_inp(read(path, String); source = name * ".inp").input
        mol = Input.molecule(inp)
        return mol, Basis.build_basis(mol, inp.basis), inp
    end

    "The Mulliken population of the shells of angular momentum `l` on atom `a`, `Σ P_ij S_ij` over their AOs."
    function shell_population(P, S, bs, a, l)
        n = 0.0
        for sh in bs.shells
            (sh.atom == a && sh.l == l) || continue
            for i in Basis.ao_range(sh)
                n += sum(P[i, j] * S[i, j] for j in axes(P, 2))
            end
        end
        return n
    end
end

# [CuCl4]2− doublet, UHF. The default-guess run with the default options fails by spec 04b's criterion
# (200 iterations without convergence); it takes about 25 minutes under coverage and runs in the
# nightly CI job (`:nightly`, QUANTUMENGINE_NIGHTLY=1).
@testitem "metal: cu default run fails" tags = [:nightly] setup = [Metal] begin
    using QuantumEngine.SCF: run_scf, SCFOptions, UnrestrictedReference, HartreeFock, PackedJK
    mol, bs, _ = survey_case("cucl4")
    S = QuantumEngine.Integrals.overlap(bs)
    t = @elapsed @test_throws "not converged after 200 iterations" run_scf(
        UnrestrictedReference(), mol, bs, HartreeFock(PackedJK()); options = SCFOptions(; energy_tol = 1.0e-8, max_iterations = 200), S
    )
    println("metal: cu default run fails, $(round(t; digits = 1)) s")
end

# [CuF4]2− doublet, UHF (def2-SVP, 96 AOs; `cuf4_case`): the Cu d9 case, on the in-core integral store. The
# Roothaan–DIIS run from the default guess does not converge (200 iterations end at ‖[F,P]‖ = 2.6e-2); the
# Newton run: the start of `SADGuess` with Cu²⁺ (spin 1) and neutral
# fluorine, with `newton_below = 1e-2`, converges in 15 iterations to the lowest stable solution found,
# Cu d population 9.145. Tolerances: the energy by the convergence threshold
# `energy_tol`; ⟨S²⟩ − 3/4 = n_β − Σ|(C_αᵀ S C_β)_ij|² by 2 n_β `density_tol`, each of the n_β terms
# moving by at most twice the density change; the d population (12 Cartesian d AOs of Cu in
# def2-SVP, |S_ij| ≤ 1) by 12 n `density_tol`.
@testitem "metal: cu" setup = [Metal] begin
    using QuantumEngine.SCF: SCF, run_scf, stability, SCFOptions, UnrestrictedReference, HartreeFock, PackedJK, SADGuess,
        spin_contamination
    mol, bs, _ = cuf4_case()
    S = QuantumEngine.Integrals.overlap(bs)
    m = HartreeFock(PackedJK())
    U = UnrestrictedReference()
    base = (; energy_tol = 1.0e-8, max_iterations = 200)
    charges = [at.symbol == "Cu" ? 2 : 0 for at in mol.atoms]
    spins = [at.symbol == "Cu" ? 1 : 0 for at in mol.atoms]
    o = SCFOptions(; base..., newton_below = 1.0e-2)
    t = @elapsed r = run_scf(U, mol, bs, m; options = o, guess = SADGuess(; charges, spins), S)
    println("metal: cu: Newton run, $(r.iterations) iterations, $(round(t; digits = 1)) s")
    @test r.iterations < 200
    @test abs(r.energy - -2036.1424864783) <= o.energy_tol
    @test abs(spin_contamination(r, S) - 0.003045) <= 2 * r.n_beta * o.density_tol + 5.0e-7
    P = sum(r.density)
    metal = findfirst(at -> at.symbol == "Cu", mol.atoms)
    @test abs(shell_population(P, S, bs, metal, 2) - 9.1450) <= 12 * bs.nao * o.density_tol + 5.0e-5
    rep = stability(r, mol, bs, m)
    @test rep.stable
    @test rep.eigenvalues[1] > 0
    println("metal: cu: lowest Hessian eigenvalue $(rep.eigenvalues[1]), peak RSS $(Sys.maxrss() / 2^20) MiB")
end

# [ZnCl4]2− singlet, RHF, with the default guess and options: converges to the closed-shell state
# (Zn d population 10.05) of the survey.
@testitem "metal: zn" setup = [Metal] begin
    using QuantumEngine.SCF: run_scf, SCFOptions, RestrictedReference, HartreeFock, PackedJK
    mol, bs, _ = survey_case("zncl4")
    S = QuantumEngine.Integrals.overlap(bs)
    o = SCFOptions(energy_tol = 1.0e-8, max_iterations = 200)
    t = @elapsed r = run_scf(RestrictedReference(), mol, bs, HartreeFock(PackedJK()); options = o, S)
    println("metal: zn: $(r.iterations) iterations, $(round(t; digits = 1)) s")
    @test abs(r.energy - -3615.2057937466) <= o.energy_tol
    metal = findfirst(at -> at.symbol == "Zn", mol.atoms)
    @test abs(shell_population(sum(r.density), S, bs, metal, 2) - 10.051) <= 12 * bs.nao * o.density_tol + 5.0e-4
end
