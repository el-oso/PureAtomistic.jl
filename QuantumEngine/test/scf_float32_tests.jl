# The self-consistent field in Float32: restricted and unrestricted runs at the automatic tolerances
# against Float64 within the Float32 accuracy bound, a threshold below the Float32 floor, and density
# fitting in Float32.

@testmodule F32SCF begin
    using QuantumEngine
    using QuantumEngine.SCF: SCFState, resume_scf, SCFOptions, HartreeFock

    export converged, absolute_energy, primitive_bound

    """
        converged(ref, mol, bs, path, options) -> (r, st)

    The run of `HartreeFock(path)` on `mol` in `bs` and its closed state.
    """
    function converged(ref, mol, bs, path, options)
        st = SCFState(ref, mol, bs, HartreeFock(path); options)
        r = try
            resume_scf(st)
        finally
            close(st)
        end
        return r, st
    end

    """
        absolute_energy(r, st) -> Float64

    `S_abs = ½ Σ_σ Σ_ij |P_σ,ij| |H_ij + F_σ,ij| + |V_nn|` of a converged run: the sum of the
    magnitudes of the terms of `E = ½ Σ_σ tr P_σ (H + F_σ) + V_nn`.
    """
    absolute_energy(r, st) =
        sum(sum(abs.(P) .* abs.(st.H .+ F)) for (P, F) in zip(r.density, r.fock)) / 2 + abs(st.Vnn)

    """
        primitive_bound(bs) -> Float64

    `8 eps(Float32) K⁴`, with `K` the longest contraction of `bs`: step 03's per-entry rounding
    bound `8 eps · N` relative to the sum of the magnitudes of an integral's `N` primitive terms
    (`test/one_electron_tests.jl`, "one-electron: Float32", `N = K²`; `test/eri_tests.jl`,
    `check_8fold`), at its largest `N`, the `K⁴` primitive quartets of a two-electron integral.
    """
    function primitive_bound(bs)
        K = maximum(length(s.exponents) for s in bs.shells)
        return 8 * eps(Float32) * K^4
    end
end

# Class (b), the Float32 accuracy bound of the SCF:
#   |E32 − E64| ≤ ε S_abs + FLOOR_MULTIPLE · energy_floor(Float32, E_1).
# - ε S_abs: the Float32 integral errors propagated to E at first order. E is stationary in P, so
#   to first order only the integral errors move it, δE = Σ_σ tr P_σ δH + ½ Σ_σ tr P_σ δG_σ, and a
#   per-entry relative error ε on H and G (and one rounding of V_nn, below ε |V_nn|) moves E by at
#   most ε S_abs (`absolute_energy`, from the Float64 run). ε = 8 eps(Float32) K⁴
#   (`primitive_bound`): one-electron entries have K² primitive terms, two-electron ones K⁴.
# - FLOOR_MULTIPLE · energy_floor: the Float32 run's energy threshold (auto tolerances), its
#   distance from the fixed point.
# The Float64 arm runs at energy_tol 1e-10. Measured |E32 − E64| (Ha), bound and iterations
# (Float32 / Float64): water/STO-3G 4.8e-6 ≤ 9.0e-3 (10 / 16); water/6-31G 7.2e-5 ≤ 0.133 (9 / 18);
# O2 triplet UHF/6-31G 4.0e-5 ≤ 0.300 (9 / 30).
@testitem "float32: rhf and uhf" setup = [Fixtures, F32SCF] begin
    using QuantumEngine.SCF: SCFOptions, RestrictedReference, UnrestrictedReference, DirectJK, SCFResult,
        FLOOR_MULTIPLE, energy_floor
    cases = (
        ("water sto-3g", RestrictedReference(), Fixtures.water(), "sto-3g"),
        ("water 6-31g", RestrictedReference(), Fixtures.water(), "6-31g"),
        ("o2 6-31g", UnrestrictedReference(), Fixtures.o2_triplet(), "6-31g"),
    )
    for (name, ref, mol, basis) in cases
        r64, st64 = converged(ref, mol, build_basis(mol, basis), DirectJK(), SCFOptions(energy_tol = 1.0e-10))
        bs32 = build_basis(mol, basis, Float32)
        r32, st32 = converged(ref, mol, bs32, DirectJK(), SCFOptions{Float32}())
        @test r32 isa SCFResult{typeof(ref), length(r64.density), Float32}
        @test st32.energy_tol == Float32(FLOOR_MULTIPLE) * energy_floor(Float32, r32.history[1].energy)
        d = abs(Float64(r32.energy) - r64.energy)
        b = primitive_bound(bs32) * absolute_energy(r64, st64) + Float64(st32.energy_tol)
        println("float32: $(name), $(r32.iterations) iterations (Float64 $(r64.iterations)), |E32 − E64| = $(d), bound $(b)")
        @test d <= b
    end
end

# The floor check after the first iteration: water/6-31G in Float32 has |E_1| ≈ 74, so its energy
# floor 8 eps(Float32) |E_1| ≈ 7.1e-5 is above 1e-8. The message prints the Float32 values converted
# to Float64.
@testitem "float32: below floor" setup = [Fixtures] begin
    using QuantumEngine.SCF: run_scf, SCFOptions, RestrictedReference, HartreeFock, DirectJK
    mol = Fixtures.water()
    bs = build_basis(mol, "6-31g", Float32)
    o = SCFOptions{Float32}(energy_tol = 1.0f-8, commutator_tol = 1.0f-3, density_tol = 1.0f-3)
    run() = run_scf(RestrictedReference(), mol, bs, HartreeFock(DirectJK()); options = o)
    @test_throws ArgumentError run()
    @test_throws "scf: energy_tol = $(Float64(1.0f-8)) is below the resolvable floor " run()
    @test_throws "of Float32 for this system (8 eps |E|, |E| = 74." run()
end

# Density fitting in Float32 on the H atom with 6-31G and the placeholder of def2-SVP-JKFIT, the
# system of step 03's "ri: Float32" (test/ri_tests.jl), unrestricted with no β electron. The bound is
# that of "float32: rhf and uhf" with ε the larger of `primitive_bound` and step 03's per-entry
# bound of the fit, 8 eps(Float32) · naux · cond_kept (`bound_J`, test/ri_tests.jl), with cond_kept
# the larger under the two cutoffs of the Float32 context's metric (both 1.35e3, naux = 7, so
# ε = 8.98e-3). The Float64 arm is the same RI-J+RI-K run at energy_tol 1e-10. Measured:
# |E32 − E64| = 1.4e-7 Ha, bound 4.5e-3; 2 iterations in both.
@testitem "float32: ri" setup = [Fixtures, F32SCF, RIRef] begin
    using QuantumEngine.SCF: SCFState, SCFOptions, RestrictedReference, UnrestrictedReference, HartreeFock, RIJK
    using QuantumEngine.Integrals: RI_J_METRIC_CUTOFF, RI_INVSQRT_CUTOFF
    h = Molecule([Atom("H", [0.0, 0.0, 0.0])]; multiplicity = 2)
    aux64 = build_basis(h, "oracle-def2-svp-jkfit"; paths = orc_paths())
    r64, st64 = converged(UnrestrictedReference(), h, build_basis(h, "6-31g"), RIJK(aux64), SCFOptions(energy_tol = 1.0e-10))
    bs32 = build_basis(h, "6-31g", Float32)
    aux32 = build_basis(h, "oracle-def2-svp-jkfit", Float32; paths = orc_paths())
    r32, st32 = converged(UnrestrictedReference(), h, bs32, RIJK(aux32), SCFOptions{Float32}())
    @test (st32.n_alpha, st32.n_beta) == (1, 0)
    ctx = st32.builder.ctx
    c = max(cond_kept(ctx, RI_J_METRIC_CUTOFF), cond_kept(ctx, RI_INVSQRT_CUTOFF))
    ε = max(primitive_bound(bs32), 8 * eps(Float32) * aux32.nao * c)
    d = abs(Float64(r32.energy) - r64.energy)
    b = ε * absolute_energy(r64, st64) + Float64(st32.energy_tol)
    println("float32: ri H atom, $(r32.iterations) iterations (Float64 $(r64.iterations)), |E32 − E64| = $(d), bound $(b)")
    @test d <= b
    # Water with def2-universal-jkfit: the Float32 context has no error bound, so the state throws.
    w = Fixtures.water()
    aux = build_basis(w, "def2-universal-jkfit", Float32)
    mk() = SCFState(RestrictedReference(), w, build_basis(w, "6-31g", Float32), HartreeFock(RIJK(aux)); options = SCFOptions{Float32}())
    @test_throws "integrals: the metric of the auxiliary basis def2-universal-jkfit has cond_kept = " mk()
    @test_throws "density fitting in Float32 has no error bound for it; a Float64 RIContext works" mk()
end
