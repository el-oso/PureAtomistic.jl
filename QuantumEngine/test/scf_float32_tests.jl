# The self-consistent field in Float32: restricted and unrestricted runs at the automatic tolerances
# against Float64 within the Float32 accuracy bound and the measured difference, a threshold below
# the Float32 floor, and density fitting in Float32.

# The terms of the Float32 accuracy bound, each from a converged Float64 run's density matrices
# `Ps` (one total density, or the α and β densities) and integrals.
@testmodule F32SCF begin
    using QuantumEngine
    using QuantumEngine.SCF: SCFState, resume_scf, HartreeFock
    using QuantumEngine.Integrals: kinetic, nuclear_attraction, MDEngine, IntegralThresholds
    using QuantumEngine.Basis: ao_range

    export converged, total_of, one_electron_bound, two_electron_bound, arithmetic_bound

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

    "The total density of the density matrices `Ps`."
    total_of(Ps) = length(Ps) == 1 ? Ps[1] : Ps[1] + Ps[2]

    """
        one_electron_bound(bs, mol, Ps) -> Float64

    `8 eps(Float32) K² (max|T| + max|V|) Σ_σ Σ_ij |P_σ,ij|`: step 03's per-entry bound of a
    one-electron matrix X, `8 eps · K² · max|X|` (`test/one_electron_tests.jl`, "one-electron:
    Float32" and "one-electron: ghosts and point charges": K² primitive-pair terms of at most 8
    roundings each, K the longest contraction), on T and V separately since H = T + V can cancel,
    weighted by the density in `Σ_σ tr P_σ H`.
    """
    function one_electron_bound(bs, mol, Ps)
        K = maximum(length(s.exponents) for s in bs.shells)
        return 8 * eps(Float32) * K^2 * (maximum(abs, kinetic(bs)) + maximum(abs, nuclear_attraction(bs, mol))) *
            sum(sum(abs, P) for P in Ps)
    end

    """
        two_electron_bound(bs, Ps, bound_terms, eri_tensor) -> (e2, Jabs, Kabs)

    `e2`, the Float32 ERI errors in the energy: with `b_ijkl = 8 eps(Float32) · N · S_ijkl` step 03's
    per-element bound (`bound_terms` of `test/eri_tests.jl`, used by `check_8fold`: N primitive-quartet
    products, S_ijkl the sum of their magnitudes),
    `½ Σ |P_ij| |P_kl| b_ijkl` over the total density (Coulomb) plus `w Σ_σ Σ |P_σ,ij| |P_σ,kl| b_ikjl`
    (exchange; `w = ¼` for one total density, `½` per spin). Also `Jabs_ij = Σ_kl |(ij|kl)| |P_kl|` of
    the total density and `Kabs[σ]_ij = Σ_kl |(ik|jl)| |P_σ,kl|`, the magnitudes of the sums that
    form J and K (`eri_tensor` of `test/ri_tests.jl`).
    """
    function two_electron_bound(bs, Ps, bound_terms, eri_tensor)
        eng = MDEngine(bs)
        sh = bs.shells
        n = bs.nao
        B = zeros(n, n, n, n)
        for a in eachindex(sh), b in eachindex(sh), c in eachindex(sh), d in eachindex(sh)
            N, S = bound_terms(eng, a, b, c, d)
            B[ao_range(sh[a]), ao_range(sh[b]), ao_range(sh[c]), ao_range(sh[d])] = 8 * eps(Float32) * N .* S
        end
        G, _ = eri_tensor(eng)
        w = length(Ps) == 1 ? 1 / 4 : 1 / 2
        Pt = abs.(total_of(Ps))
        e2 = 0.0
        Jabs = zeros(n, n)
        for l in 1:n, k in 1:n, j in 1:n, i in 1:n
            e2 += Pt[i, j] * Pt[k, l] * B[i, j, k, l] / 2
            Jabs[i, j] += abs(G[i, j, k, l]) * Pt[k, l]
        end
        Kabs = map(Ps) do P
            Pa = abs.(P)
            K = zeros(n, n)
            for l in 1:n, k in 1:n, j in 1:n, i in 1:n
                e2 += w * Pa[i, j] * Pa[k, l] * B[i, k, j, l]
                K[i, j] += abs(G[i, k, j, l]) * Pa[k, l]
            end
            K
        end
        return e2, Jabs, Kabs
    end

    """
        arithmetic_bound(Ps, H, Vnn, Jabs, Kabs; screened = true) -> Float64

    The Float32 rounding of the run's own sums: `n² eps(Float32) Σ_σ Σ_ij |P_σ,ij| (2|H_ij| + 2 Jabs_ij +
    2 Kabs[σ]_ij) + 2 eps(Float32) |V_nn|` (the energy's traces and the J and K contractions, each a sum of
    at most n² terms, `γ_{n²} ≤ n² eps`; V_nn converted once and added last). With `screened`, the
    quartets the J/K screen skips in either run add `2 n⁴ max|P| (density + (schwarz + primitive) max|P|)`
    with the thresholds of `IntegralThresholds{Float32}()`: a skipped element has
    `|(ij|kl)| |P_kl| < density`, `|(ij|kl)| < schwarz` or `|(ij|kl)| < primitive`.
    """
    function arithmetic_bound(Ps, H, Vnn, Jabs, Kabs; screened = true)
        n = size(H, 1)
        ϵ = eps(Float32)
        a = n^2 * ϵ * sum(sum(abs.(P) .* (2 .* abs.(H) .+ 2 .* Jabs .+ 2 .* K)) for (P, K) in zip(Ps, Kabs)) + 2 * ϵ * abs(Vnn)
        screened || return a
        th = IntegralThresholds{Float32}()
        m = maximum(maximum(abs, P) for P in (Ps..., total_of(Ps)))
        return a + 2 * n^4 * m * (Float64(th.density) + (Float64(th.schwarz) + Float64(th.primitive)) * m)
    end
end

# Two bounds on |E32 − E64|, the Float32 run at the automatic tolerances against the Float64 run at
# energy_tol 1e-10.
#
# Class (b), the Float32 accuracy bound of the SCF:
#   |E32 − E64| ≤ e1 + e2 + a + FLOOR_MULTIPLE · energy_floor(Float32, E_1).
# E = Σ_σ tr P_σ H + ½ Σ_σ tr P_σ G_σ + V_nn is stationary in P, so to first order the Float32 energy
# moves only by the errors of what it is assembled from, at the converged density:
# - e1 (`one_electron_bound`): the one-electron integrals, through Σ_σ tr P_σ δH;
# - e2 (`two_electron_bound`): the ERIs, through the Coulomb and exchange terms;
# - a (`arithmetic_bound`): the run's own Float32 sums (the energy's traces and the J and K
#   contractions), the conversion of V_nn and the quartets the screen skips;
# - FLOOR_MULTIPLE · energy_floor: the Float32 run's energy threshold, its distance from the fixed
#   point.
# Each error is bounded by the magnitudes of the parts that carry it (step 03's per-element S_ijkl,
# and |(ij|kl)| |P_kl| per term of a contraction), not by |H + F| per entry: cancellation inside
# J − K/2 and inside a contraction can make |H + F| smaller than the errors it would have to bound.
# Measured |E32 − E64| (Ha), bound, and iterations (Float32 / Float64): water/STO-3G 4.8e-6 ≤ 0.185
# (10 / 16); water/6-31G 7.2e-5 ≤ 0.205 (9 / 18); O2 triplet UHF/6-31G 4.0e-5 ≤ 0.464 (9 / 30).
#
# Class (c): 20 × the measured |E32 − E64|, the same to the last digit in four runs (1 and 4
# threads, with and without coverage): 4.791234715639803e-6, 7.24881857507853e-5 and
# 3.957261043296967e-5. The class (b) bound is 3e3 to 4e4 times the measured difference, so this
# is the assertion that a Float32 accuracy regression fails.
@testitem "float32: rhf and uhf" setup = [Fixtures, F32SCF, ERIBound, RIRef] begin
    using QuantumEngine.SCF: SCFOptions, RestrictedReference, UnrestrictedReference, DirectJK, SCFResult,
        FLOOR_MULTIPLE, energy_floor
    cases = (
        ("water sto-3g", RestrictedReference(), Fixtures.water(), "sto-3g", 4.791234715639803e-6),
        ("water 6-31g", RestrictedReference(), Fixtures.water(), "6-31g", 7.24881857507853e-5),
        ("o2 6-31g", UnrestrictedReference(), Fixtures.o2_triplet(), "6-31g", 3.957261043296967e-5),
    )
    for (name, ref, mol, basis, measured) in cases
        bs64 = build_basis(mol, basis)
        r64, st64 = converged(ref, mol, bs64, DirectJK(), SCFOptions(energy_tol = 1.0e-10))
        r32, st32 = converged(ref, mol, build_basis(mol, basis, Float32), DirectJK(), SCFOptions{Float32}())
        @test r32 isa SCFResult{typeof(ref), length(r64.density), Float32}
        @test st32.energy_tol == Float32(FLOOR_MULTIPLE) * energy_floor(Float32, r32.history[1].energy)
        Ps = r64.density
        e1 = one_electron_bound(bs64, mol, Ps)
        e2, Jabs, Kabs = two_electron_bound(bs64, Ps, bound_terms, eri_tensor)
        a = arithmetic_bound(Ps, st64.H, st64.Vnn, Jabs, Kabs)
        d = abs(Float64(r32.energy) - r64.energy)
        b = e1 + e2 + a + Float64(st32.energy_tol)
        println("float32: $(name), $(r32.iterations) iterations (Float64 $(r64.iterations)), |E32 − E64| = $(d), bound $(b)")
        @test d <= b
        @test d <= 20 * measured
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
# system of step 03's "ri: Float32" (test/ri_tests.jl), unrestricted with no β electron, against the
# same RI-J+RI-K run in Float64 at energy_tol 1e-10.
# Class (b): the bound of "float32: rhf and uhf" with the ERI term replaced by step 03's per-entry
# bounds of the fit, `bound_J` and `bound_K` (test/ri_tests.jl), `8 eps(Float32) · naux · cond_kept ·
# Σ|terms|`, which cover the three-center integrals, the metric and the contractions of the
# Float32 context; cond_kept is the larger under the two cutoffs of its metric (both 1.35e3,
# naux = 7). E = tr P H + ½ tr P J − ½ tr P K_α, so the fit adds ½ Σ |P| (b_J + b_K). The
# arithmetic term counts the energy's traces with Σ|terms| of J and K (and their contractions once
# more, which the fit's bounds already hold); no quartet is screened. Measured |E32 − E64| =
# 1.4090737493477334e-7 Ha (four runs, as in "float32: rhf and uhf"), bound 1.43 Ha; 2 iterations in
# both. The bound exceeds |E| = 0.498 Ha: the fit's Σ|terms| is 159 against tr P J = 0.63, since V⁺
# has entries of both signs, and ε = 8.98e-3, so e2 = 1.43. It bounds the difference but cannot
# detect an error.
# Class (c): 20 × that measured difference, the assertion that detects one.
@testitem "float32: ri" setup = [Fixtures, F32SCF, RIRef] begin
    using QuantumEngine.SCF: SCFState, SCFOptions, RestrictedReference, UnrestrictedReference, HartreeFock, RIJK
    using QuantumEngine.Integrals: RI_J_METRIC_CUTOFF, RI_INVSQRT_CUTOFF
    h = Molecule([Atom("H", [0.0, 0.0, 0.0])]; multiplicity = 2)
    bs64 = build_basis(h, "6-31g")
    aux64 = build_basis(h, "oracle-def2-svp-jkfit"; paths = orc_paths())
    r64, st64 = converged(UnrestrictedReference(), h, bs64, RIJK(aux64), SCFOptions(energy_tol = 1.0e-10))
    aux32 = build_basis(h, "oracle-def2-svp-jkfit", Float32; paths = orc_paths())
    r32, st32 = converged(UnrestrictedReference(), h, build_basis(h, "6-31g", Float32), RIJK(aux32), SCFOptions{Float32}())
    @test (st32.n_alpha, st32.n_beta) == (1, 0)
    @test r64.occupations[1][1] == 1
    ctx32, ctx64 = st32.builder.ctx, st64.builder.ctx
    c = max(cond_kept(ctx32, RI_J_METRIC_CUTOFF), cond_kept(ctx32, RI_INVSQRT_CUTOFF))
    naux = aux32.nao
    P = r64.density[1]
    G3 = three_center_tensor(ctx64)
    bJ = bound_J(G3, vplus(ctx64), P, Float32, c)
    _, Ka = explicit_K(G3, ctx64.Vinvhalf, r64.mo_coefficients[1][:, 1:1])
    bK = bound_K(Ka, naux, Float32, c)
    e1 = one_electron_bound(bs64, h, (P,))
    e2 = sum(abs.(P) .* (bJ .+ bK)) / 2
    a = arithmetic_bound((P,), st64.H, st64.Vnn, bJ ./ (8 * eps(Float32) * naux * c), (Ka,); screened = false)
    d = abs(Float64(r32.energy) - r64.energy)
    b = e1 + e2 + a + Float64(st32.energy_tol)
    println("float32: ri H atom, $(r32.iterations) iterations (Float64 $(r64.iterations)), |E32 − E64| = $(d), bound $(b)")
    @test d <= b
    @test d <= 20 * 1.4090737493477334e-7
    # Water with def2-universal-jkfit: the Float32 context has no error bound, so the state throws.
    w = Fixtures.water()
    aux = build_basis(w, "def2-universal-jkfit", Float32)
    mk() = SCFState(RestrictedReference(), w, build_basis(w, "6-31g", Float32), HartreeFock(RIJK(aux)); options = SCFOptions{Float32}())
    @test_throws "integrals: the metric of the auxiliary basis def2-universal-jkfit has cond_kept = " mk()
    @test_throws "density fitting in Float32 has no error bound for it; a Float64 RIContext works" mk()
end
