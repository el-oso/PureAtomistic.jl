# The density-fitted Fock builders of `SCF`: RI-J and RI-J+RI-K against the oracle's captures,
# RI-J+RI-K and RI-K against exact exchange, the RI fitting error against the oracle's, the restricted
# factor of RI-K, the occupied-orbital buffers, the exchange scratch limit, an unrestricted RI-J+RI-K
# run, the errors and allocation.

@testmodule RISCF begin
    using QuantumEngine
    using QuantumEngine.SCF: SCFState, resume_scf, RestrictedReference, HartreeFock, SCFOptions

    export OPTIONS, aux_set, converged, energy_rounding

    "The options of the converged runs."
    const OPTIONS = SCFOptions(energy_tol = 1.0e-10)

    """
        aux_set(mol, name) -> BasisSet

    `"universal"`: def2-universal-jkfit; `"svp"`: the vendored placeholder of the oracle's
    def2-SVP-JKFIT.
    """
    function aux_set(mol, name::AbstractString)
        name == "universal" && return build_basis(mol, "def2-universal-jkfit")
        name == "svp" && return build_basis(mol, "oracle-def2-svp-jkfit"; paths = [joinpath(pkgdir(QuantumEngine), "test", "oracle", "basis")])
        error("aux_set: unknown set $name")
    end

    """
        converged(mol, path; ref = RestrictedReference(), options = OPTIONS, kw...) -> (r, st)

    The run of `HartreeFock(path)` on `mol` in 6-31G and its closed state, whose builder still holds
    the last iteration's input density and its J and K.
    """
    function converged(mol, path; ref = RestrictedReference(), options = OPTIONS, kw...)
        st = SCFState(ref, mol, build_basis(mol, "6-31g"), HartreeFock(path); options, kw...)
        r = try
            resume_scf(st)
        finally
            close(st)
        end
        return r, st
    end

    """
        energy_rounding(st) -> Float64

    The class (b) bound on the rounding of a restricted run's energy from its input density P, core
    Hamiltonian H and the builder's J and K: `n² eps Σ|P_ij| (2|H_ij| + |J_ij| + |K_ij|) + 2 eps |V_nn|`,
    the bound of "rhf: invariants" (the energy's sums over `n²` terms each, and V_nn added last).
    """
    function energy_rounding(st)
        b = st.builder
        P, H, J, K = b.P[1], st.H, b.J[1], b.K[1]
        n = size(P, 1)
        return n^2 * eps(Float64) * sum(abs.(P) .* (2 .* abs.(H) .+ abs.(J) .+ abs.(K))) + 2 * eps(Float64) * abs(st.Vnn)
    end
end

# Class (a): the HF parity tolerance, `tolerance(case, "total_energy")` (hf.energy, 1e-9 Ha), against
# the oracle's RI-J and RI-J+RI-K captures at scf_convergence 1e-10. Measured, run minus capture:
# def2-universal-jkfit RI-J −7.4e-13 Ha (18 iterations), oracle-def2-svp-jkfit RI-J −4.3e-14 Ha (19),
# def2-universal-jkfit RI-J+RI-K −6.3e-12 Ha (18).
@testitem "ri: oracle parity" setup = [Fixtures, RISCF, OracleHarness] begin
    using QuantumEngine.SCF: run_scf, RestrictedReference, HartreeFock, RIJ, RIJK
    mol = Fixtures.water()
    bs = build_basis(mol, "6-31g")
    for (case, path) in (
            ("water_rij_631g_universal_1e10", RIJ(aux_set(mol, "universal"))),
            ("water_rij_631g_svpjkfit_1e10", RIJ(aux_set(mol, "svp"))),
            # The oracle's exchange metric has only its absolute cutoff.
            ("water_rijk_631g_universal_1e10", RIJK(aux_set(mol, "universal"); relative_cutoff = 0.0)),
        )
        r = run_scf(RestrictedReference(), mol, bs, HartreeFock(path); options = OPTIONS)
        d = r.energy - OracleHarness.reference(case, "total_energy")
        println("ri: $(case), $(r.iterations) iterations, E − capture = $(d)")
        @test abs(d) <= OracleHarness.tolerance(case, "total_energy")
    end
end

# RI-J+RI-K against exact J and K (`DirectJK`), both at energy_tol = 1e-10.
# Measured E_RIJK − E_exact: def2-universal-jkfit +1.5586711e-5 Ha (18 iterations, exact 18), which is
# +1.5485474e-5 Ha without the relative cutoff of the exchange metric (`relative_cutoff = 0`) plus the
# cut's effect of +1.0e-7 Ha; oracle-def2-svp-jkfit +5.3453545e-3 Ha (19 iterations), whose
# metric loses no eigenvalue to the cutoff.
# - The RI fitting error bound of each set is 20 times its measured |E_RIJK − E_exact| (class (c)):
#   3.1e-4 and 0.107 Ha. The speed gate's `RIJK_EXCHANGE_BOUND` holds the same bounds.
# - E_RIJK − E_exact is pinned at its measured value (class (c)). The largest change of the
#   difference over runs that sum the same quantities in another order or stop later (the exact run
#   on `PackedJK`, the RI run on a direct context, both arms at energy_tol 1e-12) is 6.5e-13 Ha for
#   def2-universal-jkfit at the default relative cutoff (cond_kept = 4.4e9 under the V^{-1/2} cutoff)
#   and 2.4e-13 Ha for oracle-def2-svp-jkfit; the pin tolerance is 20 times 7e-13 Ha for the universal set.

@testitem "ri: rijk against exact exchange" setup = [Fixtures, RISCF] begin
    using QuantumEngine.SCF: RIJK, DirectJK
    mol = Fixtures.water()
    re, _ = converged(mol, DirectJK())
    for (name, measured, spread) in (("universal", 1.558671146e-5, 7.0e-13), ("svp", 5.345354529e-3, 2.4e-13))
        r, _ = converged(mol, RIJK(aux_set(mol, name)))
        d = r.energy - re.energy
        println("ri: rijk $(name), $(r.iterations) iterations (exact $(re.iterations)), E_RIJK − E_exact = $(d)")
        @test abs(d) <= 20 * abs(measured)
        @test abs(d - measured) <= 20 * spread
    end
end

# Q-RIFIT: the RI-J fitting error at convergence against the oracle's, within the sum of the two
# parity tolerances (2e-9 Ha). The oracle's is the difference of its captures
# water_rij_631g_universal_1e10 and water_rhf_631g, both runs at energy_tol = 1e-10. Measured: QE
# minus oracle +9.9e-14 Ha.
@testitem "ri: fitting error matches the oracle" setup = [Fixtures, RISCF, OracleHarness] begin
    using QuantumEngine.SCF: RIJ, DirectJK
    mol = Fixtures.water()
    re, _ = converged(mol, DirectJK())
    rj, _ = converged(mol, RIJ(aux_set(mol, "universal")))
    oracle = OracleHarness.reference("water_rij_631g_universal_1e10", "total_energy") -
        OracleHarness.reference("water_rhf_631g", "total_energy")
    d = (rj.energy - re.energy) - oracle
    println("ri: fitting error, QE $(rj.energy - re.energy), oracle $(oracle), difference $(d)")
    @test abs(d) <= 2.0e-9
end

# RI-K on exact J (R1), all runs at energy_tol = 1e-10 on water/6-31G with def2-universal-jkfit. With
# the Coulomb metric the fitted exchange satisfies K_RI ⪯ K and the fitted Coulomb J_RI ⪯ J, so at
# every density E_RIK ≥ E_exact and E_RIJ ≤ E_exact, and the minima keep the order. The 1e-9 Ha
# term is the spec's convergence allowance; the stopping rule does not bound a run's distance from
# its fixed point, so the allowance rests on measurement: rerun to energy_tol 1e-12, E_RIK − E_exact
# moves by 1.2e-12 Ha and E_RIJ − E_exact by 2.8e-14 Ha, and the measured differences lie 3.9e-5 and
# 2.3e-5 Ha on the asserted side of zero. The class (b) term is the
# `energy_rounding` bound of the two energies' sums (it does not bound the rounding inside the RI
# fits, whose a-priori bound, 8 eps · naux · cond_kept with cond_kept = 4.4e9 for this set, can exceed
# the energies). Measured: E_RIK − E_exact = +3.8723131e-5 Ha (18 iterations; +3.8621889e-5 without
# the relative cutoff of the exchange metric, the cut's effect being +1.0e-7 Ha), E_RIJ − E_exact =
# −2.3139008e-5 Ha. |E_RIK − E_exact| is pinned as class (c): over the reordered and later-stopping
# runs named at "ri: rijk against exact exchange" the difference changes by at most 1.2e-12 Ha (the
# RI run on a direct context and the later stop), and the tolerance is 20 times 1.3e-12 Ha.
@testitem "ri: rik" setup = [Fixtures, RISCF] begin
    using QuantumEngine.SCF: RIK, RIJ, DirectJK
    mol = Fixtures.water()
    aux = aux_set(mol, "universal")
    re, se = converged(mol, DirectJK())
    rk, sk = converged(mol, RIK(aux))
    rj, sj = converged(mol, RIJ(aux))
    dk, dj = rk.energy - re.energy, rj.energy - re.energy
    println("ri: rik, $(rk.iterations) iterations, E_RIK − E_exact = $(dk), E_RIJ − E_exact = $(dj)")
    @test dk >= -(1.0e-9 + energy_rounding(sk) + energy_rounding(se))
    @test dj <= 1.0e-9 + energy_rounding(sj) + energy_rounding(se)
    @test abs(abs(dk) - 3.872313135e-5) <= 20 * 1.3e-12
end

# One `fock!` with RI-J+RI-K and integer occupations against `H + J_RI − ½ (2 K_RI)` formed from the
# RI context's own calls: `K_RI` is `ri_exchange!` of the occupied orbitals (each column
# `C_i √(2/2) = C_i` exactly), the exchange of half the density, so the Fock matrix takes twice it.
# The products and their order are those of `fock!`, so the comparison is `==`.
@testitem "ri: restricted factor" setup = [Fixtures, RISCF, FockRef] begin
    using QuantumEngine.SCF: HartreeFock, RIJK, RestrictedReference, fock_builder, fock!
    using QuantumEngine.Integrals: RIContext, ri_coulomb!, ri_exchange!
    using LinearAlgebra: Symmetric, eigen
    mol = Fixtures.water()
    bs, mol, S, H = water_setup(mol)
    aux = aux_set(mol, "universal")
    n = bs.nao
    C = eigen(Symmetric(H), Symmetric(S)).vectors
    occ = [k <= 5 ? 2.0 : 0.0 for k in 1:n]
    P = 2 .* C[:, 1:5] * C[:, 1:5]'
    b = fock_builder(HartreeFock(RIJK(aux)), RestrictedReference(), bs, mol, S, H; nworkers = 1, memory_limit_bytes = 10^8)
    F = zeros(n, n)
    e = fock!((F,), b, (P,), (C,), (occ,))
    close(b)
    ctx = RIContext(bs, aux; memory_limit_bytes = 10^8, max_occupied = 5)
    J, K = zeros(n, n), zeros(n, n)
    ri_coulomb!(J, ctx, P)
    ri_exchange!(K, ctx, C[:, 1:5])
    @test F == lower_fock(H, J, 2 .* K, 0.5)
    @test e.coulomb == 0.5 * lower_trace(P, J)
    @test e.exchange == -0.25 * lower_trace(P, 2 .* K)
    @test maximum(abs, K) > 0.1
end

# The occupied-orbital buffer of an RI-K builder: `nalpha(mol)` columns by default, `nao` with
# `max_occupied = nao`; the zero-filled columns add exactly 0 to K.
@testitem "ri: max_occupied" setup = [Fixtures, RISCF, FockRef] begin
    using QuantumEngine.SCF: HartreeFock, RIJK, RIK, RIJ, RestrictedReference, UnrestrictedReference, fock_builder, fock!
    using LinearAlgebra: Symmetric, eigen
    bs, mol, S, H = water_setup(Fixtures.water())
    aux = aux_set(mol, "universal")
    n = bs.nao
    @test nalpha(mol) == 5
    C = eigen(Symmetric(H), Symmetric(S)).vectors
    occ = [k <= 5 ? 2.0 : 0.0 for k in 1:n]
    P = 2 .* C[:, 1:5] * C[:, 1:5]'
    kw = (nworkers = 1, memory_limit_bytes = 10^8)
    for path in (RIJK(aux), RIK(aux))
        b0 = fock_builder(HartreeFock(path), RestrictedReference(), bs, mol, S, H; kw...)
        b1 = fock_builder(HartreeFock(path), RestrictedReference(), bs, mol, S, H; max_occupied = n, kw...)
        @test size(b0.Cs[1]) == (n, 5) && size(b0.Cs[2]) == (n, 5)
        @test size(b1.Cs[1]) == (n, n)
        F0, F1 = zeros(n, n), zeros(n, n)
        e0 = fock!((F0,), b0, (P,), (C,), (occ,))
        e1 = fock!((F1,), b1, (P,), (C,), (occ,))
        @test b1.Cs[1][:, 1:5] == C[:, 1:5] && iszero(b1.Cs[1][:, 6:n])
        @test b1.K[1] == b0.K[1]
        @test F1 == F0 && e1 == e0
        close(b0)
        close(b1)
    end
    # More occupied orbitals than the builder holds: seven of occupations 2, 2, 2, 1.5, 1.5, 0.5 and 0.5, in batches of three, of two
    # with an odd one left, and at once. K is a sum over the orbitals; the bound counts its terms, 8 eps n max|K|.
    occ7 = [k <= 3 ? 2.0 : k <= 5 ? 1.5 : k <= 7 ? 0.5 : 0.0 for k in 1:n]
    P7 = C * (occ7 .* C')
    for (ref, N) in ((RestrictedReference(), 1), (UnrestrictedReference(), 2)), path in (RIJK(aux), RIK(aux))
        occs, Ps = ntuple(_ -> occ7 ./ N, N), ntuple(_ -> P7 ./ N, N)
        build(m) = begin
            b = fock_builder(HartreeFock(path), ref, bs, mol, S, H; max_occupied = m, kw...)
            F = ntuple(_ -> zeros(n, n), N)
            e = fock!(F, b, Ps, ntuple(_ -> C, N), occs)
            close(b)
            (; F, e, K = copy(b.K[N]))
        end
        whole = build(n)
        for m in (3, 2)
            r = build(m)
            bound = 8 * eps() * n * maximum(abs, whole.K)
            @test maximum(abs, r.K - whole.K) <= bound
            @test all(maximum(abs, a - b) <= 2 * bound for (a, b) in zip(r.F, whole.F))
            @test r.e.exchange ≈ whole.e.exchange rtol = 1.0e-13
        end
    end
    # RI-J reads no orbitals: its context and buffers hold none.
    bj = fock_builder(HartreeFock(RIJ(aux)), RestrictedReference(), bs, mol, S, H; kw...)
    @test size(bj.Cs[1], 2) == 0 && bj.ctx[1].max_occupied == 0
    close(bj)
end

# Smearing occupies orbitals beyond the electron count, so the state's RI-K builder holds every
# orbital.
@testitem "ri: max_occupied with smearing" setup = [Fixtures, RISCF] begin
    using QuantumEngine.SCF: SCFState, HartreeFock, KohnSham, RIJK, RestrictedReference, SCFOptions, scf_step!
    using QuantumEngine.DFT: resolve_functional
    mol = Fixtures.water()
    bs = build_basis(mol, "6-31g")
    options = SCFOptions(smearing = :fermi_dirac, smearing_width = 0.01)
    st = SCFState(RestrictedReference(), mol, bs, HartreeFock(RIJK(aux_set(mol, "universal"))); options)
    @test size(st.builder.Cs[1], 2) == bs.nao
    @test st.builder.ctx[1].max_occupied == bs.nao
    close(st)
    # A Fock build of Kohn–Sham takes the same orbitals, with and without exact exchange.
    for spec in (resolve_functional(Val(:pbe), Float64), resolve_functional(Val(:pbe0), Float64))
        ks = SCFState(RestrictedReference(), mol, bs, KohnSham(spec, RIJK(aux_set(mol, "universal"))); options)
        @test size(ks.builder.hf.Cs[1], 2) == bs.nao
        @test isfinite(scf_step!(ks).energy)
        close(ks)
    end
end

# The exchange scratch of an RI-K context, `(nao naux m + nao naux + nao m + nao²) · 8` bytes with
# `m = max_occupied`, plus `nao² · 8` in core: a limit below it throws before the context, so before
# any pool; RI-J needs none.
@testitem "ri: exchange scratch limit" setup = [Fixtures, RISCF, FockRef] begin
    using QuantumEngine.SCF: HartreeFock, RIJK, RIK, RIJ, RestrictedReference, fock_builder
    bs, mol, S, H = water_setup(Fixtures.water())
    aux = aux_set(mol, "universal")
    n, naux, m = bs.nao, aux.nao, 5
    scratch = (n * naux * m + n * naux + n * m + n^2) * 8
    # The packed three-center tensor (91 pairs) is above the scratch, so a limit just below the
    # scratch makes the context direct and adds no in-core term.
    @test (n * (n + 1) ÷ 2) * naux * 8 > scratch
    lim = scratch - 1
    for path in (RIJK(aux), RIK(aux))
        @test_throws "scf: RI exchange scratch needs $(scratch) bytes, above memory_limit_bytes = $(lim)" fock_builder(
            HartreeFock(path), RestrictedReference(), bs, mol, S, H; nworkers = 4, memory_limit_bytes = lim
        )
        @test QuantumEngine.Integrals._HELD_THREADS[] == 0
        # At a limit equal to the packed tensor the context is in core and adds the nao² buffer of its
        # unpacked three-center column; with `max_occupied = nao` the scratch is above that limit.
        big = (n * (n + 1) ÷ 2) * naux * 8
        incore = (n * naux * n + n * naux + n * n + n^2) * 8 + n^2 * 8
        @test incore > big
        @test_throws "scf: RI exchange scratch needs $(incore) bytes, above memory_limit_bytes = $(big)" fock_builder(
            HartreeFock(path), RestrictedReference(), bs, mol, S, H; nworkers = 1, memory_limit_bytes = big, max_occupied = n
        )
    end
    b = fock_builder(HartreeFock(RIJ(aux)), RestrictedReference(), bs, mol, S, H; nworkers = 1, memory_limit_bytes = lim)
    @test !b.ctx[1].in_core
    close(b)
end

# The workspace of RI-J and RI-K, refused for its buffers: on water/6-31G with four workers a direct
# context (a limit below the 91-pair packed tensor) takes 3 of them and the workspace 2, whose
# buffers (286360 bytes) do not fit, and the builder throws the workspace's message before the context,
# whose pool would keep a thread, is built. `_HELD_THREADS` reads the same before and after, so no pool waits for the garbage collector.
@testitem "ri: workspace refusal before the context" setup = [Fixtures, RISCF, FockRef] begin
    using QuantumEngine.SCF: HartreeFock, RIJ, RIK, RestrictedReference, fock_builder
    using QuantumEngine.Integrals: _HELD_THREADS
    bs, mol, S, H = water_setup(Fixtures.water())
    aux = aux_set(mol, "universal")
    n, naux = bs.nao, aux.nao
    scratch = (n * naux * 5 + n * naux + n * 5 + n^2) * 8
    packed = (n * (n + 1) ÷ 2) * naux * 8
    for (path, lim) in ((RIJ(aux), 0), (RIK(aux), (scratch + packed) ÷ 2))
        held = _HELD_THREADS[]
        @test_throws "integrals: JKWorkspace needs 286360 bytes for 2 workers, above memory_limit_bytes = $(lim)" fock_builder(
            HartreeFock(path), RestrictedReference(), bs, mol, S, H; nworkers = 4, memory_limit_bytes = lim
        )
        @test _HELD_THREADS[] == held
    end
end

# The pools of RI-J and RI-K under two default threads, in a child process
# (`test/threads/scf_ri_threads_child.jl`): on benzene/6-31G a direct context takes both workers and
# the workspace runs serially, and `close` releases the context's thread; with an outside pool keeping
# that thread the context refuses before it opens its pool; with an in-core context the builder opens
# the workspace's pool and `close` releases it.
@testitem "ri: pools under two threads" begin
    child = joinpath(pkgdir(QuantumEngine), "test", "threads", "scf_ri_threads_child.jl")
    cmd = `$(Base.julia_cmd()) --startup-file=no --project=$(Base.active_project()) $child`
    env = ("JULIA_NUM_THREADS" => "2,0", "JULIA_LOAD_PATH" => join(LOAD_PATH, Sys.iswindows() ? ";" : ":"))
    buf = IOBuffer()
    run(pipeline(ignorestatus(addenv(cmd, env...)); stdout = buf, stderr = buf))
    out = String(take!(buf))
    for s in ("ri threads: direct context split", "ri threads: in-core context")
        ok = occursin("DONE $s\n", out) && !occursin("FAIL $s:", out)
        ok || print(out)
        @test ok
    end
end

# O2 triplet RI-J+RI-K/6-31G, unrestricted, def2-universal-jkfit, energy_tol = 1e-8. The spin
# contamination is a non-negative sum in exact arithmetic; the class (b) lower bound is that of
# "uhf: o2 parity". Measured: 0.0334621631, pinned within 1e-6 (46 iterations).
@testitem "ri: uhf" setup = [Fixtures, RISCF] begin
    using QuantumEngine.SCF: run_scf, UnrestrictedReference, HartreeFock, RIJK, SCFOptions, spin_contamination
    using QuantumEngine.Integrals: overlap
    using LinearAlgebra: cond
    mol = Fixtures.o2_triplet()
    bs = build_basis(mol, "6-31g")
    r = run_scf(UnrestrictedReference(), mol, bs, HartreeFock(RIJK(aux_set(mol, "universal"))); options = SCFOptions(energy_tol = 1.0e-8))
    S = overlap(bs)
    c = spin_contamination(r, S)
    n, u, nb = bs.nao, eps(Float64), r.n_beta
    Ca, Cb = r.mo_coefficients[1][:, 1:r.n_alpha], r.mo_coefficients[2][:, 1:nb]
    O = Ca' * S * Cb
    R = 2n * u .* (abs.(Ca)' * abs.(S) * abs.(Cb))
    δ = 2n * u * cond(S)
    bound = nb * (2δ + δ^2) + sum(2 .* abs.(O) .* R .+ R .^ 2)
    println("ri: uhf o2, $(r.iterations) iterations, E = $(r.energy), ⟨S²⟩ − S(S+1) = $(c), class (b) bound $(bound)")
    @test c >= -bound
    @test abs(c - 0.0334621631) <= 1.0e-6
end

@testitem "ri: errors" setup = [Fixtures, RISCF, FockRef, Throws, RIRef, HostDevices] begin
    using QuantumEngine.Integrals: Integrals, park!, unpark!
    using QuantumEngine.SCF: HartreeFock, JKPath, FIT_JK, OnDevice, RIJK, RIK, RIJ, RestrictedReference, UnrestrictedReference, fock_builder, fock!
    using QuantumEngine: NumericalError
    using LinearAlgebra: Symmetric, eigen
    bs, mol, S, H = water_setup(Fixtures.water())
    aux = aux_set(mol, "universal")
    n = bs.nao
    kw = (nworkers = 1, memory_limit_bytes = 10^8)
    C = eigen(Symmetric(H), Symmetric(S)).vectors
    occ = [k <= 5 ? 2.0 : 0.0 for k in 1:n]
    P = 2 .* C[:, 1:5] * C[:, 1:5]'
    F = zeros(n, n)
    @test_throws "scf: the path RIJK needs an auxiliary basis set" fock_builder(HartreeFock(JKPath{Float64}(FIT_JK, typeof(aux)[], 0.0)), RestrictedReference(), bs, mol, S, H; kw...)
    for path in (RIJ(aux), RIJK(aux), RIK(aux))
        m = HartreeFock(path)
        @test_throws "scf: fock_builder needs nworkers ≥ 1, got 0" fock_builder(m, RestrictedReference(), bs, mol, S, H; nworkers = 0, memory_limit_bytes = 10^8)
        @test_throws "scf: fock_builder needs S and H of size 13 × 13" fock_builder(m, RestrictedReference(), bs, mol, S[1:12, :], H; kw...)
        b = fock_builder(m, RestrictedReference(), bs, mol, S, H; kw...)
        bad_shared = [k for (k, M) in enumerate((b.H, b.P[2], b.J[1], b.K[2], b.F[1], b.Ptot, b.Cs[1])) if size(M) == (n, n) && !Throws.raises("scf: fock! needs F that shares no memory with the builder or with the other F", () -> fock!((M,), b, (P,), (C,), (occ,)))]
        @test isempty(bad_shared)
        @test_throws "scf: fock! needs F and P of size 13 × 13" fock!((F[:, 1:12],), b, (P,), (C,), (occ,))
        close(b)
    end
    # With a backend the fitted matrices come from its device, whose claims and thread the builder ends with its own.
    held = Integrals._HELD_THREADS[]
    for path in (RIJ(aux), RIJK(aux), RIK(aux))
        m = HartreeFock(path)
        b, d = fock_builder(m, RestrictedReference(), bs, mol, S, H; kw...), fock_builder(OnDevice(m, HostBackend()), RestrictedReference(), bs, mol, S, H; kw...)
        G = zeros(n, n)
        fock!((F,), b, (P,), (C,), (occ,))
        fock!((G,), d, (P,), (C,), (occ,))
        @test isapprox(F, G; rtol = 1.0e-13)
        @test only(d.device).channel.phase[] > 0
        park!(d)
        @test_throws "integrals: this DeviceTask is parked" fock!((G,), d, (P,), (C,), (occ,))
        unpark!(d)
        fock!((G,), d, (P,), (C,), (occ,))
        @test isapprox(F, G; rtol = 1.0e-13)
        close(b)
        close(d)
        @test_throws "no room on the device" fock_builder(m, RestrictedReference(), bs, mol, S, H; backend = HostBackend(), device_memory_limit_bytes = 1, nworkers = 2, memory_limit_bytes = 10^8)
        @test Integrals._HELD_THREADS[] == held
    end
    for path in (RIJK(aux), RIK(aux))
        m = HartreeFock(path)
        @test_throws "scf: fock_builder needs max_occupied ≥ 0, got -1" fock_builder(m, RestrictedReference(), bs, mol, S, H; max_occupied = -1, kw...)
        b = fock_builder(m, RestrictedReference(), bs, mol, S, H; kw...)
        # The orbitals and occupations: matching sizes, room for occupied ones, finite, and
        # no memory shared with the builder.
        @test_throws "scf: fock! needs orbitals with 13 rows and one column per occupation, got 13 × 12 and 13" fock!((F,), b, (P,), (C[:, 1:12],), (occ,))
        b0 = fock_builder(m, RestrictedReference(), bs, mol, S, H; max_occupied = 0, kw...)
        @test_throws "scf: fock! has 5 occupied orbitals, but the builder was made with max_occupied = 0" fock!((F,), b0, (P,), (C,), (occ,))
        close(b0)
        Cn = copy(C)
        Cn[2, 3] = NaN
        @test_throws NumericalError fock!((F,), b, (P,), (Cn,), (occ,))
        @test_throws "fock! needs finite orbitals and occupations" fock!((F,), b, (P,), (C,), ([k == 1 ? NaN : 0.0 for k in 1:n],))
        @test_throws "scf: fock! needs orbitals that share no memory with the builder" fock!((F,), b, (P,), (b.F[2],), (occ,))
        # Occupations lie in [0, g]: g = 2 for one density, 1 for two.
        @test_throws "scf: fock! needs occupations in [0, 2], got 2.5" fock!((F,), b, (P,), (C,), ([k == 1 ? 2.5 : 0.0 for k in 1:n],))
        @test_throws "scf: fock! needs occupations in [0, 2], got -0.5" fock!((F,), b, (P,), (C,), ([k == 1 ? -0.5 : 0.0 for k in 1:n],))
        occ1 = [k <= 5 ? 1.0 : 0.0 for k in 1:n]
        @test_throws "scf: fock! needs occupations in [0, 1], got 2.0" fock!((F, zeros(n, n)), b, (P, P), (C, C), (occ1, occ))
        # The orbitals are checked before any J or K is formed: the builder's J and K keep their values.
        fill!(b.J[1], 7.0)
        fill!(b.K[1], 7.0)
        @test_throws NumericalError fock!((F,), b, (P,), (Cn,), (occ,))
        @test_throws ArgumentError fock!((F,), b, (P,), (C,), ([k == 1 ? 2.5 : 0.0 for k in 1:n],))
        @test all(==(7.0), b.J[1]) && all(==(7.0), b.K[1])
        close(b)
    end
end
