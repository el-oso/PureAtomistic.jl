# The density-fitted Fock builders of `SCF`: RI-J against the oracle's captures, RI-J+RI-K and RI-K
# against exact exchange, the RI fitting error against the oracle's, the restricted factor of RI-K,
# the occupied-orbital buffers, the exchange scratch limit, an unrestricted RI-J+RI-K run, the
# errors and allocation.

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

# Class (a): the HF parity tolerance, 1e-9 Ha (spec 01), against the oracle's RI-J captures at
# scf_convergence 1e-10, with the oracle's Boys algorithm at its call sites: `oracle_boys_per_order!`
# for the one-electron integrals and the builder's context, whose engine computes the three-center,
# two-center and exact-exchange integrals (an RI builder does not read `boys_eri`). Measured:
# def2-universal-jkfit +1.4e-14 Ha (18 iterations), oracle-def2-svp-jkfit −8.8e-13 Ha (19
# iterations); the oracle-Boys run minus the default run −5.216e-8 and −6.685e-9 Ha.
@testitem "ri: rij oracle parity in oracle-Boys mode" setup = [Fixtures, RISCF, OracleBoys, OracleHarness] begin
    using QuantumEngine.SCF: run_scf, RestrictedReference, HartreeFock, RIJ
    using .OracleBoys: oracle_boys_per_order!, oracle_boys_eri!
    mol = Fixtures.water()
    bs = build_basis(mol, "6-31g")
    for (case, name) in (("water_rij_631g_universal_1e10", "universal"), ("water_rij_631g_svpjkfit_1e10", "svp"))
        m = HartreeFock(RIJ(aux_set(mol, name)))
        r = run_scf(RestrictedReference(), mol, bs, m; options = OPTIONS, boys = oracle_boys_per_order!, boys_eri = oracle_boys_eri!)
        r0 = run_scf(RestrictedReference(), mol, bs, m; options = OPTIONS)
        d = r.energy - OracleHarness.reference(case, "total_energy")
        println("ri: $(case) in oracle-Boys mode, $(r.iterations) iterations, E − capture = $(d), oracle Boys − default = $(r.energy - r0.energy)")
        @test abs(d) <= 1.0e-9
    end
end

# RI-J+RI-K against exact J and K (`DirectJK`), both at energy_tol = 1e-10. The oracle's RI-J+RI-K
# capture is a listed oracle defect (half the exchange), so the exact run is the reference.
# Measured E_RIJK − E_exact: def2-universal-jkfit +1.5485460e-5 Ha (18 iterations, exact 18),
# oracle-def2-svp-jkfit +5.3453545e-3 Ha (19 iterations).
# - The RI fitting error bound of each set is 20 times its measured |E_RIJK − E_exact| (class (c)):
#   3.1e-4 and 0.107 Ha. The speed gate's `RIJK_EXCHANGE_BOUND` holds the same bounds.
# - E_RIJK − E_exact is pinned at its measured value (class (c)). The largest change of the
#   difference over runs that sum the same quantities in another order or stop later (the exact run
#   on `PackedJK`, the RI run on a direct context, both arms at energy_tol 1e-12) is 1.76e-11 Ha for
#   def2-universal-jkfit (the 1e-12 runs; its metric has cond_kept = 4.63e11 under the V^{-1/2}
#   cutoff) and 2.4e-13 Ha for oracle-def2-svp-jkfit; the tolerance is 20 times that.
@testitem "ri: rijk against exact exchange" setup = [Fixtures, RISCF] begin
    using QuantumEngine.SCF: RIJK, DirectJK
    mol = Fixtures.water()
    re, _ = converged(mol, DirectJK())
    for (name, measured, spread) in (("universal", 1.548545951e-5, 1.76e-11), ("svp", 5.345354529e-3, 2.4e-13))
        r, _ = converged(mol, RIJK(aux_set(mol, name)))
        d = r.energy - re.energy
        println("ri: rijk $(name), $(r.iterations) iterations (exact $(re.iterations)), E_RIJK − E_exact = $(d)")
        @test abs(d) <= 20 * abs(measured)
        @test abs(d - measured) <= 20 * spread
    end
end

# Q-RIFIT: the RI-J fitting error at convergence against the oracle's, within the sum of the two
# parity tolerances (2e-9 Ha). The oracle's is the difference of its captures
# water_rij_631g_universal_1e10 and water_rhf_631g (−2.3185e-5 Ha, E1). Both captures carry the
# oracle's Boys defect, and it does not cancel in the difference: the oracle's three- and two-center
# integrals call its Boys function per order (`eri_3c2e.rs:43`, `eri_2c2e.rs:31`, the recurrence of
# `boys.rs:53`), so the RI-J energy carries a defect of its own. Measured (oracle Boys minus accurate
# Boys): exact run −6.598e-9 Ha, RI-J run −5.216e-8 Ha (−4.558e-8 of it from the RI context alone);
# with the accurate Boys function the fitting errors differ by +4.557e-8 Ha. Both QuantumEngine runs
# therefore use the oracle's Boys algorithm at its call sites, at energy_tol = 1e-10. Measured: QE
# minus oracle 9.4e-13 Ha.
@testitem "ri: fitting error matches the oracle" setup = [Fixtures, RISCF, OracleBoys, OracleHarness] begin
    using QuantumEngine.SCF: RIJ, DirectJK
    using .OracleBoys: oracle_boys_per_order!, oracle_boys_eri!
    mol = Fixtures.water()
    kw = (boys = oracle_boys_per_order!, boys_eri = oracle_boys_eri!)
    re, _ = converged(mol, DirectJK(); kw...)
    rj, _ = converged(mol, RIJ(aux_set(mol, "universal")); kw...)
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
# moves by 7.1e-12 Ha and E_RIJ − E_exact by 2.8e-14 Ha, and the measured differences lie 3.9e-5 and
# 2.3e-5 Ha on the asserted side of zero. The class (b) term is the
# `energy_rounding` bound of the two energies' sums (it does not bound the rounding inside the RI
# fits, whose a-priori bound, 8 eps · naux · cond_kept with cond_kept = 4.63e11 for this set, exceeds
# the energies). Measured: E_RIK − E_exact = +3.8621889e-5 Ha (18 iterations), E_RIJ − E_exact =
# −2.3139008e-5 Ha. |E_RIK − E_exact| is pinned as class (c): over the reordered and later-stopping
# runs named at "ri: rijk against exact exchange" the difference changes by at most 9.3e-12 Ha (the
# RI run on a direct context), and the tolerance is 20 times that.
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
    @test abs(abs(dk) - 3.862188885e-5) <= 20 * 9.3e-12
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
    # RI-J reads no orbitals: its context and buffers hold none.
    bj = fock_builder(HartreeFock(RIJ(aux)), RestrictedReference(), bs, mol, S, H; kw...)
    @test size(bj.Cs[1], 2) == 0 && bj.ctx.max_occupied == 0
    close(bj)
end

# Smearing occupies orbitals beyond the electron count, so the state's RI-K builder holds every
# orbital.
@testitem "ri: max_occupied with smearing" setup = [Fixtures, RISCF] begin
    using QuantumEngine.SCF: SCFState, HartreeFock, RIJK, RestrictedReference, SCFOptions
    mol = Fixtures.water()
    bs = build_basis(mol, "6-31g")
    options = SCFOptions(smearing = :fermi_dirac, smearing_width = 0.01)
    st = SCFState(RestrictedReference(), mol, bs, HartreeFock(RIJK(aux_set(mol, "universal"))); options)
    @test size(st.builder.Cs[1], 2) == bs.nao
    @test st.builder.ctx.max_occupied == bs.nao
    close(st)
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
    @test !b.ctx.in_core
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

@testitem "ri: errors" setup = [Fixtures, RISCF, FockRef] begin
    using QuantumEngine.SCF: HartreeFock, RIJK, RIK, RIJ, RestrictedReference, UnrestrictedReference, fock_builder, fock!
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
    for path in (RIJ(aux), RIJK(aux), RIK(aux))
        m = HartreeFock(path)
        @test_throws "scf: fock_builder needs nworkers ≥ 1, got 0" fock_builder(m, RestrictedReference(), bs, mol, S, H; nworkers = 0, memory_limit_bytes = 10^8)
        @test_throws "scf: fock_builder needs S and H of size 13 × 13" fock_builder(m, RestrictedReference(), bs, mol, S[1:12, :], H; kw...)
        b = fock_builder(m, RestrictedReference(), bs, mol, S, H; kw...)
        for M in (b.H, b.P[2], b.J[1], b.K[2], b.F[1], b.Ptot, b.Cs[1])
            size(M) == (n, n) &&
                @test_throws "scf: fock! needs F that shares no memory with the builder or with the other F" fock!((M,), b, (P,), (C,), (occ,))
        end
        @test_throws "scf: fock! needs F and P of size 13 × 13" fock!((F[:, 1:12],), b, (P,), (C,), (occ,))
        close(b)
    end
    for path in (RIJK(aux), RIK(aux))
        m = HartreeFock(path)
        @test_throws "scf: fock_builder needs max_occupied ≥ 0, got -1" fock_builder(m, RestrictedReference(), bs, mol, S, H; max_occupied = -1, kw...)
        b = fock_builder(m, RestrictedReference(), bs, mol, S, H; kw...)
        # The orbitals and occupations: matching sizes, at most `max_occupied` occupied, finite, and
        # no memory shared with the builder.
        @test_throws "scf: fock! needs orbitals with 13 rows and one column per occupation, got 13 × 12 and 13" fock!((F,), b, (P,), (C[:, 1:12],), (occ,))
        @test_throws "scf: fock! has 6 occupied orbitals, above max_occupied = 5 of the builder" fock!((F,), b, (P,), (C,), ([k <= 6 ? 2.0 : 0.0 for k in 1:n],))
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

@testitem "ri: allocation-free" tags = [:checks] setup = [Fixtures, RISCF, FockRef] begin
    using QuantumEngine.SCF: HartreeFock, RIJ, RIJK, RIK, RestrictedReference, UnrestrictedReference, fock_builder, fock!,
        EnergyComponents, SCFState, scf_step!, IterationRecord
    using StrictModeTest
    using LinearAlgebra: Symmetric, eigen
    bs, mol, S, H = water_setup(Fixtures.water())
    aux = aux_set(mol, "universal")
    n = bs.nao
    C = eigen(Symmetric(H), Symmetric(S)).vectors
    occ = [k <= 5 ? 2.0 : 0.0 for k in 1:n]
    occ1 = [k <= 5 ? 1.0 : 0.0 for k in 1:n]
    P = 2 .* C[:, 1:5] * C[:, 1:5]'
    Pa = P ./ 2
    Fa, Fb = zeros(n, n), zeros(n, n)
    v(A) = view(A, axes(A)...)
    for path in (RIJ(aux), RIJK(aux), RIK(aux))
        b = fock_builder(HartreeFock(path), UnrestrictedReference(), bs, mol, S, H; nworkers = 1, memory_limit_bytes = 10^8)
        # @test_noalloc throws a StrictViolation unless AllocCheck proves the call allocation-free.
        @test (@test_noalloc fock!((Fa,), b, (P,), (C,), (occ,))) isa EnergyComponents{Float64}
        @test (@test_noalloc fock!((Fa, Fb), b, (Pa, Pa), (C, C), (occ1, occ1))) isa EnergyComponents{Float64}
        @test (@test_noalloc fock!((v(Fa), v(Fb)), b, (v(Pa), v(Pa)), (v(C), v(C)), (occ1, occ1))) isa EnergyComponents{Float64}
        close(b)
    end
    st = SCFState(RestrictedReference(), mol, bs, HartreeFock(RIJK(aux)); options = OPTIONS)
    for _ in 1:2
        scf_step!(st)
    end
    @test (@test_noalloc scf_step!(st)) isa IterationRecord{Float64}
    close(st)
end
