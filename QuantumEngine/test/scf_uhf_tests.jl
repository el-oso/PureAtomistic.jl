# The unrestricted self-consistent field of `SCF`: the O2 triplet energy against the oracle's
# capture and its spin contamination, the GWH guess, H2 against the restricted run, the spin
# densities, the H atom without β electrons, the level shift on each spin density, the stopping rule,
# the errors of `spin_contamination`, and allocation.

@testmodule UHFRef begin
    using QuantumEngine
    using QuantumEngine.SCF: run_scf, UnrestrictedReference, HartreeFock, DirectJK, SCFOptions

    export OPTIONS, uhf

    "The options of the converged runs."
    const OPTIONS = SCFOptions(energy_tol = 1.0e-10)

    """
        uhf(mol, basis; options = OPTIONS, kw...) -> SCFResult

    The unrestricted Hartree–Fock run of `mol` in `basis` on `DirectJK`.
    """
    uhf(mol, basis::AbstractString; options = OPTIONS, kw...) =
        run_scf(UnrestrictedReference(), mol, build_basis(mol, basis), HartreeFock(DirectJK()); options, kw...)
end

# Class (a): the UHF parity tolerance, 1e-7 Ha (spec 01, `tolerance`), against the 1e-10 capture.
# The run uses the accurate Boys function; the oracle's Boys algorithm at its call sites moves the
# O2 UHF/6-31G energy by +1.219e-9 Ha (E1c, "oracle boys: call-site energies"), far inside the
# tolerance. Measured: E − capture = −4.77e-9 Ha (21 iterations); the capture stops on |ΔE| < 1e-10
# alone, and the oracle's 1e-12 capture is 3.45e-9 lower. Without the oracle's RHF Fock schedule, which
# an unrestricted run does not take (`uhf.rs:354-392`), this core-guess run reaches the capture's state;
# with it the run ends in a stationary state 0.2422 Ha higher (⟨S²⟩ − 2 = 0.0288).
#
# The spin contamination ⟨S²⟩ − S(S+1) = n_β − Σ_ij |(C_αᵀ S C_β)_ij|² is a non-negative sum in exact
# arithmetic: each occupied β orbital's projection onto the occupied α space has squared norm at most
# 1. Class (b): the α orbitals are orthonormal within δ = 2 n eps κ(S) (as in "rhf: invariants"), so
# each projection is at most (1 + δ)², and each computed overlap O_ij is within
# R_ij = 2n eps (|C_α|ᵀ |S| |C_β|)_ij of its exact value; the bound is
# n_β (2δ + δ²) + Σ_ij (2 |O_ij| R_ij + R_ij²), 1.5e-11 here. Measured: 0.0334683515, pinned within 1e-6.
@testitem "uhf: o2 parity" setup = [Fixtures, OracleHarness] begin
    using QuantumEngine.SCF: run_scf, UnrestrictedReference, HartreeFock, DirectJK, SCFOptions, SCFResult,
        spin_contamination
    using QuantumEngine.Integrals: overlap
    using LinearAlgebra: cond
    mol = Fixtures.o2_triplet()
    bs = build_basis(mol, "6-31g")
    r = run_scf(UnrestrictedReference(), mol, bs, HartreeFock(DirectJK()); options = SCFOptions(energy_tol = 1.0e-8))
    @test r isa SCFResult{UnrestrictedReference, 2, Float64}
    case = "o2_uhf_631g_1e10"
    d = r.energy - OracleHarness.reference(case, "total_energy")
    println("uhf: o2 6-31g, $(r.iterations) iterations, E − capture = $(d)")
    @test abs(d) <= OracleHarness.tolerance(case, "total_energy")
    S = overlap(bs)
    c = spin_contamination(r, S)
    n, u, nb = bs.nao, eps(Float64), r.n_beta
    Ca, Cb = r.mo_coefficients[1][:, 1:r.n_alpha], r.mo_coefficients[2][:, 1:nb]
    O = Ca' * S * Cb
    R = 2n * u .* (abs.(Ca)' * abs.(S) * abs.(Cb))
    δ = 2n * u * cond(S)
    bound = nb * (2δ + δ^2) + sum(2 .* abs.(O) .* R .+ R .^ 2)
    println("uhf: o2 6-31g, ⟨S²⟩ − S(S+1) = $(c), class (b) bound $(bound)")
    @test c >= -bound
    @test abs(c - 0.0334683515) <= 1.0e-6
end

# The GWH guess against the default (core) guess, both with the parity options (energy_tol = 1e-8):
# within 1e-7 Ha, the UHF parity tolerance. Measured: ΔE −2.8e-14 Ha, ⟨S²⟩ − 2 of both 0.03347 (the same
# state); 32 iterations against 21. At energy_tol = 1e-10 the GWH run takes 62 iterations and the
# core-guess run 30: near convergence the per-spin DIIS sits at a fixed point of its own, where the
# extrapolated F reproduces its density and each push adds a near-copy of the newest pair, so
# ‖FPS − SPF‖ stays level while max|ΔP| falls to 1e-12, until a rejected solve or the subspace cap
# drops the pair that sets the combination; each such drop cuts ‖FPS − SPF‖ by about 2.5.
@testitem "uhf: gwh guess" setup = [Fixtures, UHFRef] begin
    using QuantumEngine.SCF: GWHGuess, SCFOptions, spin_contamination
    using QuantumEngine.Integrals: overlap
    mol = Fixtures.o2_triplet()
    o = SCFOptions(energy_tol = 1.0e-8)
    r0 = uhf(mol, "6-31g"; options = o)
    rg = uhf(mol, "6-31g"; guess = GWHGuess(), options = o)
    println("uhf: o2 gwh guess, $(rg.iterations) iterations against $(r0.iterations), ΔE = $(rg.energy - r0.energy)")
    S = overlap(build_basis(mol, "6-31g"))
    println("uhf: o2 gwh guess, ⟨S²⟩ − 2 = $(spin_contamination(rg, S)) against $(spin_contamination(r0, S))")
    @test abs(rg.energy - r0.energy) <= 1.0e-7
end

# Class (a): 1e-8 Ha, the tolerance of the oracle's test (`tests/posthf_pw/integration_tests.rs`),
# both runs at energy_tol = 1e-10. With equal α and β counts the core guess gives equal α and β
# densities, so the unrestricted run stays restricted. Measured: 4.4e-16 Ha (2 iterations each).
@testitem "uhf: h2 equals rhf" setup = [Fixtures, UHFRef] begin
    using QuantumEngine.SCF: run_scf, RestrictedReference, HartreeFock, DirectJK
    mol = Fixtures.h2()
    ru = uhf(mol, "sto-3g")
    rr = run_scf(RestrictedReference(), mol, build_basis(mol, "sto-3g"), HartreeFock(DirectJK()); options = OPTIONS)
    println("uhf: h2 sto-3g, $(ru.iterations) iterations, E(UHF) − E(RHF) = $(ru.energy - rr.energy)")
    @test abs(ru.energy - rr.energy) <= 1.0e-8
    @test ru.n_alpha == ru.n_beta == 1
end

# On the converged O2/6-31G result (n = 18, κ = κ(S)), per spin σ with n_σ electrons. Class (b), as
# in "rhf: invariants" for a density of occupation 1:
# - |tr(P_σ S) − n_σ| ≤ n_σ n eps κ + n eps Σ|P_ij S_ij|: the orbital norms, then the trace's rounding.
# - |P_σ S P_σ − P_σ| ≤ 2 n eps κ ‖C_occ‖_F² + 2n eps (|P| |S| |P|) entrywise: the orbital overlaps,
#   then the rounding of the two products.
@testitem "uhf: spin densities" setup = [Fixtures, UHFRef] begin
    using QuantumEngine.SCF: alpha_density, beta_density, total_density
    using QuantumEngine.Integrals: overlap
    using LinearAlgebra: cond, tr, norm
    mol = Fixtures.o2_triplet()
    bs = build_basis(mol, "6-31g")
    r = uhf(mol, "6-31g")
    S = overlap(bs)
    n, u, κ = bs.nao, eps(Float64), cond(S)
    @test (r.n_alpha, r.n_beta) == (9, 7)
    for (σ, nσ) in ((1, 9), (2, 7))
        P, C = r.density[σ], r.mo_coefficients[σ]
        @test r.occupations[σ] == [k <= nσ ? 1.0 : 0.0 for k in 1:n]
        @test abs(tr(P * S) - nσ) <= nσ * n * u * κ + n * u * sum(abs.(P) .* abs.(S))
        Co = C[:, 1:nσ]
        @test all(abs.(P * S * P - P) .<= 2 * n * u * κ * norm(Co)^2 .+ 2n * u .* (abs.(P) * abs.(S) * abs.(P)))
    end
    @test alpha_density(r) == r.density[1] && beta_density(r) == r.density[2]
    @test total_density(r) == r.density[1] + r.density[2]
end

# The H atom (6-31G, doublet): one α electron, no β. The β density is zero at every iteration, so its
# DIIS errors F_β P_β S − S P_β F_β are zero, and the contamination is zero (no β pairs).
@testitem "uhf: no beta electrons" setup = [UHFRef] begin
    using QuantumEngine.SCF: SCFState, resume_scf, UnrestrictedReference, HartreeFock, DirectJK, spin_contamination
    using QuantumEngine.Integrals: overlap
    mol = Molecule([Atom("H", [0.0, 0.0, 0.0])]; multiplicity = 2)
    bs = build_basis(mol, "6-31g")
    st = SCFState(UnrestrictedReference(), mol, bs, HartreeFock(DirectJK()); options = OPTIONS)
    @test (st.n_alpha, st.n_beta) == (1, 0)
    @test iszero(st.P[2])
    r = resume_scf(st)
    close(st)
    println("uhf: H atom 6-31g, $(r.iterations) iterations, E = $(r.energy)")
    @test r.iterations == length(r.history)
    @test iszero(r.density[2]) && iszero(st.P[2]) && iszero(st.err[2])
    @test length(st.diis[2]) >= 2 && iszero(st.diis[2].E)
    @test r.occupations[2] == zeros(bs.nao)
    @test spin_contamination(r, overlap(bs)) == 0.0
end

# At the converged O2/6-31G spin densities P_σ, rebuilt from the orbitals of the returned F_σ, the
# shifted F_σ has the orbitals of F_σ with the occupied energies unchanged and the virtual ones moved
# by +s. Class (b), as in "level shift: spectrum": each Roothaan solve has eigenvalue error at most
# n eps (‖F_σ‖_F + 3s ‖Shalf‖²) / λ_min(S), counted twice, and the orbitals behind P_σ are orthonormal
# within n eps κ(S), which moves Shalf P_σ Shalf from the projector by 2 n eps κ and the energies by s
# times that, counted twice. Measured: 1.1e-14 (α and β); the bound is 1.3e-11.
@testitem "uhf: level shift spectrum" setup = [Fixtures, UHFRef] begin
    using QuantumEngine.SCF: SCFState, resume_scf, UnrestrictedReference, HartreeFock, DirectJK, EigenWorkspace,
        level_shift!, roothaan!
    using LinearAlgebra: Symmetric, eigmin, cond, norm, opnorm
    mol = Fixtures.o2_triplet()
    st = SCFState(UnrestrictedReference(), mol, build_basis(mol, "6-31g"), HartreeFock(DirectJK()); options = OPTIONS)
    r = resume_scf(st)
    close(st)
    n, s, u = size(st.S, 1), 0.3, eps(Float64)
    ws = EigenWorkspace{Float64}(n)
    C, e = zeros(n, n), zeros(n)
    for (σ, nσ) in ((1, 9), (2, 7))
        F, P, ε = r.fock[σ], r.density[σ], r.mo_energies[σ]
        bound = 2n * u * (norm(F) + 3s * opnorm(st.Shalf)^2) / eigmin(Symmetric(st.S)) + 4s * n * u * cond(st.S)
        Fs = copy(F)
        level_shift!(Fs, st.Shalf, P, s, ws)
        roothaan!(C, e, Fs, st.X, ws)
        expected = sort([k <= nσ ? ε[k] : ε[k] + s for k in 1:n])
        println("uhf: level shift spectrum, spin $(σ), max error $(maximum(abs, e - expected)), bound $(bound)")
        @test maximum(abs, e - expected) <= bound
    end
end

# The stop predicate of an unrestricted run on constructed records (default thresholds 1e-6, 1e-5,
# 1e-5): with converge_all all three criteria, as for a restricted run; without it the oracle's UHF
# rule, |ΔE| below its threshold alone.
@testitem "uhf: converge_all = false" begin
    using QuantumEngine.SCF: SCFOptions, IterationRecord, UnrestrictedReference, _converged
    U = UnrestrictedReference()
    all3, oracle = SCFOptions(), SCFOptions(converge_all = false)
    rec(i, dE, c, dP) = IterationRecord{Float64}(i, -149.0, dE, c, dP, false)
    @test _converged([rec(1, 0.0, 1.0, 1.0), rec(2, 1.0e-8, 1.0, 1.0)], oracle, U)
    @test !_converged([rec(1, 0.0, 1.0, 1.0), rec(2, 1.0e-8, 1.0, 1.0)], all3, U)
    @test !_converged([rec(1, 0.0, 0.0, 0.0)], oracle, U)
    @test !_converged(IterationRecord{Float64}[], oracle, U)
    # The commutator or the density change alone never stops an unrestricted run.
    @test !_converged([rec(4, 1.0, 1.0e-6, 1.0e-6)], oracle, U)
    @test _converged([rec(4, 1.0e-8, 1.0e-6, 1.0e-6)], all3, U)
    @test !_converged([rec(4, 1.0e-8, 1.0e-6, 1.0e-6)], all3, U, (1.0e-9, 1.0e-5, 1.0e-5))
end

@testitem "uhf: spin_contamination errors" setup = [Fixtures, UHFRef] begin
    using QuantumEngine.SCF: spin_contamination, SCFResult, UnrestrictedReference
    using QuantumEngine.Integrals: overlap
    using QuantumEngine: NumericalError
    using OffsetArrays: OffsetArray
    mol = Fixtures.o2_triplet()
    bs = build_basis(mol, "sto-3g")
    r = uhf(mol, "sto-3g")
    S = overlap(bs)
    c = spin_contamination(r, S)
    # S as a view and as an OffsetArray gives the same value.
    @test spin_contamination(r, view(S, :, :)) == c
    @test spin_contamination(r, OffsetArray(S, 3, -2)) == c
    @test_throws "scf: spin_contamination needs S of size 10 × 10, got 9 × 10" spin_contamination(r, S[1:9, :])
    Sn = copy(S)
    Sn[2, 3] = NaN
    @test_throws NumericalError spin_contamination(r, Sn)
    @test_throws "numerical: spin_contamination needs a finite S" spin_contamination(r, Sn)
    # Occupations other than the integer ones of n_α and n_β electrons are refused.
    frac = (copy(r.occupations[1]), copy(r.occupations[2]))
    frac[2][7] = 0.5
    rf = SCFResult(
        r.reference, r.energy, r.iterations, r.density, r.fock, r.mo_coefficients, r.mo_energies, frac,
        r.n_alpha, r.n_beta, r.energy_components, r.history,
    )
    @test_throws "scf: spin_contamination needs occupations of 0 or 1 with 9 α and 7 β electrons" spin_contamination(rf, S)
end

@testitem "uhf: allocation-free step" tags = [:checks] setup = [Fixtures, UHFRef] begin
    using QuantumEngine.SCF: SCFState, SCFOptions, UnrestrictedReference, HartreeFock, DirectJK, PackedJK, scf_step!,
        IterationRecord
    using StrictModeTest
    mol = Fixtures.o2_triplet()
    bs = build_basis(mol, "sto-3g")
    for path in (DirectJK(), PackedJK()), o in (OPTIONS, SCFOptions(energy_tol = 1.0e-10, level_shift = 0.3, damping = 0.2))
        st = SCFState(UnrestrictedReference(), mol, bs, HartreeFock(path); options = o)
        for _ in 1:3
            scf_step!(st)
        end
        # @test_noalloc throws a StrictViolation unless AllocCheck proves the call allocation-free.
        @test (@test_noalloc scf_step!(st)) isa IterationRecord{Float64}
        close(st)
    end
end
