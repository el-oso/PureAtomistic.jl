# The restricted self-consistent field of `SCF`: the energies against Fermi.jl and against the
# oracle's captures; the invariants of a converged result; the
# stopping rule, the floors, cancellation and non-convergence; the sign-flip count and the mixing
# schedule; determinism at a degenerate frontier; S and H given in memory; the guesses; a nearly
# linearly dependent basis; the errors; allocation; Float32.

@testmodule RHFRef begin
    using QuantumEngine
    using QuantumEngine.SCF: run_scf, RestrictedReference, HartreeFock, DirectJK, SCFOptions
    using TOML: parsefile

    export OPTIONS, fermi_energy, rhf

    "The options of the parity runs."
    const OPTIONS = SCFOptions(energy_tol = 1.0e-10)

    """
        fermi_energy(case) -> Float64

    The Fermi.jl RHF energy of `case` in `test/reference/fermi/energies.toml`.
    """
    fermi_energy(case::AbstractString) =
        parsefile(joinpath(pkgdir(QuantumEngine), "test", "reference", "fermi", "energies.toml"))["case"][case]["fermi_total_energy"]::Float64

    """
        rhf(mol, basis; options = OPTIONS, kw...) -> SCFResult

    The restricted Hartree–Fock run of `mol` in `basis` on `DirectJK`.
    """
    rhf(mol, basis::AbstractString; options = OPTIONS, kw...) =
        run_scf(RestrictedReference(), mol, build_basis(mol, basis), HartreeFock(DirectJK()); options, kw...)
end

# Class (a): the HF parity tolerance, 1e-9 Ha (spec 01), against Fermi.jl, the primary RHF
# reference. Measured: −1.6e-13 Ha (16 iterations).
@testitem "rhf: water sto-3g against Fermi.jl" setup = [Fixtures, RHFRef] begin
    r = rhf(Fixtures.water(), "sto-3g")
    d = r.energy - fermi_energy("water_rhf_sto3g_1e10")
    println("rhf: water sto-3g, $(r.iterations) iterations, E − Fermi.jl = $(d)")
    @test abs(d) <= 1.0e-9
end

# Class (a), as above. Measured: 7.1e-14 Ha (18 iterations).
@testitem "rhf: water 6-31g against Fermi.jl" setup = [Fixtures, RHFRef] begin
    r = rhf(Fixtures.water(), "6-31g")
    d = r.energy - fermi_energy("water_rhf_631g")
    println("rhf: water 6-31g, $(r.iterations) iterations, E − Fermi.jl = $(d)")
    @test abs(d) <= 1.0e-9
end

# Class (a), as above, at 1.4 bohr. Measured: −2.0e-14 Ha (2 iterations).
@testitem "rhf: h2 sto-3g against Fermi.jl" setup = [Fixtures, RHFRef] begin
    r = rhf(Fixtures.h2(), "sto-3g")
    d = r.energy - fermi_energy("h2_rhf_sto3g_1e10")
    println("rhf: h2 sto-3g, $(r.iterations) iterations, E − Fermi.jl = $(d)")
    @test abs(d) <= 1.0e-9
end

# Class (a): the HF parity tolerance, `tolerance(case, "total_energy")` (hf.energy, 1e-9 Ha), against
# the oracle's captures. Measured, run minus capture: water/STO-3G +1.4e-13 Ha (16 iterations),
# water/6-31G −8.4e-13 Ha (18), H2/STO-3G +2.3e-13 Ha (2).
@testitem "rhf: oracle parity" setup = [Fixtures, RHFRef, OracleHarness] begin
    for (case, mol, basis) in (
            ("water_rhf_sto3g_1e10", Fixtures.water(), "sto-3g"), ("water_rhf_631g", Fixtures.water(), "6-31g"),
            ("h2_rhf_sto3g_1e10", Fixtures.h2(), "sto-3g"),
        )
        r = rhf(mol, basis)
        d = r.energy - OracleHarness.reference(case, "total_energy")
        println("rhf: $(case), $(r.iterations) iterations, E − capture = $(d)")
        @test abs(d) <= OracleHarness.tolerance(case, "total_energy")
    end
end

# Class (a): the HF parity tolerance, with the two point charges of the case's `charges` block, read
# by `parse_inp`. The oracle's V_nn holds the nucleus–point-charge and point-charge pair terms
# (`scf/utils.rs:293-313`), as `nuclear_repulsion` does. Measured, run minus capture: −3.1e-12 Ha
# (19 iterations).
@testitem "rhf: oracle parity with point charges" setup = [RHFRef, OracleHarness] begin
    using QuantumEngine: nuclear_repulsion
    using QuantumEngine.Input: parse_inp, molecule
    case = "water_rhf_631g_charges_1e10"
    mol = molecule(parse_inp(OracleHarness.case_input(case); source = case * ".inp").input)
    @test length(mol.point_charges) == 2
    r = rhf(mol, "6-31g")
    @test r.energy_components.nuclear == nuclear_repulsion(mol)
    d = r.energy - OracleHarness.reference(case, "total_energy")
    pc = nuclear_repulsion(mol) - nuclear_repulsion(QuantumEngine.Molecule(mol.atoms))
    println("rhf: $(case), $(r.iterations) iterations, E − capture = $(d), point-charge terms of V_nn = $(pc)")
    @test abs(d) <= OracleHarness.tolerance(case, "total_energy")
end

# On the converged water/6-31G state. Class (b) bounds, with n = 13, N = 10 electrons and κ = κ(S):
# - Cᵀ S C = I within 2 n eps κ: C = X C′ with X = S^{-1/2} from an eigensolve of backward error
#   about n eps ‖S‖, which X amplifies by ‖X‖² = 1/λ_min, and the products add n eps.
# - |tr(P S) − N| ≤ N n eps κ + n eps Σ|P_ij S_ij|: the orbital norms, then the trace's rounding.
# - |P S P − 2P| ≤ 4 n eps κ ‖C_occ‖_F² + 2n eps (|P| |S| |P|) entrywise: the orbital overlaps,
#   then the rounding of the two products.
# - The energy is the iteration's input density P_in and its unmixed F. ½ tr(P_in (H + F)) + V_nn
#   equals it (an identity) within n² eps Σ|P_in| (2|H| + |J| + |K|) + 2 eps |V_nn|: the energy
#   sums the same terms in another order. The result's density is rebuilt from the orbitals of F, so
#   it differs from P_in by the last iteration's change and is not used for this identity.
# - The orbital energies against LAPACK's generalized eigenvalues of (F, S): within
#   2 n eps ‖F‖_F / λ_min(S), the backward error of each solver scaled by ‖S^{-1}‖.
@testitem "rhf: invariants" setup = [Fixtures, RHFRef] begin
    using QuantumEngine.SCF: SCFState, resume_scf, RestrictedReference, HartreeFock, DirectJK, total, SCFResult
    using QuantumEngine.Integrals: core_hamiltonian
    using LinearAlgebra: Symmetric, eigvals, cond, dot, tr, I, norm
    mol = Fixtures.water()
    bs = build_basis(mol, "6-31g")
    st = SCFState(RestrictedReference(), mol, bs, HartreeFock(DirectJK()); options = OPTIONS)
    r = resume_scf(st)
    @test r isa SCFResult{RestrictedReference, 1, Float64}
    Pin, J, K = copy(st.builder.P[1]), copy(st.builder.J[1]), copy(st.builder.K[1])
    close(st)
    S, H = st.S, core_hamiltonian(bs, mol)
    P, F, C, ε = r.density[1], r.fock[1], r.mo_coefficients[1], r.mo_energies[1]
    n, N, u = bs.nao, 10, eps(Float64)
    κ = cond(S)
    λS = eigvals(Symmetric(S))
    @test maximum(abs, C' * S * C - I) <= 2 * n * u * κ
    @test abs(tr(P * S) - N) <= N * n * u * κ + n * u * sum(abs.(P) .* abs.(S))
    Co = C[:, 1:(N ÷ 2)]
    @test all(abs.(P * S * P - 2P) .<= 4 * n * u * κ * norm(Co)^2 .+ 2n * u .* (abs.(P) * abs.(S) * abs.(P)))
    @test total(r.energy_components) == r.energy
    Vnn = nuclear_repulsion(mol)
    @test abs(dot(Pin, H + F) / 2 + Vnn - r.energy) <= n^2 * u * sum(abs.(Pin) .* (2 .* abs.(H) .+ abs.(J) .+ abs.(K))) + 2u * abs(Vnn)
    @test issorted(ε)
    λ = eigvals(Symmetric(F), Symmetric(S))
    @test maximum(abs, ε - λ) <= 2n * u * norm(F) / λS[1]
    @test r.occupations[1] == [k <= N ÷ 2 ? 2.0 : 0.0 for k in 1:n]
    @test r.n_alpha == r.n_beta == 5
    @test r.iterations == length(r.history) && r.history[end].iter == r.iterations
end

# The stop predicate on constructed records (default thresholds 1e-6, 1e-5, 1e-5).
@testitem "rhf: converge_all = false" begin
    using QuantumEngine.SCF: SCFOptions, IterationRecord, RestrictedReference, _converged
    R = RestrictedReference()
    all3, oracle = SCFOptions(), SCFOptions(converge_all = false)
    rec(i, dE, c, dP) = IterationRecord{Float64}(i, -76.0, dE, c, dP, false)
    big = (rec(1, 0.0, 1.0, 1.0), rec(2, 1.0e-8, 1.0, 1.0))
    # |ΔE| below its threshold with a large commutator: the oracle's OR stops, converge_all does not.
    @test _converged(collect(big), oracle, R)
    @test !_converged(collect(big), all3, R)
    # The first iteration never stops, and an empty history does not.
    @test !_converged([rec(1, 0.0, 0.0, 0.0)], oracle, R)
    @test !_converged(IterationRecord{Float64}[], oracle, R)
    # From iteration 4 on the OR also stops on the commutator alone or the density change alone.
    @test !_converged([rec(3, 1.0, 1.0e-6, 1.0)], oracle, R)
    @test _converged([rec(4, 1.0, 1.0e-6, 1.0)], oracle, R)
    @test _converged([rec(4, 1.0, 1.0, 1.0e-6)], oracle, R)
    @test !_converged([rec(4, 1.0, 1.0e-6, 1.0e-6)], all3, R)
    @test _converged([rec(4, 1.0e-8, 1.0e-6, 1.0e-6)], all3, R)
    # The thresholds can be given in place of the options' ones.
    @test !_converged([rec(4, 1.0e-8, 1.0e-6, 1.0e-6)], all3, R, (1.0e-9, 1.0e-5, 1.0e-5))
end

@testitem "rhf: not converged" setup = [Fixtures, RHFRef] begin
    using QuantumEngine.SCF: SCFOptions
    using QuantumEngine: SCFNotConverged
    mol = Fixtures.water()
    @test_throws SCFNotConverged rhf(mol, "sto-3g"; options = SCFOptions(max_iterations = 2))
    @test_throws "scf: not converged after 2 iterations: E = " rhf(mol, "sto-3g"; options = SCFOptions(max_iterations = 2))
    # Every run takes at least two iterations, so one iteration never converges.
    @test_throws "scf: not converged after 1 iterations: E = " rhf(Fixtures.h2(), "sto-3g"; options = SCFOptions(max_iterations = 1))
end

# The floors, after the first iteration, in the order energy, commutator, density.
@testitem "rhf: floor" setup = [Fixtures, RHFRef] begin
    using QuantumEngine.SCF: SCFOptions
    mol = Fixtures.water()
    @test_throws ArgumentError rhf(mol, "6-31g"; options = SCFOptions(energy_tol = 1.0e-15))
    @test_throws "scf: energy_tol = 1.0e-15 is below the resolvable floor" rhf(mol, "6-31g"; options = SCFOptions(energy_tol = 1.0e-15))
    @test_throws "of Float64 for this system (32 eps |E|, |E| = 74." rhf(mol, "6-31g"; options = SCFOptions(energy_tol = 1.0e-15))
    @test_throws "scf: commutator_tol = 1.0e-15 is below the resolvable floor" rhf(
        mol, "6-31g"; options = SCFOptions(energy_tol = 1.0e-10, commutator_tol = 1.0e-15, density_tol = 1.0e-15)
    )
    @test_throws "scf: density_tol = 1.0e-15 is below the resolvable floor" rhf(
        mol, "6-31g"; options = SCFOptions(energy_tol = 1.0e-10, density_tol = 1.0e-15)
    )
    @test_throws "(16 n eps max|P|, n = 13)" rhf(mol, "6-31g"; options = SCFOptions(energy_tol = 1.0e-10, density_tol = 1.0e-15))
    # A state never iterates on below a floor: resumed after the floor error, it throws the same error
    # before another iteration; iterated by `scf_step!` alone, it throws before `resume_scf` iterates,
    # with the floors of its first iteration.
    using QuantumEngine.SCF: SCFState, resume_scf, scf_step!, RestrictedReference, HartreeFock, DirectJK
    bs = build_basis(mol, "6-31g")
    low = SCFOptions(energy_tol = 1.0e-15)
    msg = "scf: energy_tol = 1.0e-15 is below the resolvable floor 5.3"
    st = SCFState(RestrictedReference(), mol, bs, HartreeFock(DirectJK()); options = low)
    @test_throws msg resume_scf(st)
    @test (length(st.history), st.iter, st.floors_checked) == (1, 1, false)
    @test_throws msg resume_scf(st)
    @test (length(st.history), st.iter) == (1, 1)
    close(st)
    st = SCFState(RestrictedReference(), mol, bs, HartreeFock(DirectJK()); options = low)
    scf_step!(st)
    scf_step!(st)
    @test_throws msg resume_scf(st)
    @test (length(st.history), st.iter) == (0, 2)
    close(st)
    # A passing check is made once.
    st = SCFState(RestrictedReference(), mol, bs, HartreeFock(DirectJK()); options = OPTIONS)
    resume_scf(st)
    @test st.floors_checked
    close(st)
end

@testitem "rhf: cancellation" setup = [Fixtures, RHFRef] begin
    using QuantumEngine.SCF: SCFState, resume_scf, RestrictedReference, HartreeFock, DirectJK
    using QuantumEngine: SCFCancelled
    mol = Fixtures.water()
    @test_throws SCFCancelled rhf(mol, "sto-3g"; cancel = Threads.Atomic{Bool}(true))
    @test_throws "scf: cancelled before iteration 1" rhf(mol, "sto-3g"; cancel = Threads.Atomic{Bool}(true))
    # A cancel set after three iterations stops before the fourth, and the state keeps its history.
    st = SCFState(RestrictedReference(), mol, build_basis(mol, "sto-3g"), HartreeFock(DirectJK()); options = OPTIONS)
    for _ in 1:3
        push!(st.history, QuantumEngine.SCF.scf_step!(st))
    end
    @test_throws "scf: cancelled before iteration 4" resume_scf(st; cancel = Threads.Atomic{Bool}(true))
    @test length(st.history) == 3
    close(st)
end

# The sign-flip rule on a constructed ΔE sequence.
@testitem "rhf: sign flips" begin
    using QuantumEngine.SCF: Stabilizer, _count_sign_flip!
    s = Stabilizer{Float64}()
    @test (s.sign_flips, s.last_sign, s.jumps, s.oscillations, s.damping, s.shift) == (0, 0, 0, 0, 0.0, 0.0)
    # Iterations 0 and 1 and |ΔE| ≤ 1e-9 leave it unchanged.
    _count_sign_flip!(s, 0, 1.0)
    _count_sign_flip!(s, 1, -1.0)
    _count_sign_flip!(s, 5, 1.0e-9)
    _count_sign_flip!(s, 5, -1.0e-9)
    @test (s.sign_flips, s.last_sign) == (0, 0)
    # The first counted ΔE sets the sign; a sign change adds 1; a same-sign step resets to 0.
    _count_sign_flip!(s, 2, 1.0e-3)
    @test (s.sign_flips, s.last_sign) == (0, 1)
    _count_sign_flip!(s, 3, -1.0e-3)
    @test (s.sign_flips, s.last_sign) == (1, -1)
    _count_sign_flip!(s, 4, 2.0e-3)
    @test (s.sign_flips, s.last_sign) == (2, 1)
    _count_sign_flip!(s, 5, 1.0e-8)
    @test (s.sign_flips, s.last_sign) == (0, 1)
    s32 = Stabilizer{Float32}()
    _count_sign_flip!(s32, 2, -1.0f-3)
    _count_sign_flip!(s32, 3, 1.0f-3)
    @test (s32.sign_flips, s32.last_sign) == (1, 1)
end

# The oracle's Fock mixing, entry by entry, in the order the code evaluates it.
@testitem "rhf: mixing schedule" begin
    using QuantumEngine.SCF: mix!
    using Random: MersenneTwister
    rng = MersenneTwister(61)
    F, P0, H = randn(rng, 4, 4), randn(rng, 4, 4), randn(rng, 4, 4)
    mixed(iter, attempted, used) = mix!(copy(P0), F, H, iter, attempted, used)
    @test mixed(0, false, false) == 0.5 .* F .+ 0.5 .* H
    @test mixed(1, false, false) == 0.7 .* F .+ 0.3 .* P0
    @test mixed(2, false, false) == 0.7 .* F .+ 0.3 .* P0
    @test mixed(3, false, false) == 0.5 .* F .+ 0.5 .* P0
    # A failed extrapolation mixes twice.
    @test mixed(3, true, false) == 0.5 .* (0.5 .* F .+ 0.5 .* P0) .+ 0.5 .* P0
    @test mixed(0, true, false) == 0.5 .* (0.5 .* F .+ 0.5 .* P0) .+ 0.5 .* H
    # A used extrapolation is taken as it is, except at iteration 0.
    @test mixed(3, true, true) == F
    @test mixed(1, true, true) == F
    @test mixed(0, true, true) == 0.5 .* F .+ 0.5 .* H
    @test_throws "scf: mix! needs Fp, F and H of one size, got 4 × 4, 4 × 3 and 4 × 4" mix!(copy(P0), F[:, 1:3], H, 1, false, false)
    @test_throws DimensionMismatch mix!(copy(P0), F, H[1:3, :], 1, false, false)
end

# Benzene's frontier orbitals are a degenerate pair (D6h; measured split 7e-7 Ha in this geometry).
# The run is deterministic: two runs give == energies and densities. Measured: 16 iterations,
# about 1 s warm.
@testitem "rhf: degenerate frontier" setup = [Fixtures, RHFRef] begin
    mol = Fixtures.benzene()
    t = @elapsed r1 = rhf(mol, "sto-3g")
    r2 = rhf(mol, "sto-3g")
    println("rhf: benzene sto-3g, $(r1.iterations) iterations, $(t) s, E = $(r1.energy)")
    @test r1.energy == r2.energy
    @test r1.density == r2.density
    @test r1.iterations == r2.iterations
end

# S and H given in memory take one arithmetic path whatever their array type: == energies and
# densities to the run that computes them.
@testitem "rhf: in-memory S and H" setup = [Fixtures, RHFRef] begin
    using QuantumEngine.Integrals: overlap, core_hamiltonian
    using OffsetArrays: OffsetArray
    mol = Fixtures.water()
    bs = build_basis(mol, "sto-3g")
    S, H = overlap(bs), core_hamiltonian(bs, mol)
    r0 = rhf(mol, "sto-3g")
    padded(A) = view(fill(NaN, size(A) .+ 2), 2:(size(A, 1) + 1), 2:(size(A, 2) + 1)) .= A
    for (s, h) in ((S, H), (view(S, :, :), view(H, :, :)), (OffsetArray(S, -3, 4), OffsetArray(H, 2, 2)), (padded(S), padded(H)), (S, nothing), (nothing, H))
        r = rhf(mol, "sto-3g"; S = s, H = h)
        @test r.energy == r0.energy
        @test r.density == r0.density
        @test r.density[1] isa Matrix{Float64}
    end
end

# The other guesses converge to the same answer. Class (c): measured |ΔE| 2.8e-14 (core guess) and
# 1.4e-14 (restart from the converged result); bound 1e-12, about 35 times the larger. The restart
# takes fewer iterations than the GWH start (measured 6 and 16; the schedule mixes the first Fock
# matrix with H, which moves the density away from convergence). Without DIIS H2 converges to the
# same energy, class (c) as above (measured ΔE 0).
@testitem "rhf: guesses" setup = [Fixtures, RHFRef] begin
    using QuantumEngine.SCF: CoreGuess, GWHGuess, DensityGuess, SCFOptions
    mol = Fixtures.water()
    r0 = rhf(mol, "sto-3g")
    rc = rhf(mol, "sto-3g"; guess = CoreGuess())
    rg = rhf(mol, "sto-3g"; guess = GWHGuess())
    rd = rhf(mol, "sto-3g"; guess = DensityGuess(r0.density, r0.mo_coefficients, r0.occupations))
    println("rhf: guesses, core ΔE = $(rc.energy - r0.energy) ($(rc.iterations) iterations), restart ΔE = $(rd.energy - r0.energy) ($(rd.iterations) iterations)")
    @test rg.energy == r0.energy
    @test abs(rc.energy - r0.energy) <= 1.0e-12
    @test abs(rd.energy - r0.energy) <= 1.0e-12
    @test rd.iterations < r0.iterations
    h = rhf(Fixtures.h2(), "sto-3g")
    hn = rhf(Fixtures.h2(), "sto-3g"; options = SCFOptions(energy_tol = 1.0e-10, diis = :none))
    println("rhf: h2 without DIIS, $(hn.iterations) iterations, ΔE = $(hn.energy - h.energy)")
    @test abs(hn.energy - h.energy) <= 1.0e-12
    @test !any(r -> r.diis_used, hn.history)
end

@testitem "rhf: EDIIS not implemented" setup = [Fixtures, RHFRef] begin
    using QuantumEngine.SCF: SCFOptions
    using QuantumEngine: NotImplemented
    for d in (:ediis, :adiis)
        @test_throws NotImplemented rhf(Fixtures.water(), "sto-3g"; options = SCFOptions(diis = d))
        @test_throws "not implemented (04-scf §EDIIS): diis = :$(d) is not built; use :cdiis or :none" rhf(
            Fixtures.water(), "sto-3g"; options = SCFOptions(diis = d)
        )
    end
end

# A run in a basis with the first O shell duplicated: S has an eigenvalue at rounding level, which
# `lenient` raises to t = 1e-10, so X holds entries near 1e5 and the iteration noise grows by that
# factor. Measured in this run (13 iterations): |ΔE| of iterations 10 to 13 between 1.5e-10 and
# 8.7e-10 Ha, above a 1e-10 threshold; max|ΔP| 3.0e-2 at every iteration from 5 to 11 (the
# combination of the duplicated functions, which the density does not determine, moves), then
# 2.2e-5 and 1.4e-6; at the stop |ΔE| 8.7e-10, ‖FPS − SPF‖ 2.4e-7, max|ΔP| 1.4e-6. The run uses the
# default thresholds, which that noise allows. Class (c) against the run without the duplicate:
# measured −2.9e-9 Ha, bound 5e-8 (about 17 times).
@testitem "rhf: lenient redundant basis" setup = [Fixtures, RHFRef, OrthoSetup] begin
    using QuantumEngine.SCF: run_scf, RestrictedReference, HartreeFock, DirectJK, SCFOptions
    using QuantumEngine: NumericalError
    using QuantumEngine.IO: Logger, Normal
    mol = Fixtures.water()
    bs = duplicated_first_shell(build_basis(mol, "6-31g"), 1.0)
    @test_throws NumericalError run_scf(RestrictedReference(), mol, bs, HartreeFock(DirectJK()))
    io = IOBuffer()
    r = run_scf(
        RestrictedReference(), mol, bs, HartreeFock(DirectJK()); options = SCFOptions(lenient = true),
        logger = Logger(io, devnull; verbosity = Normal),
    )
    log = String(take!(io))
    r0 = rhf(mol, "6-31g")
    println("rhf: lenient duplicated shell, $(r.iterations) iterations, E − E(no duplicate) = $(r.energy - r0.energy)")
    @test abs(r.energy - r0.energy) <= 5.0e-8
    @test occursin("⚠ Warning: scf: the overlap matrix has 1 eigenvalues below 1.0e-10 (λ_min = ", log)
    @test occursin("they were raised to 1.0e-10 (lenient)", log)
    @test occursin(r"^SCF iter   1  E = +-?\d+\.\d{12}  ΔE = 0\.000e0  ‖\[F,P\]‖ = \d\.\d{3}e-?\d+  max\|ΔP\| = \d\.\d{3}e-?\d+$"m, log)
    @test occursin(r"  DIIS$"m, log)
    @test count(==('\n'), log) == r.iterations + 1
end

@testitem "rhf: argument errors" setup = [Fixtures, RHFRef] begin
    using QuantumEngine.SCF: SCFState, RestrictedReference, HartreeFock, DirectJK, DensityGuess
    using QuantumEngine.Integrals: overlap
    mol = Fixtures.water()
    bs = build_basis(mol, "sto-3g")
    m = HartreeFock(DirectJK())
    R = RestrictedReference()
    @test_throws "scf: a restricted reference needs equal α and β electron counts, got 9 and 7" SCFState(
        R, Fixtures.o2_triplet(), build_basis(Fixtures.o2_triplet(), "sto-3g"), m
    )
    S = overlap(bs)
    @test_throws "scf: SCFState needs S of size 7 × 7, got 6 × 7" SCFState(R, mol, bs, m; S = S[1:6, :])
    @test_throws DimensionMismatch SCFState(R, mol, bs, m; H = zeros(7, 8))
    g2 = DensityGuess((S, S), (S, S), (zeros(7), zeros(7)))
    @test_throws "scf: a DensityGuess of 2 spin channels for a reference of 1" SCFState(R, mol, bs, m; guess = g2)
    g1 = DensityGuess((S[1:6, 1:6],), (S[1:6, 1:6],), (zeros(6),))
    @test_throws "scf: a DensityGuess of size 6 for a basis of 7 functions" SCFState(R, mol, bs, m; guess = g1)
end

@testitem "rhf: allocation-free step" tags = [:checks] setup = [Fixtures, RHFRef] begin
    using QuantumEngine.SCF: SCFState, RestrictedReference, HartreeFock, DirectJK, PackedJK, scf_step!, mix!, IterationRecord
    using StrictModeTest
    mol = Fixtures.water()
    bs = build_basis(mol, "sto-3g")
    for path in (DirectJK(), PackedJK())
        st = SCFState(RestrictedReference(), mol, bs, HartreeFock(path); options = OPTIONS)
        scf_step!(st)
        scf_step!(st)
        # @test_noalloc throws a StrictViolation unless AllocCheck proves the call allocation-free.
        @test (@test_noalloc scf_step!(st)) isa IterationRecord{Float64}
        Fp, F, H = st.Fp[1], st.F[1], st.H
        @test (@test_noalloc mix!(Fp, F, H, 3, true, false)) === Fp
        close(st)
    end
end

# Float32 at the auto tolerances (FLOOR_MULTIPLE times the floors); no accuracy bound here.
@testitem "rhf: Float32 smoke" setup = [Fixtures] begin
    using QuantumEngine.SCF: SCFState, resume_scf, SCFOptions, RestrictedReference, HartreeFock, DirectJK, SCFResult,
        FLOOR_MULTIPLE, energy_floor
    mol = Fixtures.water()
    bs = build_basis(mol, "sto-3g", Float32)
    st = SCFState(RestrictedReference(), mol, bs, HartreeFock(DirectJK()); options = SCFOptions{Float32}())
    @test (st.energy_tol, st.commutator_tol, st.density_tol) == (0.0f0, 0.0f0, 0.0f0)
    r = resume_scf(st)
    close(st)
    println("rhf: Float32 water sto-3g, $(r.iterations) iterations, E = $(r.energy)")
    @test r isa SCFResult{RestrictedReference, 1, Float32}
    @test st.energy_tol == Float32(FLOOR_MULTIPLE) * energy_floor(Float32, r.history[1].energy)
    @test st.commutator_tol > 0 && st.density_tol > 0
end
