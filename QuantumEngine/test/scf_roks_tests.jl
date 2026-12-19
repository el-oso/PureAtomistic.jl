# The restricted open-shell Kohn–Sham run of `SCF`: the Fock matrices of the Kohn–Sham builder in the
# restricted open-shell effective Fock operator. The blocks against central differences of the energy,
# the closed-shell and one-electron limits, the energy against the unrestricted run, the
# canonicalization, the refused combinations and the StrictMode proofs.

@testmodule ROKSRef begin
    using QuantumEngine
    using QuantumEngine.System: nalpha, nbeta
    using QuantumEngine.Integrals: overlap, core_hamiltonian
    using QuantumEngine.SCF: EigenWorkspace, lowdin_orthogonalizer!, roothaan!, fock_builder, fock!, KohnSham, DirectJK,
        UnrestrictedReference, rohf_fock!, run_scf, SCFOptions
    using QuantumEngine.DFT: resolve_functional, grid_level_spec, AtomicGridSpec
    using LinearAlgebra: exp

    export TIGHT, LOOSE, OH_GRID, spec, ks_case, ks_energy_and_fock, ks_rotated, ks_effective_fock, roks, uks

    "The options of the converged runs: the thresholds of the Hartree–Fock restricted open-shell items."
    const TIGHT = SCFOptions(energy_tol = 2.0e-12, commutator_tol = 1.0e-9, density_tol = 1.0e-10, max_iterations = 200)

    "The options of the OH radical runs: its unrestricted and restricted open-shell Kohn–Sham runs stop at a commutator of 1e-8 to 1e-7 and go no lower, so `TIGHT` is not reached; the default commutator threshold is 100 energy_tol = 1e-6."
    const LOOSE = SCFOptions(energy_tol = 1.0e-8, max_iterations = 200)

    "The atomic grid of the OH radical runs: 770 Lebedev points keep the energy flat under a rotation about the bond axis (a ripple of 5e-11 Ha; 1e-8 Ha with 302 points)."
    const OH_GRID = AtomicGridSpec(75, 770)

    spec(name::Symbol, ::Type{T} = Float64) where {T} = resolve_functional(Val(name), T)

    """
        ks_case(mol, basis, name) -> NamedTuple

    A state of `mol` in `basis` away from convergence, as `open_shell_case` of `scf_rohf_tests.jl`
    (core-guess orbitals rotated by `exp(K)`, `K` the fixed antisymmetric matrix with entries
    `±0.05 sin(3i + 7j)`), with the unrestricted Kohn–Sham builder of the functional `name` on `DirectJK`
    and the grid of level 1.
    """
    function ks_case(mol, basis::AbstractString, name::Symbol)
        bs = build_basis(mol, basis)
        S, H = overlap(bs), core_hamiltonian(bs, mol)
        n = bs.nao
        ws = EigenWorkspace{Float64}(n)
        X, Sh, C0, ε = zeros(n, n), zeros(n, n), zeros(n, n), zeros(n)
        lowdin_orthogonalizer!(X, Sh, S, ws)
        roothaan!(C0, ε, H, X, ws)
        K = [i < j ? 0.05 * sin(3i + 7j) : (i > j ? -0.05 * sin(3j + 7i) : 0.0) for i in 1:n, j in 1:n]
        C = C0 * exp(K)
        b = fock_builder(KohnSham(spec(name), DirectJK()), UnrestrictedReference(), bs, mol, S, H; nworkers = 1, memory_limit_bytes = 10^8)
        na, nb = nalpha(mol), nbeta(mol)
        return (; bs, S, H, C, SC = S * C, n, na, nb, nc = nb, no = na - nb, b)
    end

    """
        ks_energy_and_fock(c, C) -> (E, Fα, Fβ)

    The electronic energy of the restricted open-shell densities `P_α = C_{c∪o} C_{c∪o}ᵀ`,
    `P_β = C_c C_cᵀ` of `C` by the unrestricted Kohn–Sham expression (`tr(H (P_α + P_β))` plus the
    Coulomb, exact-exchange and exchange-correlation terms of `fock!`) and its two Fock matrices.
    """
    function ks_energy_and_fock(c, C)
        n = c.n
        oa, ob = [k <= c.na ? 1.0 : 0.0 for k in 1:n], [k <= c.nb ? 1.0 : 0.0 for k in 1:n]
        Pa, Pb = C[:, 1:c.na] * C[:, 1:c.na]', C[:, 1:c.nb] * C[:, 1:c.nb]'
        Fa, Fb = zeros(n, n), zeros(n, n)
        ec = fock!((Fa, Fb), c.b, (Pa, Pb), (C, C), (oa, ob))
        return sum(c.H .* (Pa .+ Pb)) + ec.coulomb + ec.exchange + ec.xc, Fa, Fb
    end

    "`C` with columns `k`, `l` rotated by `t`: `C_k cos t − C_l sin t`, `C_k sin t + C_l cos t`."
    function ks_rotated(C, k, l, t)
        D = copy(C)
        D[:, k] = cos(t) .* C[:, k] .- sin(t) .* C[:, l]
        D[:, l] = sin(t) .* C[:, k] .+ cos(t) .* C[:, l]
        return D
    end

    "`R` of `rohf_fock!` for the case `c` at its orbitals."
    function ks_effective_fock(c, Fa, Fb, can = (0.5, 0.5, 0.5))
        n = c.n
        FR, R = zeros(n, n), zeros(n, n)
        rohf_fock!(FR, R, Fa, Fb, c.C, c.SC, c.nc, c.no, can, EigenWorkspace{Float64}(n))
        return FR, R
    end

    "The restricted open-shell Kohn–Sham run of `mol` in `basis` with the functional `name`."
    roks(mol, basis, name; options = TIGHT, path = DirectJK(), grid = grid_level_spec(1), kw...) =
        run_scf(QuantumEngine.SCF.RestrictedOpenReference(), mol, build_basis(mol, basis), KohnSham(spec(name), path; grid); options, kw...)

    "The unrestricted Kohn–Sham run of the same."
    uks(mol, basis, name; options = TIGHT, path = DirectJK(), grid = grid_level_spec(1), kw...) =
        run_scf(UnrestrictedReference(), mol, build_basis(mol, basis), KohnSham(spec(name), path; grid); options, kw...)
end

# Class (b), the central-difference bound of `scf_rohf_tests.jl` ("rohf: blocks are the energy
# gradient"): per rotation |D − D_h| ≤ (4/3)|D_h − D_{h/2}| + 4 eps max|E| / h at h = 3e-5, D the
# analytic derivative −2 R[k, l] (closed–open, open–virtual) or −4 R[k, l] (closed–virtual) from the
# block table, along the pair of each block with the largest |F̃_α − F̃_β|. The Kohn–Sham energy is
# smooth in the orbitals on the fixed grid, so the same formula applies.
@testitem "roks: blocks are the energy gradient" setup = [Fixtures, ROKSRef] begin
    h = 3.0e-5
    for (name, mol) in (("o2", Fixtures.o2_triplet()), ("oh", Fixtures.oh_radical())), f in (:pbe, :b3lyp)
        c = ks_case(mol, "sto-3g", f)
        _, Fa, Fb = ks_energy_and_fock(c, c.C)
        _, R = ks_effective_fock(c, Fa, Fb)
        Δ = abs.(c.C' * Fa * c.C .- c.C' * Fb * c.C)
        cl, op, vi = 1:c.nc, (c.nc + 1):(c.nc + c.no), (c.nc + c.no + 1):c.n
        for (block, rows, cols, factor) in (("c–o", cl, op, 2), ("o–v", op, vi, 2), ("c–v", cl, vi, 4))
            idx = argmax(Δ[rows, cols])
            k, l = rows[idx[1]], cols[idx[2]]
            E(t) = ks_energy_and_fock(c, ks_rotated(c.C, k, l, t))[1]
            Ep, Em, Ep2, Em2 = E(h), E(-h), E(h / 2), E(-h / 2)
            Dh, Dh2 = (Ep - Em) / (2h), (Ep2 - Em2) / h
            D = -factor * R[k, l]
            bound = (4 / 3) * abs(Dh - Dh2) + 4 * eps(Float64) * maximum(abs, (Ep, Em, Ep2, Em2)) / h
            println("roks: $(name) $(f) $(block) ($(k), $(l)): D = $(D), |D − D_h| = $(abs(D - Dh)), bound $(bound), |F̃α − F̃β| = $(Δ[k, l])")
            @test abs(D - Dh) <= bound
            # The pair tells a swapped assignment apart: it moves D by at least 2 |F̃α − F̃β| (measured at least 7.5e-4 at the pairs below), four orders above the bound.
            @test 2 * Δ[k, l] >= 1.0e4 * bound
        end
        close(c.b)
    end
end

# With no open orbital the effective Fock matrix is F̃_α = F̃_β and the two runs solve the same
# equations from different guesses (GWH for both, so only the iteration differs).
@testitem "roks: closed shell equals rks" setup = [Fixtures, ROKSRef] begin
    using QuantumEngine.SCF: RestrictedReference, RestrictedOpenReference, SCFResult, KohnSham, DirectJK, run_scf,
        total_density, FLOOR_MULTIPLE, energy_floor
    mol = Fixtures.water()
    bs = build_basis(mol, "6-31g")
    for f in (:pbe, :b3lyp)
        rr = run_scf(RestrictedReference(), mol, bs, KohnSham(spec(f), DirectJK()); options = TIGHT)
        ro = roks(mol, "6-31g", f)
        @test ro isa SCFResult{RestrictedOpenReference, 2, Float64}
        dE = ro.energy - rr.energy
        dP = maximum(abs, total_density(ro) - total_density(rr))
        println("roks: water $(f), $(ro.iterations) iterations (rks $(rr.iterations)), ΔE = $(dE), max|ΔP| = $(dP)")
        @test abs(dE) <= FLOOR_MULTIPLE * energy_floor(Float64, rr.energy)
        @test dP <= 1.0e-8
        @test ro.energy_components.xc < 0
    end
end

# One electron: ROKS and UKS have the same single α orbital and no β density.
@testitem "roks: h atom" setup = [Fixtures, ROKSRef] begin
    using QuantumEngine.SCF: FLOOR_MULTIPLE, energy_floor
    mol = Fixtures.h_atom()
    for f in (:pbe, :b3lyp)
        ro, ru = roks(mol, "6-31g", f), uks(mol, "6-31g", f)
        println("roks: h atom $(f), E_ROKS − E_UKS = $(ro.energy - ru.energy)")
        @test abs(ro.energy - ru.energy) <= FLOOR_MULTIPLE * energy_floor(Float64, ru.energy)
        @test ro.occupations[2] == zeros(length(ro.occupations[2]))
    end
end

# The restricted open-shell energy is the minimum of the unrestricted functional over a subset of
# its densities, so it lies above the unrestricted minimum.
@testitem "roks: above uks" setup = [Fixtures, ROKSRef] begin
    using QuantumEngine.SCF: GWHGuess
    using QuantumEngine.DFT: grid_level_spec
    for (name, mol) in (("o2", Fixtures.o2_triplet()), ("oh", Fixtures.oh_radical())), f in (:pbe, :b3lyp)
        opts, grid = name == "oh" ? (LOOSE, OH_GRID) : (TIGHT, grid_level_spec(1))
        ro = roks(mol, "6-31g", f; options = opts, grid)
        ru = uks(mol, "6-31g", f; guess = GWHGuess(), options = opts, grid)
        d = ro.energy - ru.energy
        println("roks: $(name) $(f) 6-31g, E_ROKS − E_UKS = $(d) ($(ro.iterations) and $(ru.iterations) iterations)")
        @test d > 1.0e-4
    end
end

# The converged energy does not depend on the diagonal blocks of the effective Fock matrix.
@testitem "roks: canonicalization invariance" setup = [Fixtures, ROKSRef] begin
    using QuantumEngine.SCF: SCFOptions, FLOOR_MULTIPLE, energy_floor
    using QuantumEngine.System: Molecule
    for (name, mol) in (("o2", Fixtures.o2_triplet()), ("cation", Molecule(Fixtures.water().atoms; charge = 1, multiplicity = 2)))
        r0 = roks(mol, "6-31g", :pbe)
        o = SCFOptions(energy_tol = 2.0e-12, commutator_tol = 1.0e-9, density_tol = 1.0e-10, max_iterations = 200, rohf_canonicalization = (0.2, 0.7, 0.4))
        r1 = roks(mol, "6-31g", :pbe; options = o)
        d = r1.energy - r0.energy
        println("roks: $(name) canonicalization, ΔE = $(d), iterations $(r0.iterations) and $(r1.iterations)")
        @test abs(d) <= FLOOR_MULTIPLE * energy_floor(Float64, r0.energy)
        @test r0.mo_energies[1] != r1.mo_energies[1]
    end
end

# Canonicalization offsets of a few 1e-9 perturb the orbital phases the eigensolver returns without
# changing the problem, and every run must still converge (22 iterations measured for each k; the
# bound of 30 leaves margin). The DIIS error of the effective Fock matrix is in the AO basis, so
# those phases do not enter it.
@testitem "roks: rounding-level canonicalization offsets converge" setup = [Fixtures, ROKSRef] begin
    using QuantumEngine.SCF: SCFOptions
    using QuantumEngine.System: Molecule
    mol = Molecule(Fixtures.water().atoms; charge = 1, multiplicity = 2)
    for k in (3, 8)
        o = SCFOptions(
            energy_tol = 2.0e-12, commutator_tol = 1.0e-9, density_tol = 1.0e-10, max_iterations = 200,
            rohf_canonicalization = (0.2 + k * 1.0e-9, 0.7, 0.4),
        )
        r = roks(mol, "6-31g", :pbe; options = o)
        println("roks: cation canonicalization offset $(k) e-9, $(r.iterations) iterations, final commutator $(r.history[end].commutator)")
        @test r.iterations <= 30
        @test r.history[end].commutator < 1.0e-9
    end
end

# The DIIS error of a restricted open-shell run does not depend on the signs the orbitals were given,
# where the gradient in the orbital basis does.
@testitem "roks: DIIS error is independent of orbital signs" setup = [Fixtures, ROKSRef] begin
    using QuantumEngine.SCF: EigenWorkspace, lowdin_orthogonalizer!, rohf_gradient!, _rohf_diis_error!
    using LinearAlgebra: norm, Diagonal
    c = ks_case(Fixtures.oh_radical(), "sto-3g", :pbe)
    n = c.n
    _, Fa, Fb = ks_energy_and_fock(c, c.C)
    _, R = ks_effective_fock(c, Fa, Fb)
    e = rohf_gradient!(zeros(n, n), R, c.nc, c.no)
    X, Sh = zeros(n, n), zeros(n, n)
    lowdin_orthogonalizer!(X, Sh, c.S, EigenWorkspace{Float64}(n))
    A, tmp = zeros(n, n), zeros(n, n)
    E = _rohf_diis_error!(zeros(n, n), e, Sh, c.C, A, tmp)
    @test norm(E) ≈ norm(e) rtol = 1.0e-12
    @test maximum(abs, E + E') <= 1.0e-12 * norm(E)
    D = Diagonal([isodd(k) ? -1.0 : 1.0 for k in 1:n])
    E2 = _rohf_diis_error!(zeros(n, n), D * e * D, Sh, c.C * D, A, tmp)
    @test maximum(abs, E2 - E) <= 1.0e-12 * norm(E)
    @test norm(D * e * D - e) > 0.1 * norm(e)
    close(c.b)
end

# The AO-basis DIIS error on its concrete signatures.
@testitem "roks: strict DIIS error" tags = [:checks] setup = [Fixtures, ROKSRef] begin
    using QuantumEngine.SCF
    using StrictModeTest: test_signatures
    for T in (Float64, Float32)
        M = Matrix{T}
        res = test_signatures(Any[(SCF._rohf_diis_error!, (M, M, M, M, M, M))]; guarantees = (:typestable, :noboxing, :noalloc))
        @test all(x -> x.status === :pass, res)
    end
end

# A Float32 run against the Float64 run of the same case.
@testitem "roks: float32" setup = [Fixtures, ROKSRef] begin
    using QuantumEngine.SCF: RestrictedOpenReference, KohnSham, DirectJK, run_scf, SCFOptions
    using QuantumEngine.System: Molecule
    mol = Molecule(Fixtures.water().atoms; charge = 1, multiplicity = 2)
    bs = build_basis(mol, "6-31g", Float32)
    r = run_scf(RestrictedOpenReference(), mol, bs, KohnSham(spec(:pbe, Float32), DirectJK()); options = SCFOptions{Float32}())
    r64 = roks(mol, "6-31g", :pbe)
    println("roks: float32 water cation pbe, $(r.iterations) iterations, E32 − E64 = $(Float64(r.energy) - r64.energy)")
    @test r.energy isa Float32
    @test abs(Float64(r.energy) - r64.energy) <= 2.0e-4
end

# The combinations the restricted open-shell Kohn–Sham run does not define fail before any integral
# is computed.
@testitem "roks: refused" setup = [Fixtures, ROKSRef] begin
    using QuantumEngine.SCF: RestrictedOpenReference, SCFOptions, SCFState, KohnSham, HartreeFock, DirectJK, run_scf,
        stability, StabilityWorkspace
    using QuantumEngine.Errors: NotImplemented
    using QuantumEngine.System: Molecule
    mol = Molecule(Fixtures.water().atoms; charge = 1, multiplicity = 2)
    bs = build_basis(mol, "sto-3g")
    o = SCFOptions(smearing = :fermi_dirac, smearing_width = 0.01)
    @test_throws "scf: smearing = :fermi_dirac with a RestrictedOpenReference is not defined" SCFState(RestrictedOpenReference(), mol, bs, KohnSham(spec(:pbe), DirectJK()); options = o)
    for f in (:b2plyp, :dsd_pbep86, :mpw2plyp)
        @test_throws "not implemented (09-post-hf §double hybrid)" SCFState(RestrictedOpenReference(), mol, bs, KohnSham(spec(f), DirectJK()))
        @test_throws NotImplemented SCFState(RestrictedOpenReference(), mol, bs, KohnSham(spec(f), DirectJK()))
    end
    # A hybrid has no PT2 term and is not refused.
    for f in (:pbe0, :b3lyp)
        st = SCFState(RestrictedOpenReference(), mol, bs, KohnSham(spec(f), DirectJK()))
        close(st)
    end
    @test_throws "scf: run_scf takes no stability request for a restricted open-shell run" run_scf(RestrictedOpenReference(), mol, bs, KohnSham(spec(:pbe), DirectJK()); stability = :check)
    r = roks(mol, "sto-3g", :pbe)
    @test_throws "not implemented (10 §KS stability)" stability(r, mol, bs, HartreeFock(DirectJK()))
end

# One ROKS iteration allocates nothing, in both element types.
@testitem "scf_step!: roks allocation-free" tags = [:checks] setup = [Fixtures, ROKSRef] begin
    using QuantumEngine.SCF: SCFState, SCFOptions, RestrictedOpenReference, KohnSham, DirectJK, scf_step!, IterationRecord
    using StrictModeTest: @test_noalloc
    mol = Fixtures.o2_triplet()
    for T in (Float64, Float32)
        bs = build_basis(mol, "sto-3g", T)
        st = SCFState(RestrictedOpenReference(), mol, bs, KohnSham(spec(:pbe, T), DirectJK()); options = SCFOptions{T}())
        for _ in 1:3
            scf_step!(st)
        end
        @test (@test_noalloc scf_step!(st)) isa IterationRecord{T}
        close(st)
    end
end

# The ROKS energy minimized directly over the orbital rotations (`test/reference/fermi/roks.jl`:
# libcint integrals, PureTaylor gradients, Optim LBFGS to a gradient norm of 1e-10, the
# exchange-correlation term from QuantumEngine's grid and PureXC, shared with the run) in the same
# basis, against the run of `SCF` from the GWH and the core guesses. Each run's convergence bound
# is its own measured reproducibility, and the comparison holds within their sum:
# - the reference: `restart_spread`, the spread of the energies of its six restarts from
#   different starting orbitals (1.9e-12 and 4.5e-12 Ha for O2, 2.3e-11 and 1.5e-11 for OH);
# - the run: the energy floor of the run (`FLOOR_MULTIPLE * energy_floor`).
# O2 runs on the 302-point grid at `TIGHT`; OH, whose π pair rotates freely about the bond axis, on
# `OH_GRID` (770 points, where that rotation leaves the energy flat to 5e-11 Ha) at a commutator and
# density threshold of 1e-7. Both guesses must lie within the bound of the reference.
# The reference energy is that of the minimization from Fermi's orbitals. Both programs use the
# same exchange-correlation evaluation, so the test checks the effective Fock operator and the
# iteration, not that evaluation.
@testitem "roks: independent reference" setup = [Fixtures, ROKSRef] begin
    using QuantumEngine.SCF: GWHGuess, CoreGuess, SCFOptions, FLOOR_MULTIPLE, energy_floor
    using QuantumEngine.DFT: grid_level_spec
    using QuantumEngine.System: nalpha, nbeta
    using TOML
    ref = TOML.parsefile(joinpath(pkgdir(QuantumEngine), "test", "reference", "fermi", "energies.toml"))["roks"]
    oh_options = SCFOptions(energy_tol = 2.0e-12, commutator_tol = 1.0e-7, density_tol = 1.0e-7, max_iterations = 200)
    for (key, mol, f) in (
            ("o2_triplet_631g_pbe", Fixtures.o2_triplet(), :pbe), ("o2_triplet_631g_b3lyp", Fixtures.o2_triplet(), :b3lyp),
            ("oh_radical_631g_pbe", Fixtures.oh_radical(), :pbe), ("oh_radical_631g_b3lyp", Fixtures.oh_radical(), :b3lyp),
        )
        r = ref[key]
        @test (nalpha(mol), nbeta(mol)) == (r["nalpha"], r["nbeta"])
        @test r["functional"] == String(f)
        o2 = startswith(key, "o2")
        options, grid = o2 ? (TIGHT, grid_level_spec(1)) : (oh_options, OH_GRID)
        rg = roks(mol, "6-31g", f; options, grid, guess = GWHGuess())
        rc = roks(mol, "6-31g", f; options, grid, guess = CoreGuess())
        eg, ec = rg.energy, rc.energy
        bound = r["restart_spread"] + FLOOR_MULTIPLE * energy_floor(Float64, eg)
        println("roks: $(key), E_GWH − E_ref = $(eg - r["roks_total_energy"]), E_core − E_ref = $(ec - r["roks_total_energy"]), bound $(bound) (reference $(r["restart_spread"])); iterations $(rg.iterations), $(rc.iterations); final commutator $(rg.history[end].commutator), $(rc.history[end].commutator)")
        @test abs(eg - r["roks_total_energy"]) <= bound
        @test abs(ec - r["roks_total_energy"]) <= bound
    end
end

# The check of a reference against a method, on its concrete signatures.
@testitem "roks: strict signatures" tags = [:checks] setup = [Fixtures, ROKSRef] begin
    using QuantumEngine.SCF
    using QuantumEngine.SCF: RestrictedReference, UnrestrictedReference, RestrictedOpenReference, KohnSham, HartreeFock, DirectJK
    using StrictModeTest: test_signatures
    for T in (Float64, Float32)
        sp = spec(:pbe, T)
        ks, hf = typeof(KohnSham(sp, DirectJK())), typeof(HartreeFock(DirectJK()))
        sigs = Any[
            (SCF._check_reference_method, (RestrictedOpenReference, ks)),
            (SCF._check_reference_method, (RestrictedOpenReference, hf)),
            (SCF._check_reference_method, (RestrictedReference, ks)),
            (SCF._check_reference_method, (UnrestrictedReference, ks)),
        ]
        res = test_signatures(sigs; guarantees = (:typestable, :noboxing))
        @test all(x -> x.status === :pass, res)
    end
end
