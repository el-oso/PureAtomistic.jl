# The population analysis and the dipole moment of `SCF`: the Mulliken and Löwdin charges and the
# dipole of water RHF/6-31G against the oracle's capture, the oracle's DDAPC charges against
# its harness, the charge sums, the electronic potential against a unit point charge, unrestricted results,
# array and molecule axes, Float32, and the errors.

@testmodule PopRef begin
    using QuantumEngine
    using QuantumEngine.SCF: run_scf, RestrictedReference, HartreeFock, DirectJK, SCFOptions, EigenWorkspace, GWHGuess,
        lowdin_orthogonalizer!

    export water_states, shalf, MULLIKEN_LOG, LOWDIN_LOG, DIPOLE_LOG, DDAPC_HARNESS

    """
    The oracle's printed charges of water RHF/6-31G, O, H, H (`test/oracle/captured/water_rhf_631g.log`,
    the 8871d5f1 capture at `scf_convergence 1e-10`), to 6 decimals.
    """
    const MULLIKEN_LOG = (-0.791805, 0.395903, 0.395903)
    const LOWDIN_LOG = (-0.581565, 0.290783, 0.290783)

    "The oracle's printed dipole (au) of the same run, X, Y, Z, and |μ| = 1.035118 (spec 04)."
    const DIPOLE_LOG = (-0.0, 0.0, -1.035118)

    """
    The oracle's DDAPC charges, O, H, H, of the same run, printed by the 8871d5f1 harness at full
    precision (`QE_HARNESS_PRINT_CHARGES=1`, whole `scf_rhf` on the capture's geometry at
    `scf_convergence 1e-10`, `run_population_analysis`).
    """
    const DDAPC_HARNESS = (-0.9387478094516792, 0.4693739047258412, 0.469373904725831)

    """
        water_states(mol) -> (; mol, bs, r, ro)

    Water RHF/6-31G on `DirectJK` at `energy_tol = 1e-10`: `r` at the default criteria, and `ro`,
    the oracle's state: its GWH guess and its stopping rule `|ΔE| < energy_tol` alone (`converge_all = false`), which
    stops after the oracle's 12 iterations.
    """
    function water_states(mol)
        bs = build_basis(mol, "6-31g")
        m = HartreeFock(DirectJK())
        r = run_scf(RestrictedReference(), mol, bs, m; options = SCFOptions(energy_tol = 1.0e-10))
        ro = run_scf(RestrictedReference(), mol, bs, m; options = SCFOptions(energy_tol = 1.0e-10, converge_all = false), guess = GWHGuess())
        return (; mol, bs, r, ro)
    end

    """
        shalf(S) -> Matrix

    `S^{1/2}` from `lowdin_orthogonalizer!` at the oracle's tolerance 1e-12 (`population.rs:68`).
    """
    function shalf(S::AbstractMatrix{T}) where {T}
        n = size(S, 1)
        X, Sh = zeros(T, n, n), zeros(T, n, n)
        lowdin_orthogonalizer!(X, Sh, S, EigenWorkspace{T}(n); tol = 1.0e-12)
        return Sh
    end
end

# Oracle: the capture's log, printed to 6 decimals, so each printed charge is within 5e-7
# (half a unit of the sixth decimal) of the oracle's value. That value belongs to the oracle's state,
# which stops on |ΔE| < 1e-10 alone; QuantumEngine's run stops on all three criteria, so its density
# P differs from the oracle's density P_o at first order while the energies agree within the parity
# tolerance (the energy is stationary in P). `ro` reproduces the oracle's state (its stopping rule;
# its charges equal the harness's full-precision values within 5.0e-14, checked below).
# The parity propagation: both charges are linear in P, so with ΔP = P − P_o,
#   Mulliken |Δq_A| ≤ max|ΔP| Σ_{μ∈A} Σ_ν |S_νμ|,
#   Löwdin   |Δq_A| ≤ max|ΔP| Σ_{μ∈A} (|S½| 𝟙 |S½|)_μμ  (𝟙 the all-ones matrix),
# plus the class (b) rounding of the two evaluations, 2 · 2n eps Σ_{μ∈A} (|A| |P| |B|)_μμ with
# (A, B) = (I, S) or (S½, S½): each diagonal entry is a sum of at most n² products of three factors.
# Measured: max|ΔP| 3.1e-7; Mulliken O against the log 8.4e-7 (bound 7.4e-6), Löwdin O 4.5e-7
# (bound 8.2e-6).
# The oracle's state against the harness's full-precision charges (the 8871d5f1 harness, as for
# `DDAPC_HARNESS`): class (c), measured 5.0e-14 at most; the tolerance is 20 times that.
@testitem "population: water mulliken and lowdin" setup = [Fixtures, PopRef] begin
    using QuantumEngine.SCF: population, Mulliken, Lowdin
    using QuantumEngine.Basis: ao_range
    using QuantumEngine.Integrals: overlap
    w = water_states(Fixtures.water())
    S = overlap(w.bs)
    Sh = shalf(S)
    n, u = w.bs.nao, eps(Float64)
    P, Po = w.r.density[1], w.ro.density[1]
    dP = maximum(abs, P - Po)
    # Per-AO propagation and rounding factors, summed onto the atoms of the shells.
    perao_m = vec(sum(abs.(S); dims = 1)) .* dP .+ 4n * u .* [(abs.(P) * abs.(S))[k, k] for k in 1:n]
    perao_l = [(abs.(Sh) * ones(n, n) * abs.(Sh))[k, k] for k in 1:n] .* dP .+
        4n * u .* [(abs.(Sh) * abs.(P) * abs.(Sh))[k, k] for k in 1:n]
    onatoms(v) = [sum((v[μ] for s in w.bs.shells if s.atom == a for μ in ao_range(s)); init = 0.0) for a in 1:3]
    bm, bl = onatoms(perao_m), onatoms(perao_l)
    qm, ql = population(Mulliken(), w.r, S, w.bs, w.mol), population(Lowdin(), w.r, Sh, w.bs, w.mol)
    @test qm isa Vector{Float64} && ql isa Vector{Float64}
    println("population: max|P − P_oracle| = $(dP); Mulliken − log $(qm .- MULLIKEN_LOG), bound $(5.0e-7 .+ bm)")
    println("population: Löwdin − log $(ql .- LOWDIN_LOG), bound $(5.0e-7 .+ bl)")
    @test all(abs.(qm .- MULLIKEN_LOG) .<= 5.0e-7 .+ bm)
    @test all(abs.(ql .- LOWDIN_LOG) .<= 5.0e-7 .+ bl)
    qmo, qlo = population(Mulliken(), w.ro, S, w.bs, w.mol), population(Lowdin(), w.ro, Sh, w.bs, w.mol)
    @test all(abs.(qmo .- MULLIKEN_LOG) .<= 5.0e-7)
    @test all(abs.(qlo .- LOWDIN_LOG) .<= 5.0e-7)
    E2m = (-0.7918053762832358, 0.3959026881416142, 0.3959026881416143)
    E2l = (-0.5815651244614042, 0.2907825622306958, 0.2907825622306965)
    println("population: oracle state − harness, Mulliken $(qmo .- E2m), Löwdin $(qlo .- E2l)")
    @test all(abs.(qmo .- E2m) .<= 20 * 5.0e-14)
    @test all(abs.(qlo .- E2l) .<= 20 * 5.0e-14)
end

# Oracle: the capture's printed dipole, X −0.000000, Y 0.000000, Z −1.035118 au, and |μ| = 1.035118 au
# (spec 04), each within 5e-7 of the oracle's value. The parity propagation as for the charges: μ is
# linear in P, |Δμ_k| ≤ max|ΔP| Σ_ij |D_k,ij|, plus the rounding 2 n² eps Σ_ij |P_ij D_k,ij| + 2 eps Σ_A
# Z_A |R_A,k| of the two evaluations. For |μ|: ||μ| − |μ_o|| ≤ ‖μ − μ_o‖₂, and |μ_o| exceeds |μ_o,z|
# by at most (μ_o,x² + μ_o,y²)/(2|μ_o,z|) ≤ 2.5e-13 with the printed X and Y. Measured: μ_z − log
# 1.6e-8 (QuantumEngine's state), 4.5e-7 (the oracle's).
@testitem "population: dipole" setup = [Fixtures, PopRef] begin
    using QuantumEngine.SCF: dipole_moment
    using QuantumEngine.Integrals: dipole, SVector
    using LinearAlgebra: norm
    w = water_states(Fixtures.water())
    D = dipole(w.bs)
    n, u = w.bs.nao, eps(Float64)
    P, Po = w.r.density[1], w.ro.density[1]
    dP = maximum(abs, P - Po)
    nuc(k) = sum(abs(a.Z * a.position[k]) for a in w.mol.atoms)
    b = [dP * sum(abs, D[k]) + 2n^2 * u * sum(abs.(P) .* abs.(D[k])) + 2u * nuc(k) for k in 1:3]
    μ, μo = dipole_moment(w.r, D, w.mol), dipole_moment(w.ro, D, w.mol)
    @test μ isa SVector{3, Float64}
    println("population: dipole $(μ), oracle state $(μo), propagation bound $(b)")
    @test all(abs.(μ .- DIPOLE_LOG) .<= 5.0e-7 .+ b)
    @test all(abs.(μo .- DIPOLE_LOG) .<= 5.0e-7)
    @test abs(norm(μ) - 1.035118) <= 5.0e-7 + norm(b) + 2.5e-13
    @test abs(norm(μo) - 1.035118) <= 5.0e-7 + 2.5e-13
end

# Each kind sums to the molecular charge, 0, within class (b) (n = 13, N = 10, κ = κ(S), u = eps):
# - The trace |tr(P S) − N| ≤ t = N n u κ + n u Σ|P_ij S_ij| ("rhf: invariants").
# - Mulliken Σq = ΣZ − tr(P S): t, plus the diagonal products' rounding n u Σ|P||S| and the atom sums
#   and differences Z − pop, 2 n_atoms u ΣZ.
# - Löwdin Σq = ΣZ − tr(P S½ S½): t, plus Σ|P| · max|S½ S½ − S| (measured in the test with its own
#   product rounding n u max(|S½| |S½|)), plus 2 · 2n u Σ_μ (|S½| |P| |S½|)_μμ for the two products,
#   plus 2 n_atoms u ΣZ.
# - OracleDDAPC: the fit's constraint row Σq = ΣZ − tr(P S) (the oracle's, `population.rs:208-211`),
#   so t plus n u Σ|P||S|, plus the LU solve's residual in that row, |r| ≤ γ_{3m} (Pᵀ |L| |U| |q̂|)_m
#   (Higham, Accuracy and Stability of Numerical Algorithms, 2nd ed., Thm 9.4; m = n_atoms + 1).
@testitem "population: charge sums" setup = [Fixtures] begin
    using QuantumEngine.SCF: population, Mulliken, Lowdin, OracleDDAPC, run_scf, RestrictedReference, HartreeFock,
        DirectJK, SCFOptions, EigenWorkspace, lowdin_orthogonalizer!, _ddapc_system
    using QuantumEngine.Integrals: overlap
    using LinearAlgebra: cond, lu, tr
    mol = Fixtures.water()
    bs = build_basis(mol, "6-31g")
    r = run_scf(RestrictedReference(), mol, bs, HartreeFock(DirectJK()); options = SCFOptions(energy_tol = 1.0e-10))
    S = overlap(bs)
    n, N, u, na = bs.nao, 10, eps(Float64), 3
    X, Sh = zeros(n, n), zeros(n, n)
    lowdin_orthogonalizer!(X, Sh, S, EigenWorkspace{Float64}(n))
    P = r.density[1]
    ZZ = 10.0
    t = N * n * u * cond(S) + n * u * sum(abs.(P) .* abs.(S))
    bm = t + n * u * sum(abs.(P) .* abs.(S)) + 2na * u * ZZ
    dS = maximum(abs, Sh * Sh - S) + n * u * maximum(abs.(Sh) * abs.(Sh))
    bl = t + sum(abs, P) * dS + 4n * u * tr(abs.(Sh) * abs.(P) * abs.(Sh)) + 2na * u * ZZ
    K, b = _ddapc_system(P, bs, mol)
    m = na + 1
    F = lu(K)
    q = K \ b
    γ = 3m * u / (1 - 3m * u)
    bd = t + n * u * sum(abs.(P) .* abs.(S)) + γ * (F.P' * (abs.(F.L) * (abs.(F.U) * abs.(q))))[m]
    qm, ql, qd = population(Mulliken(), r, S, bs, mol), population(Lowdin(), r, Sh, bs, mol),
        population(OracleDDAPC(), r, bs, mol)
    @test qd == q[1:na]
    println("population: charge sums $(sum(qm)), $(sum(ql)), $(sum(qd)); bounds $(bm), $(bl), $(bd)")
    @test abs(sum(qm)) <= bm
    @test abs(sum(ql)) <= bl
    @test abs(sum(qd)) <= bd
end

# Oracle: the oracle's DDAPC charges from its harness at full precision, on the oracle's state, within
# 5e-7. The fit's points, radii, conversion and regularization are the oracle's: measured
# 2.2e-14 at most on the oracle's state, 4.0e-7 on QuantumEngine's.
@testitem "population: oracle ddapc" setup = [Fixtures, PopRef] begin
    using QuantumEngine.SCF: population, OracleDDAPC
    w = water_states(Fixtures.water())
    qo, q = population(OracleDDAPC(), w.ro, w.bs, w.mol), population(OracleDDAPC(), w.r, w.bs, w.mol)
    @test qo isa Vector{Float64}
    println("population: OracleDDAPC − harness $(qo .- DDAPC_HARNESS) (oracle state), $(q .- DDAPC_HARNESS)")
    @test all(abs.(qo .- DDAPC_HARNESS) .<= 5.0e-7)
    @test all(abs.(q .- DDAPC_HARNESS) .<= 5.0e-7)
end

# An unrestricted result with P_α = P_β = P/2 (exact halves) gives the restricted result's charges
# and dipole, ==: the total density is P again, bit for bit.
@testitem "population: unrestricted" setup = [Fixtures] begin
    using QuantumEngine.SCF: run_scf, RestrictedReference, UnrestrictedReference, HartreeFock, DirectJK, SCFResult,
        population, Mulliken, Lowdin, OracleDDAPC, dipole_moment, IterationRecord
    using QuantumEngine.Integrals: overlap, dipole
    mol = Fixtures.water()
    bs = build_basis(mol, "6-31g")
    r = run_scf(RestrictedReference(), mol, bs, HartreeFock(DirectJK()))
    h(x) = (x / 2, x / 2)
    two(x) = (x, x)
    P = r.density[1]
    ru = SCFResult(
        UnrestrictedReference(), r.energy, r.iterations, h(P), two(r.fock[1]), two(r.mo_coefficients[1]),
        two(r.mo_energies[1]), h(r.occupations[1]), 5, 5, r.energy_components, IterationRecord{Float64}[],
    )
    @test ru.density[1] + ru.density[2] == P
    S, D = overlap(bs), dipole(bs)
    Sh = sqrt(S)
    for (kind, args) in ((Mulliken(), (S,)), (Lowdin(), (Sh,)), (OracleDDAPC(), ()))
        @test population(kind, ru, args..., bs, mol) == population(kind, r, args..., bs, mol)
    end
    @test dipole_moment(ru, D, mol) == dipole_moment(r, D, mol)
end

# Matrices as views and OffsetArrays, and a molecule whose atoms have offset axes, give results ==
# those of the plain inputs: each matrix is copied into a Matrix through its axes, and the charges
# follow the iteration order of `mol.atoms`.
@testitem "population: array and molecule axes" setup = [Fixtures] begin
    using QuantumEngine.SCF: run_scf, RestrictedReference, HartreeFock, DirectJK, population, Mulliken, Lowdin,
        OracleDDAPC, dipole_moment
    using QuantumEngine.Integrals: overlap, dipole
    using OffsetArrays: OffsetArray
    mol = Fixtures.water()
    bs = build_basis(mol, "6-31g")
    r = run_scf(RestrictedReference(), mol, bs, HartreeFock(DirectJK()))
    S, D = overlap(bs), dipole(bs)
    Sh = sqrt(S)
    v(A) = view(A, axes(A)...)
    off(A) = OffsetArray(copy(A), -3, 2)
    qm, ql, qd, μ = population(Mulliken(), r, S, bs, mol), population(Lowdin(), r, Sh, bs, mol),
        population(OracleDDAPC(), r, bs, mol), dipole_moment(r, D, mol)
    for w in (v, off)
        @test population(Mulliken(), r, w(S), bs, mol) == qm
        @test population(Lowdin(), r, w(Sh), bs, mol) == ql
        @test dipole_moment(r, map(w, D), mol) == μ
    end
    mo = Molecule(OffsetArray(copy(mol.atoms), -2))
    bo = build_basis(mo, "6-31g")
    @test [s.atom for s in bo.shells] == [s.atom - 2 for s in bs.shells]
    @test population(Mulliken(), r, S, bo, mo) == qm
    @test population(Lowdin(), r, Sh, bo, mo) == ql
    @test population(OracleDDAPC(), r, bo, mo) == qd
    @test dipole_moment(r, D, mo) == μ
end

# Float32: the Float64 result rounded to Float32 on the Float32 basis, against the Float64 values.
# Mulliken, class (b): with K = 6 the longest contraction, each S entry is within 8 eps32 K² max|S| of
# the Float64 one ("one-electron: Float32"), each P entry within eps32 |P| of its rounding, and the
# n-term diagonal products and the atom sums add 2n eps32 Σ_{μ∈A}(|P||S|)_μμ and eps32 (Z_A + pop_A).
# Löwdin (S½ from the Float32 orthogonalizer), OracleDDAPC and the dipole, class (c): measured
# 4.9e-6, 3.1e-6 and 3.9e-7 at most; the tolerances are 20 times those.
@testitem "population: Float32" setup = [Fixtures] begin
    using QuantumEngine.SCF: run_scf, RestrictedReference, HartreeFock, DirectJK, SCFResult, EnergyComponents,
        IterationRecord, population, Mulliken, Lowdin, OracleDDAPC, dipole_moment, EigenWorkspace,
        lowdin_orthogonalizer!
    using QuantumEngine.Integrals: overlap, dipole, SVector
    using QuantumEngine.Basis: ao_range
    mol = Fixtures.water()
    bs, bs32 = build_basis(mol, "6-31g"), build_basis(mol, "6-31g", Float32)
    r = run_scf(RestrictedReference(), mol, bs, HartreeFock(DirectJK()))
    f(t) = map(x -> Float32.(x), t)
    ec = r.energy_components
    r32 = SCFResult(
        RestrictedReference(), Float32(r.energy), r.iterations, f(r.density), f(r.fock), f(r.mo_coefficients),
        f(r.mo_energies), f(r.occupations), 5, 5,
        EnergyComponents{Float32}((Float32(getfield(ec, k)) for k in fieldnames(typeof(ec)))...), IterationRecord{Float32}[],
    )
    S, S32 = overlap(bs), overlap(bs32)
    n, u = bs.nao, eps(Float32)
    sh(A::Matrix{T}) where {T} = (X = zeros(T, n, n); H = zeros(T, n, n); lowdin_orthogonalizer!(X, H, A, EigenWorkspace{T}(n)); H)
    P = r.density[1]
    q, q32 = population(Mulliken(), r, S, bs, mol), population(Mulliken(), r32, S32, bs32, mol)
    @test q32 isa Vector{Float32}
    perao = vec(sum(abs.(P); dims = 1)) .* (8 * u * 36 * maximum(abs, S)) .+ u .* [(abs.(P) * abs.(S))[k, k] for k in 1:n] .+
        2n * u .* [(abs.(P) * abs.(S))[k, k] for k in 1:n]
    pop = [sum((P * S)[μ, μ] for s in bs.shells if s.atom == a for μ in ao_range(s)) for a in 1:3]
    bound = [sum(perao[μ] for s in bs.shells if s.atom == a for μ in ao_range(s)) for a in 1:3] .+
        u .* ([8.0, 1.0, 1.0] .+ abs.(pop))
    println("population: Float32 Mulliken − Float64 $(q32 .- q), bound $(bound)")
    @test all(abs.(q32 .- q) .<= bound)
    dl = population(Lowdin(), r32, sh(S32), bs32, mol) .- population(Lowdin(), r, sh(S), bs, mol)
    qd32 = population(OracleDDAPC(), r32, bs32, mol)
    @test qd32 isa Vector{Float32}
    dd = qd32 .- population(OracleDDAPC(), r, bs, mol)
    μ32 = dipole_moment(r32, dipole(bs32), mol)
    @test μ32 isa SVector{3, Float32}
    dμ = μ32 .- dipole_moment(r, dipole(bs), mol)
    println("population: Float32 − Float64: Löwdin $(dl), OracleDDAPC $(dd), dipole $(dμ)")
    @test maximum(abs, dl) <= 20 * 4.9e-6
    @test maximum(abs, dd) <= 20 * 3.1e-6
    @test maximum(abs, dμ) <= 20 * 3.9e-7
end

@testitem "population: errors" setup = [Fixtures] begin
    using QuantumEngine.SCF: run_scf, RestrictedReference, HartreeFock, DirectJK, SCFResult, population, Mulliken,
        Lowdin, OracleDDAPC, dipole_moment
    using QuantumEngine.Integrals: overlap, dipole
    using QuantumEngine: NumericalError
    mol = Fixtures.water()
    bs = build_basis(mol, "6-31g")
    r = run_scf(RestrictedReference(), mol, bs, HartreeFock(DirectJK()))
    S, D = overlap(bs), dipole(bs)
    @test_throws "scf: population needs S of size 13 × 13, got 3 × 3" population(Mulliken(), r, zeros(3, 3), bs, mol)
    @test_throws "scf: population needs Shalf of size 13 × 13, got 13 × 12" population(Lowdin(), r, S[:, 1:12], bs, mol)
    @test_throws "scf: population needs a result on 7 basis functions, got 13" population(
        OracleDDAPC(), r, build_basis(mol, "sto-3g"), mol
    )
    two = Molecule(mol.atoms[1:2])
    @test_throws DimensionMismatch population(Mulliken(), r, S, bs, two)
    @test_throws "scf: population: shell 8 lies on atom 3, which the molecule does not have" population(
        Mulliken(), r, S, bs, two
    )
    @test_throws "scf: dipole_moment needs dipole matrices of size 13 × 13, got 12 × 13" dipole_moment(
        r, (D[1], D[2][1:12, :], D[3]), mol
    )
    bad = copy(S)
    bad[2, 3] = NaN
    @test_throws NumericalError population(Mulliken(), r, bad, bs, mol)
    @test_throws "the Mulliken charges are not finite" population(Mulliken(), r, bad, bs, mol)
    @test_throws "the Löwdin charges are not finite" population(Lowdin(), r, bad, bs, mol)
    @test_throws "the dipole moment is not finite" dipole_moment(r, (D[1], D[2], bad), mol)
    P = copy(r.density[1])
    P[1, 1] = Inf
    rbad = SCFResult(
        r.reference, r.energy, r.iterations, (P,), r.fock, r.mo_coefficients, r.mo_energies, r.occupations,
        r.n_alpha, r.n_beta, r.energy_components, r.history,
    )
    @test_throws "the DDAPC charges are not finite" population(OracleDDAPC(), rbad, bs, mol)
end

# The radius table of `OracleDDAPC` against the oracle's `get_vdw_radius` (`population.rs:258-267`),
# written out from the oracle's source, each divided by `BOHR_TO_ANGSTROM` = 0.529177210903, the
# same Float64 operations, so `==`; an element the table does not list takes 1.80 Å. Then FCN/STO-3G:
# the charges sum to the molecular charge within the class (b) bound of "population: charge sums" (the
# trace bound t, the diagonal products' rounding and the LU residual of the constraint row).
@testitem "population: ddapc radii" begin
    using QuantumEngine.SCF: _ddapc_radius, population, OracleDDAPC, run_scf, RestrictedReference, HartreeFock,
        DirectJK, SCFOptions, _ddapc_system
    using QuantumEngine.Integrals: overlap
    using QuantumEngine.Units: ANGSTROM_TO_BOHR
    using LinearAlgebra: cond, lu
    oracle = Dict(
        1 => 1.2, 2 => 1.4, 3 => 1.82, 4 => 1.53, 5 => 1.92, 6 => 1.7, 7 => 1.55, 8 => 1.52, 9 => 1.47, 10 => 1.54,
        11 => 2.27, 12 => 1.73, 13 => 1.84, 14 => 2.1, 15 => 1.8, 16 => 1.8, 17 => 1.75, 18 => 1.88,
        19 => 2.75, 20 => 2.31, 26 => 2.0, 29 => 1.4, 30 => 1.39, 35 => 1.85, 36 => 2.02,
    )
    bad_radius = [Z for Z in 1:118 if _ddapc_radius(Float64, Z) != get(oracle, Z, 1.8) / 0.529177210903]
    @test isempty(bad_radius)
    @test _ddapc_radius(Float32, 6) == 1.7f0 / Float32(0.529177210903)
    mol = Molecule([Atom("F", [0.0, 0.0, -1.26] .* ANGSTROM_TO_BOHR), Atom("C", [0.0, 0.0, 0.0]), Atom("N", [0.0, 0.0, 1.16] .* ANGSTROM_TO_BOHR)])
    bs = build_basis(mol, "sto-3g")
    r = run_scf(RestrictedReference(), mol, bs, HartreeFock(DirectJK()); options = SCFOptions(energy_tol = 1.0e-10))
    S, P = overlap(bs), r.density[1]
    n, N, u, na = bs.nao, 22, eps(Float64), 3
    q = population(OracleDDAPC(), r, bs, mol)
    K, b = _ddapc_system(P, bs, mol)
    F = lu(K)
    m = na + 1
    t = N * n * u * cond(S) + n * u * sum(abs.(P) .* abs.(S))
    bound = t + n * u * sum(abs.(P) .* abs.(S)) +
        3m * u / (1 - 3m * u) * (F.P' * (abs.(F.L) * (abs.(F.U) * abs.(K \ b))))[m]
    println("population: FCN OracleDDAPC charges $(q), sum $(sum(q)), bound $(bound)")
    @test abs(sum(q)) <= bound
end

# The dipole about another origin O, on the water cation (UHF/STO-3G, net charge Q = ΣZ − tr(P S) ≈ 1):
# with the integrals and the nuclei both taken about O, μ(O) = μ(0) − Q O. Q is 1 within the trace
# bound of "rhf: invariants", N n u κ + n u Σ|P||S| with N = 9 electrons. Class (b), per axis k: the
# integrals obey D_k(O) = D_k(0) − O_k S only to their rounding, so the test adds Σ_ij |P_ij| |D_k(O) −
# D_k(0) + O_k S|_ij as evaluated, plus the rounding of the two dipoles, n² u Σ|P|(|D_k(0)| + |D_k(O)|)
# + 2u Σ_A Z_A (|R_A,k| + |O_k|), and of Q O_k, n u |O_k| Σ|P||S| + u |Q O_k|. Without the keyword the
# nuclei are taken about 0 and the electrons about O, and the result exceeds μ(O) by ΣZ O = 10 O.
@testitem "population: dipole origin" setup = [Fixtures] begin
    using QuantumEngine.SCF: run_scf, UnrestrictedReference, HartreeFock, DirectJK, SCFOptions, dipole_moment
    using QuantumEngine.Integrals: dipole, overlap, SVector
    using LinearAlgebra: cond
    mol = Molecule(Fixtures.water().atoms; charge = 1, multiplicity = 2)
    bs = build_basis(mol, "sto-3g")
    r = run_scf(UnrestrictedReference(), mol, bs, HartreeFock(DirectJK()))
    P = r.density[1] + r.density[2]
    S = overlap(bs)
    n, u = bs.nao, eps(Float64)
    O = SVector(0.7, -1.3, 2.1)
    D0, DO = dipole(bs), dipole(bs; origin = O)
    Q = 10 - sum(P .* S)
    μ0, μO = dipole_moment(r, D0, mol), dipole_moment(r, DO, mol; origin = O)
    @test dipole_moment(r, D0, mol; origin = zero(O)) == μ0
    nuc(k) = sum(a.Z * (abs(a.position[k]) + abs(O[k])) for a in mol.atoms)
    b = [
        sum(abs.(P) .* abs.(DO[k] .- D0[k] .+ O[k] .* S)) + n^2 * u * sum(abs.(P) .* (abs.(D0[k]) .+ abs.(DO[k]))) +
            2u * nuc(k) + n * u * abs(O[k]) * sum(abs.(P) .* abs.(S)) + u * abs(Q * O[k]) for k in 1:3
    ]
    println("population: cation dipole about 0 $(μ0), about O $(μO), Q = $(Q), bound $(b)")
    @test abs(Q - 1) <= 9 * n * u * cond(S) + n * u * sum(abs.(P) .* abs.(S))
    @test all(abs.(μO .- (μ0 .- Q .* O)) .<= b)
    @test all(abs.(dipole_moment(r, DO, mol) .- μO .- 10 .* O) .<= b)
end

# Blöchl's charges (`Bloechl`, `DDAPC`): the charges of water in a box.

@testitem "bloechl: water" setup = [Fixtures] begin
    using QuantumEngine.SCF: run_scf, RestrictedReference, HartreeFock, DirectJK, SCFOptions, population, Bloechl, DDAPC
    using QuantumEngine.Integrals: SVector
    mol = Fixtures.water()
    bs = build_basis(mol, "6-31g")
    r = run_scf(RestrictedReference(), mol, bs, HartreeFock(DirectJK()); options = SCFOptions(energy_tol = 1.0e-10))
    L = 20.0
    q = population(Bloechl(L), r, bs, mol)
    println("bloechl: water charges $(q), sum $(sum(q))")
    @test q isa Vector{Float64}
    @test DDAPC === Bloechl
    @test abs(sum(q)) <= 20 * 6.5e-15
    @test q[2] ≈ q[3] atol = 20 * 2.3e-12
    # Translation: the phases of the density and of every Gaussian move together, so any shift (a
    # lattice vector or not) leaves the fit unchanged.
    for shift in (SVector(L, 0.0, 0.0), SVector(3.3, -7.1, 0.4))
        m2 = Molecule([Atom(a.symbol, collect(a.position) .+ shift) for a in mol.atoms])
        q2 = population(Bloechl(L), r, build_basis(m2, "6-31g"), m2)
        println("bloechl: shift $(shift) changes the charges by $(q2 .- q)")
        @test maximum(abs, q2 .- q) <= 20 * 2.3e-12
    end
    # A different box (cubic as a number or as a vector) of the same cube gives the same charges.
    @test population(Bloechl(SVector(L, L, L)), r, bs, mol) == q
    # Defaults: CP2K's FORCE_EVAL/DFT/DENSITY_FITTING.
    b = Bloechl(L)
    @test (b.gcut, b.min_radius, b.pfactor, b.num_gauss) == (sqrt(6.0), 0.5, 1.5, 3)
end

# A single atom: the charges of its Gaussians sum to the atom's charge, so the fit returns it.
@testitem "bloechl: single atom" setup = [Fixtures] begin
    using QuantumEngine.SCF: run_scf, RestrictedReference, HartreeFock, DirectJK, SCFOptions, population, Bloechl
    mol = Molecule([Atom("He", [0.4, 0.2, -0.1])])
    bs = build_basis(mol, "6-31g")
    r = run_scf(RestrictedReference(), mol, bs, HartreeFock(DirectJK()); options = SCFOptions(energy_tol = 1.0e-10))
    q = population(Bloechl(12.0), r, bs, mol)
    println("bloechl: He charge $(q)")
    @test only(q) ≈ 0 atol = 20 * 1.0e-14
end

# Float32 on the Float32 basis with the Float64 density rounded, against the Float64 charges: class (c),
# measured 1.7e-6 at most; the tolerance is 20 times that. Axes: an offset-indexed atom list gives the same charges.
@testitem "bloechl: Float32 and axes" setup = [Fixtures] begin
    using QuantumEngine.SCF: run_scf, RestrictedReference, HartreeFock, DirectJK, SCFResult, EnergyComponents,
        IterationRecord, population, Bloechl
    using OffsetArrays: OffsetArray
    mol = Fixtures.water()
    bs, bs32 = build_basis(mol, "6-31g"), build_basis(mol, "6-31g", Float32)
    r = run_scf(RestrictedReference(), mol, bs, HartreeFock(DirectJK()))
    f(t) = map(x -> Float32.(x), t)
    ec = r.energy_components
    r32 = SCFResult(
        RestrictedReference(), Float32(r.energy), r.iterations, f(r.density), f(r.fock), f(r.mo_coefficients),
        f(r.mo_energies), f(r.occupations), 5, 5,
        EnergyComponents{Float32}((Float32(getfield(ec, k)) for k in fieldnames(typeof(ec)))...), IterationRecord{Float32}[],
    )
    q, q32 = population(Bloechl(20.0), r, bs, mol), population(Bloechl(20.0f0), r32, bs32, mol)
    @test q32 isa Vector{Float32}
    println("bloechl: Float32 − Float64 $(q32 .- q)")
    @test maximum(abs, q32 .- q) <= 20 * 1.7e-6
    mo = Molecule(OffsetArray(copy(mol.atoms), -2))
    @test population(Bloechl(20.0), r, build_basis(mo, "6-31g"), mo) == q
end

@testitem "bloechl: errors" setup = [Fixtures] begin
    using QuantumEngine.SCF: run_scf, RestrictedReference, HartreeFock, DirectJK, population, Bloechl
    using QuantumEngine: NumericalError
    @test_throws "scf: Bloechl needs a finite positive cell edge, got -1.0" Bloechl(-1.0)
    @test_throws "scf: Bloechl needs a finite positive gcut, got 0.0" Bloechl(10.0; gcut = 0.0)
    @test_throws "scf: Bloechl needs a finite positive min_radius, got NaN" Bloechl(10.0; min_radius = NaN)
    @test_throws "scf: Bloechl needs a finite positive pfactor, got Inf" Bloechl(10.0; pfactor = Inf)
    @test_throws "scf: Bloechl needs num_gauss ≥ 1, got 0" Bloechl(10.0; num_gauss = 0)
    mol = Fixtures.water()
    bs = build_basis(mol, "6-31g")
    r = run_scf(RestrictedReference(), mol, bs, HartreeFock(DirectJK()))
    # A cell too small for any wave vector below the cutoff leaves nothing to fit.
    @test_throws "the Blöchl fit is singular: 0 wave vectors for 9 Gaussians" population(Bloechl(1.0), r, bs, mol)
    @test_throws DimensionMismatch population(Bloechl(10.0), r, build_basis(mol, "sto-3g"), mol)
end

# Type constructors are not swept.
@testitem "bloechl: constructors hold the StrictMode policy" tags = [:checks] begin
    using StrictModeTest: test_signatures
    using QuantumEngine.SCF: Bloechl
    using QuantumEngine.Integrals: SVector
    sigs = Any[]
    for T in (Float64, Float32)
        V3 = SVector{3, T}
        push!(sigs, (Bloechl{T}, (V3, T, T, T, Int)), (Bloechl{T}, (Float64,)), (Bloechl, (Float64,)), (Bloechl{T}, (V3,)), (Bloechl, (V3,)))
    end
    @test (test_signatures(sigs; guarantees = (:typestable, :noboxing)); true)
end

# The cube reader and the propagation of the cube's printed digits through the fit
# (`test/reference/cp2k/reduce_cubes.jl`), on a synthetic density of two Gaussians in a 12 × 13 × 14 bohr cell
# sampled on 24 × 26 × 28 points and printed to 5 significant digits as CP2K does. Gaussian densities
# exp(−a |r − R|²) transform to (π/a)^(3/2) exp(−G²/4a) exp(−i G·R); the sampled transform differs from it by
# the rounding of the printed digits (bounded by `rounding_bound`) and by aliasing (below 1e-30 here). The
# fit's change under the rounding stays within the stated worst case `charge_error(...).bound`.
@testitem "bloechl: cube reader" begin
    using QuantumEngine.SCF: _bloechl_fit
    using QuantumEngine.Integrals: SVector
    using Printf: @sprintf
    include(joinpath(@__DIR__, "reference", "cp2k", "reduce_cubes.jl"))
    using .CubeReduce: read_cube, transform, half_lattice, full_lattice, charge_error, rounding
    L = SVector(12.0, 13.0, 14.0)
    N = (24, 26, 28)
    R = [SVector(5.0, 6.0, 7.0), SVector(6.3, 6.4, 7.9)]
    a = (1.3, 2.0)
    ρ(r) = sum(2 * exp(-a[k] * sum(abs2, r - R[k])) * (k == 1 ? 1.0 : -0.5) for k in 1:2)
    f = [ρ(SVector((i - 1) * L[1] / N[1], (j - 1) * L[2] / N[2], (k - 1) * L[3] / N[3])) for i in 1:N[1], j in 1:N[2], k in 1:N[3]]
    # CP2K's format: 0.xxxxxE±ee, six values per line, z fastest.
    fmt(x) = iszero(x) ? "0.00000E+00" : (e = ceil(Int, log10(abs(x))); @sprintf("%.5fE%+03d", x / 10.0^e, e))
    io = IOBuffer()
    println(io, "title\ndensity")
    println(io, "    2    0.000000    0.000000    0.000000")
    for d in 1:3
        v = ntuple(e -> e == d ? L[d] / N[d] : 0.0, 3)
        println(io, @sprintf("%5d %11.6f %11.6f %11.6f", N[d], v...))
    end
    for k in 1:2
        println(io, @sprintf("%5d %11.6f %11.6f %11.6f %11.6f", 1, 0.0, R[k]...))
    end
    vals = [f[i, j, k] for k in 1:N[3], j in 1:N[2], i in 1:N[1]]
    for chunk in Iterators.partition(vals, 6)
        println(io, join(("  " * fmt(x) for x in chunk)))
    end
    cube = read_cube(seekstart(io))
    @test cube.N == SVector(N...)
    @test cube.positions == R
    @test maximum(abs, cube.data .- f) <= maximum(rounding, f)
    @test all(abs.(cube.data .- f) .<= rounding.(f))
    ns = half_lattice(L, 2.0)
    g = transform(cube.data, L, ns)
    h3 = prod(L) / prod(N)
    ε = h3 * sum(rounding, f)
    analytic(G) = sum((k == 1 ? 2.0 : -1.0) * (π / a[k])^1.5 * exp(-sum(abs2, G) / 4a[k]) * cis(-sum(G .* R[k])) for k in 1:2)
    dev = maximum(abs(g[k] - analytic(2π .* SVector(ns[k] ./ L...))) for k in eachindex(ns))
    println("bloechl: cube transform off by $(dev), rounding bound $(ε)")
    @test dev <= ε
    # The fit of the analytic transforms against the fit of the rounded cube moves each charge by no more than the bound.
    pos = [SVector(5.0, 6.0, 7.0), SVector(6.3, 6.4, 7.9), SVector(4.0, 5.0, 6.0)]
    G = full_lattice(L, ns)
    gfull = vcat([[gk, conj(gk)] for gk in g]...)
    exact = [analytic(Gk) for Gk in G]
    radii = [0.5, 0.75, 1.125]
    q = _bloechl_fit(G, ComplexF64.(gfull), pos, radii, 0.0, 2.0)
    q0 = _bloechl_fit(G, ComplexF64.(exact), pos, radii, 0.0, 2.0)
    err = charge_error(cube.data, L, ns, pos, 2.0)
    println("bloechl: fit moved by $(q .- q0), bound $(err.bound), rms $(err.rms)")
    @test all(abs.(q .- q0) .<= err.bound)
    @test all(err.rms .<= err.bound)
end

# The functions of the reducer that do not call FFTL are type-stable and unboxed.
@testitem "bloechl: reducer signatures" tags = [:checks] begin
    using StrictModeTest: test_signatures
    include(joinpath(@__DIR__, "reference", "cp2k", "reduce_cubes.jl"))
    using .CubeReduce: read_cube, half_lattice, full_lattice, rounding, samples, charge_spectra, charge_bounds
    using QuantumEngine.Integrals: SVector
    V, I3 = SVector{3, Float64}, Vector{SVector{3, Int}}
    sigs = [
        (read_cube, (IOBuffer,)), (samples, (Array{ComplexF64, 3}, V, I3)), (half_lattice, (V, Float64)),
        (full_lattice, (V, I3)), (rounding, (Float64,)),
        (charge_spectra, (V, I3, Vector{V}, Float64, NTuple{3, Int})),
        (charge_bounds, (Array{Float64, 3}, Array{Float64, 3})),
    ]
    @test (test_signatures(sigs; guarantees = (:typestable, :noboxing)); true)
end

# CP2K 2025.1's DDAPC charges of water (GPW, GTH-PADE pseudopotentials, DZVP-MOLOPT-GTH, a 20 bohr isolated cell,
# `test/reference/cp2k/gpw_water.inp`) from the density CP2K printed on its real-space grid, 120³ points.
# CP2K's `FIT_CHARGE` fits "FULL DENSITY": the total charge density, the valence electrons plus the
# charge-balanced Gaussian cores (the manual's description of `TOT_DENSITY_CUBE`: "the combined density of the
# valence electrons and charge-balanced core"), whose sum is the net charge (the printed charges sum to 0.000000,
# not to the six valence electrons). The cube holds that sum, positive where the electrons dominate; the charge
# density is its negative. `reduce_cubes.jl` took its transform on the cell's reciprocal lattice
# (`gpw_water_density_g.toml`), and `_bloechl_fit` fits it with CP2K's `GCUT`, radii and cell.
# The charges agree to the rounding of the cube's printed digits (5 significant digits): each charge's difference is
# bounded by `charge_rounding_bound`, the worst case of that rounding through the fit operator
# (`charge_error` in `reduce_cubes.jl`), plus 5e-7 for CP2K's printed 6 decimals. Measured differences
# are -8.0e-6 and 4.5e-6; the standard deviation of the rounding is 6.2e-6 and 3.2e-6.
@testitem "bloechl: CP2K GPW density" setup = [Fixtures] begin
    using QuantumEngine.SCF: Bloechl, _bloechl_fit, _reciprocal_vectors
    using QuantumEngine.Integrals: SVector
    using TOML
    ref = TOML.parsefile(joinpath(@__DIR__, "reference", "cp2k", "gpw_water_density_g.toml"))
    L = SVector{3, Float64}(ref["total"]["cell"])
    gcut = ref["gcut"]
    ns = ref["n"]
    G = SVector{3, Float64}[]
    for n in ns, s in (1, -1)
        push!(G, 2π * SVector(s * n[1] / L[1], s * n[2] / L[2], s * n[3] / L[3]))
    end
    # The stored half-space is the lattice below `gcut`: the same wave vectors the fit's own lattice has.
    full = _reciprocal_vectors(L, gcut)
    @test length(G) == length(full)
    @test sort(map(g -> round.(g; digits = 9), G)) == sort(map(g -> round.(g; digits = 9), full))
    # CP2K's defaults are the fit's defaults.
    b = Bloechl(L; gcut)
    radii = [b.min_radius * b.pfactor^(k - 1) for k in 1:(b.num_gauss)]
    pos = [SVector{3, Float64}(p) for p in ref["total"]["positions"]]
    function charge_density(key, sign)
        out = ComplexF64[]
        for k in eachindex(ns)
            v = sign * complex(ref[key]["re"][k], ref[key]["im"][k])
            push!(out, v, conj(v))
        end
        return out
    end
    q = _bloechl_fit(G, charge_density("total", -1), pos, radii, 0.0, gcut)
    cp2k = [-0.633455, 0.316727, 0.316727]
    bound = Float64.(ref["total"]["charge_rounding_bound"])
    rms = Float64.(ref["total"]["charge_rounding_rms"])
    println("bloechl: CP2K GPW charges $(cp2k), ours $(q), difference $(q .- cp2k), rounding bound $(bound), rms $(rms)")
    @test abs(sum(q)) <= 1.0e-12
    @test all(abs.(q .- cp2k) .<= bound .+ 5.0e-7)
    # The electrons and the Gaussian cores separately: the core of an ion Z with exponent α = 1 / 2 r_loc²
    # (the "Gaussian exponent of the core charge distribution" CP2K prints: 8.154466 for O and 12.5 for H) transforms
    # to Z exp(−G²/4α) exp(−i G·R), and electrons minus cores equal the total cube within the cubes' rounding.
    α = [1 / (2 * 0.24762086^2), 1 / (2 * 0.2^2), 1 / (2 * 0.2^2)]
    Z = [6, 1, 1]
    el = charge_density("electron", 1)
    tot = charge_density("total", 1)
    core(Gk) = sum(Z[a] * exp(-sum(abs2, Gk) / 4α[a]) * cis(-sum(Gk .* pos[a])) for a in 1:3)
    dev = maximum(abs(el[k] - core(G[k]) - tot[k]) for k in eachindex(G))
    ε = ref["total"]["rounding_bound"] + ref["electron"]["rounding_bound"]
    println("bloechl: electrons − cores − total off by $(dev), rounding bound $(ε)")
    @test dev <= ε
end

@testmodule ChargeForces begin
    using QuantumEngine
    using QuantumEngine.System: PointCharge
    using QuantumEngine.Integrals: PotentialWorkspace, field!
    using StaticArrays: SVector

    export with_charges, charge_forces

    "`mol` beside two point charges at general positions, outside the molecule."
    with_charges(mol) = Molecule(
        mol.atoms; mol.charge, mol.multiplicity,
        point_charges = [PointCharge(0.7, SVector(3.1, -1.2, 2.3)), PointCharge(-0.4, SVector(-2.2, 2.9, -1.7))],
    )

    """
    The sum of the forces on the point charges of `mol`, `Σ_c q_c 𝓔(r_c)`, with `𝓔` the electric field of the nuclei and of the
    electrons of density `P`. The electrons' potential is minus that of `potential!`, so their field is the
    derivative along the point that `field!` gives. The forces between the charges cancel in the sum.
    """
    function charge_forces(mol, bs, P)
        X = reduce(hcat, [c.position for c in mol.point_charges])
        E = zeros(3, length(mol.point_charges))
        ws = PotentialWorkspace(bs, size(X, 2))
        field!(E, bs, P, X, ws)
        close(ws)
        return sum(enumerate(mol.point_charges)) do (i, c)
            nuclei = sum(a.Z * (c.position - a.position) / sqrt(sum(abs2, c.position - a.position))^3 for a in mol.atoms)
            c.charge * (nuclei + E[:, i])
        end
    end
end

# Moving the nuclei, the basis functions and the point charges together changes no integral, so the gradients of
# the atoms and the forces on the charges cancel, term by term, for any density: the residual holds no SCF error, only
# rounding and the screening of the integrals. Class (c): measured 2.1e-15 for water RHF, 4.1e-14 for PBE, whose grid moves
# with the atoms, and 2.8e-15 for OH UHF, bounded by 1e-10, the accuracy asked of a gradient beside charges. Without the forces on the charges
# the sum is far from zero.
@testitem "charges: gradient sum rule" setup = [Fixtures, TwoElectron, HFGrad, ChargeForces] begin
    mol = with_charges(Fixtures.water())
    scf, b, bs = HFGrad.run_hf(mol, :direct; basis = "sto-3g")
    G = vec(sum(QuantumEngine.Gradients.gradient(mol, bs, scf, b).total; dims = 2))
    F = charge_forces(mol, bs, scf.density[1])
    println("charges: Σ G_A = $(G), Σ q 𝓔 = $(F), largest residual $(maximum(abs, G - F))")
    @test maximum(abs, F) > 1.0e-3
    @test maximum(abs, G - F) <= 1.0e-10
end

@testitem "charges: gradient sum rule, PBE and UHF" tags = [:checks] setup = [Fixtures, TwoElectron, HFGrad, KSGrad, ChargeForces] begin
    water, oh = with_charges(Fixtures.water()), with_charges(Fixtures.oh_radical())
    pbe = KSGrad.run_ks(water, :pbe, :direct; basis = "sto-3g")
    uhf = HFGrad.run_hf(oh, :direct; basis = "sto-3g", ref = QuantumEngine.SCF.UnrestrictedReference())
    for (name, mol, (scf, b, bs)) in (("PBE water", water, pbe), ("UHF OH", oh, uhf))
        G = vec(sum(QuantumEngine.Gradients.gradient(mol, bs, scf, b).total; dims = 2))
        F = charge_forces(mol, bs, sum(scf.density))
        println("charges: $(name), Σ G_A = $(G), Σ q 𝓔 = $(F), largest residual $(maximum(abs, G - F))")
        @test maximum(abs, F) > 1.0e-3
        @test maximum(abs, G - F) <= 1.0e-10
    end
end
