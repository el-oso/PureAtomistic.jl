# The options, tolerance floors and result types of `SCF`: the defaults and their inference, the
# validation messages, the floors, and the shape of a result.

@testitem "scf options: defaults infer" begin
    using QuantumEngine.SCF: SCFOptions
    @test (@inferred SCFOptions()) isa SCFOptions{Float64}
    @test (@inferred SCFOptions(energy_tol = 1.0e-8)) isa SCFOptions{Float64}
    @test (@inferred SCFOptions{Float32}()) isa SCFOptions{Float32}
    @test fieldcount(SCFOptions{Float64}) == 22
    @test fieldnames(SCFOptions{Float64}) == (
        :max_iterations, :energy_tol, :commutator_tol, :density_tol, :auto_tolerances, :converge_all,
        :diis, :diis_subspace, :diis_start, :damping, :level_shift, :auto_stabilize, :robust,
        :diis_reset_threshold, :beta_break, :smearing, :smearing_width, :nworkers, :memory_limit_bytes,
        :lenient, :rohf_canonicalization, :newton_below,
    )
    o = SCFOptions()
    @test o.newton_below === 0.0
    @test o.energy_tol == 1.0e-6
    @test o.commutator_tol == 1.0e-5
    @test o.density_tol == 1.0e-5
    @test o.diis_reset_threshold == 0.1
    @test o.auto_tolerances == false
    @test (o.max_iterations, o.converge_all, o.diis, o.diis_subspace, o.diis_start) == (50, true, :cdiis, 6, (3, 2))
    @test (o.damping, o.level_shift, o.auto_stabilize, o.robust, o.beta_break) == (0, 0, true, false, 0.99)
    @test (o.smearing, o.smearing_width, o.nworkers, o.memory_limit_bytes, o.lenient) == (:none, 0, 1, 512_000_000, false)
    @test o.rohf_canonicalization === (0.5, 0.5, 0.5)
    @test SCFOptions{Float32}().rohf_canonicalization === (0.5f0, 0.5f0, 0.5f0)
    o8 = SCFOptions(energy_tol = 1.0e-8)
    @test o8.commutator_tol == 1.0e-6
    @test o8.density_tol == 1.0e-7
    # At the caps: an energy_tol of 1e-7 gives commutator_tol = 1e-5, 1e-6 gives density_tol = 1e-5.
    @test SCFOptions(energy_tol = 1.0e-7).commutator_tol == 1.0e-5
    @test SCFOptions(energy_tol = 1.0e-6).density_tol == 1.0e-5
    @test SCFOptions(energy_tol = 1.0e-7).density_tol == 1.0e-6
    @test SCFOptions{Float32}().auto_tolerances == true
    o32 = SCFOptions{Float32}(energy_tol = 1.0f-4, commutator_tol = 1.0f-3, density_tol = 1.0f-3)
    @test o32.auto_tolerances == false
    @test (o32.energy_tol, o32.commutator_tol, o32.density_tol) === (1.0f-4, 1.0f-3, 1.0f-3)
    # The value types of the fields follow T.
    @test SCFOptions{Float32}(damping = 0.5).damping === 0.5f0
    # `:ediis` and `:adiis` build an inspectable value.
    @test SCFOptions(diis = :ediis).diis === :ediis
    @test SCFOptions(diis = :adiis).diis === :adiis
    @test SCFOptions(smearing = :gaussian, smearing_width = 0.01).smearing === :gaussian
end

# Every keyword set to a distinct non-default value lands in its own field.
@testitem "scf options: every keyword reaches its field" begin
    using QuantumEngine.SCF: SCFOptions
    given = (
        max_iterations = 7, energy_tol = 2.0e-7, commutator_tol = 3.0e-6, density_tol = 4.0e-6,
        converge_all = false, diis = :none, diis_subspace = 9, diis_start = (5, 4), damping = 0.25,
        level_shift = 0.5, auto_stabilize = false, robust = true, diis_reset_threshold = 0.05,
        beta_break = 0.75, smearing = :fermi_dirac, smearing_width = 0.01, nworkers = 3,
        memory_limit_bytes = 1234, lenient = true, rohf_canonicalization = (-0.5, 0.25, 1.5),
        newton_below = 0.01,
    )
    o = SCFOptions(; given...)
    expected = merge(given, (auto_tolerances = false,))
    bad_field = [f for f in fieldnames(SCFOptions{Float64}) if getfield(o, f) !== getfield(expected, f)]
    @test isempty(bad_field)
    @test length(expected) == fieldcount(SCFOptions{Float64})
end

@testitem "scf options: errors" begin
    using QuantumEngine.SCF: SCFOptions
    tols32 = (energy_tol = 1.0f-4, commutator_tol = 1.0f-3, density_tol = 1.0f-3)
    @test_throws "scf: energy_tol must be positive, got -1.0" SCFOptions(energy_tol = -1.0)
    @test_throws "scf: energy_tol must be positive, got -1.0" SCFOptions{Float32}(; tols32..., energy_tol = -1.0f0)
    @test_throws "scf: commutator_tol must be positive, got 0.0" SCFOptions(commutator_tol = 0.0)
    @test_throws "scf: density_tol must be positive, got NaN" SCFOptions{Float32}(; tols32..., density_tol = NaN32)
    @test_throws "scf: max_iterations must be ≥ 1, got 0" SCFOptions(max_iterations = 0)
    @test_throws "scf: max_iterations must be ≥ 1, got 0" SCFOptions{Float32}(max_iterations = 0)
    @test_throws "scf: damping must be in [0, 1), got 1.0" SCFOptions(damping = 1.0)
    @test_throws "scf: damping must be in [0, 1), got 1.0" SCFOptions{Float32}(damping = 1.0f0)
    @test_throws "scf: damping must be in [0, 1), got -0.5" SCFOptions(damping = -0.5)
    @test_throws "scf: level_shift must be ≥ 0, got -0.5" SCFOptions(level_shift = -0.5)
    @test_throws "scf: diis_subspace must be ≥ 2, got 1" SCFOptions(diis_subspace = 1)
    @test_throws "scf: diis_subspace must be ≥ 2, got 1" SCFOptions{Float32}(diis_subspace = 1)
    @test_throws "scf: diis_start entries must be ≥ 0, got (3, -1)" SCFOptions(diis_start = (3, -1))
    @test_throws "scf: diis_start entries must be ≥ 0, got (-1, 2)" SCFOptions(diis_start = (-1, 2))
    @test_throws "scf: diis_reset_threshold must be positive, got 0.0" SCFOptions(diis_reset_threshold = 0)
    @test_throws "scf: diis_reset_threshold must be positive, got 0.0" SCFOptions{Float32}(diis_reset_threshold = 0.0f0)
    @test_throws "scf: smearing_width must be ≥ 0, got -0.01" SCFOptions(smearing_width = -0.01)
    @test_throws "scf: smearing_width must be finite, got Inf" SCFOptions(smearing = :fermi_dirac, smearing_width = Inf)
    @test_throws "scf: smearing_width must be finite, got Inf" SCFOptions{Float32}(smearing = :gaussian, smearing_width = Inf32)
    @test_throws "scf: smearing_width must be positive when smearing = fermi_dirac" SCFOptions(smearing = :fermi_dirac)
    @test_throws "scf: smearing_width must be positive when smearing = fermi_dirac" SCFOptions{Float32}(smearing = :fermi_dirac, smearing_width = 0.0f0)
    @test_throws "scf: smearing_width must be positive when smearing = gaussian" SCFOptions(smearing = :gaussian)
    @test_throws "scf: unknown smearing method :fd (expected :none, :fermi_dirac or :gaussian)" SCFOptions(smearing = :fd)
    @test_throws "scf: unknown diis method :foo (expected :cdiis, :none, :ediis or :adiis)" SCFOptions(diis = :foo)
    @test_throws "scf: unknown diis method :foo (expected :cdiis, :none, :ediis or :adiis)" SCFOptions{Float32}(diis = :foo)
    @test_throws "scf: nworkers must be ≥ 1, got 0" SCFOptions(nworkers = 0)
    @test_throws "scf: memory_limit_bytes must be ≥ 0, got -1" SCFOptions(memory_limit_bytes = -1)
    @test_throws "scf: rohf_canonicalization must be finite, got (0.5, NaN, 0.5)" SCFOptions(rohf_canonicalization = (0.5, NaN, 0.5))
    @test_throws "scf: rohf_canonicalization must be finite, got (Inf, 0.5, 0.5)" SCFOptions{Float32}(rohf_canonicalization = (Inf32, 0.5f0, 0.5f0))
    @test_throws "scf: rohf_canonicalization must be a tuple of three numbers (A_cc, A_oo, A_vv)" SCFOptions(rohf_canonicalization = (0.5, 0.5))
    @test_throws "scf: rohf_canonicalization must be a tuple of three numbers (A_cc, A_oo, A_vv)" SCFOptions(rohf_canonicalization = [0.5, 0.5, 0.5])
    @test_throws "scf: newton_below must be finite and ≥ 0, got -0.5" SCFOptions(newton_below = -0.5)
    @test_throws "scf: newton_below must be finite and ≥ 0, got NaN" SCFOptions{Float32}(newton_below = NaN32)
    @test_throws "scf: give all three tolerances or none for Float32" SCFOptions{Float32}(energy_tol = 1.0f-4)
    @test_throws "scf: give all three tolerances or none for Float32" SCFOptions{Float32}(energy_tol = 1.0f-4, density_tol = 1.0f-3)
    @test_throws ArgumentError SCFOptions{Float32}(density_tol = 1.0f-3)
    # Only the types with tolerance floors build.
    @test_throws "scf: SCFOptions needs Float64 or Float32, which have tolerance floors, got Float16" SCFOptions{Float16}()
    @test_throws "scf: SCFOptions needs Float64 or Float32, which have tolerance floors, got BigFloat" SCFOptions{BigFloat}()
    # The positional constructor validates as the keyword one does.
    rest = (true, :cdiis, 6, (3, 2), 0, 0, true, false, 0.1, 0.99, :none, 0, 1, 512_000_000, false, (0.5, 0.5, 0.5), 0)
    @test SCFOptions{Float64}(50, 1.0e-6, 1.0e-5, 1.0e-5, false, rest...) === SCFOptions()
    @test SCFOptions{Float32}(50, 0, 0, 0, true, rest...) === SCFOptions{Float32}()
    @test_throws "scf: auto_tolerances is for types other than Float64" SCFOptions{Float64}(50, 0.0, 0.0, 0.0, true, rest...)
    @test_throws "scf: auto_tolerances stores zero tolerances" SCFOptions{Float32}(50, -1, -1, -1, true, rest...)
    @test_throws "scf: energy_tol must be positive, got -1.0" SCFOptions{Float64}(50, -1.0, 1.0e-5, 1.0e-5, false, rest...)
    @test_throws "scf: diis_subspace must be ≥ 2, got 1" SCFOptions{Float32}(50, 0, 0, 0, true, true, :cdiis, 1, rest[4:end]...)
end

@testitem "scf floors" begin
    using QuantumEngine.SCF: FLOOR_MULTIPLE, energy_floor, commutator_floor, density_floor, overlap_tol
    @test FLOOR_MULTIPLE == 10
    @test energy_floor(Float64, -76.0) == 32 * eps(Float64) * 76.0
    @test energy_floor(Float32, -76.0f0) == 8 * eps(Float32) * 76.0f0
    @test overlap_tol(Float64, 13, 3.0) == 1.0e-10
    @test overlap_tol(Float32, 13, 3.0f0) == 13 * eps(Float32) * 3.0f0
    @test overlap_tol(Float64, 13, 3.0; tol = 1.0e-6) == 1.0e-6
    @test commutator_floor(Float64, 13, 2.0, 3.0, 5.0) == 4 * 13 * eps(Float64) * 2.0 * 3.0 * 5.0
    @test commutator_floor(Float32, 13, 2.0f0, 3.0f0, 5.0f0) == 4 * 13 * eps(Float32) * 2.0f0 * 3.0f0 * 5.0f0
    @test density_floor(Float64, 13, -2.0) == 16 * 13 * eps(Float64) * 2.0
    @test density_floor(Float32, 13, 2.0f0) == 4 * 13 * eps(Float32) * 2.0f0
    for T in (Float64, Float32)
        @test (@inferred energy_floor(T, -76.0)) isa T
        @test (@inferred commutator_floor(T, 13, 2.0, 3.0, 5.0)) isa T
        @test (@inferred density_floor(T, 13, 2.0)) isa T
        @test (@inferred overlap_tol(T, 13, 3.0)) isa T
    end
end

@testitem "scf result: shape" begin
    using QuantumEngine.SCF: AbstractReference, RestrictedReference, UnrestrictedReference, RestrictedOpenReference, nspin,
        EnergyComponents, total, IterationRecord, SCFResult, SCFSummary, total_density, alpha_density, beta_density
    @test RestrictedReference() isa AbstractReference
    @test (nspin(RestrictedReference()), nspin(UnrestrictedReference())) == (1, 2)
    @test RestrictedOpenReference() isa AbstractReference
    @test (@inferred nspin(RestrictedOpenReference())) == 2
    # Field order of the energy components; the total sums them in that order.
    @test fieldnames(EnergyComponents{Float64}) == (
        :one_electron, :coulomb, :exchange, :xc, :hubbard, :vdw, :solvation, :field, :entropy, :nuclear,
    )
    ec = EnergyComponents{Float64}(1.0, 2.0, 3.0, 4.0, 5.0, 6.0, 7.0, 8.0, 9.0, 1.0e16)
    @test total(ec) === ((((((((1.0 + 2.0) + 3.0) + 4.0) + 5.0) + 6.0) + 7.0) + 8.0) + 9.0) + 1.0e16
    @test total(EnergyComponents{Float32}(ntuple(i -> Float32(i), 10)...)) === 55.0f0
    hist = [IterationRecord{Float64}(1, -1.0, -1.0, 0.1, 0.1, false)]
    n = 3
    P, Pa, Pb = [1.0 0.5 0; 0.5 2 0; 0 0 4], [1.0 0 0; 0 1 0; 0 0 0], [0.5 0 0; 0 0 0; 0 0 0.25]
    F, C, ε, occ = zeros(n, n), zeros(n, n), zeros(n), zeros(n)
    @test_throws "scf: a RestrictedReference result holds 1 matrix per field, got 2" SCFResult{RestrictedReference, 2, Float64}(
        RestrictedReference(), -1.0, 3, (Pa, Pb), (F, F), (C, C), (ε, ε), (occ, occ), 1, 1, ec, hist
    )
    @test_throws "scf: an UnrestrictedReference result holds 2 matrices per field, got 1" SCFResult{UnrestrictedReference, 1, Float64}(
        UnrestrictedReference(), -1.0, 3, (P,), (F,), (C,), (ε,), (occ,), 1, 1, ec, hist
    )
    r = SCFResult(RestrictedReference(), -1.0, 3, (P,), (F,), (C,), (ε,), (occ,), 2, 2, ec, hist)
    @test r isa SCFResult{RestrictedReference, 1, Float64}
    u = SCFResult(UnrestrictedReference(), -1.0, 3, (Pa, Pb), (F, F), (C, C), (ε, ε), (occ, occ), 2, 1, ec, hist)
    @test u isa SCFResult{UnrestrictedReference, 2, Float64}
    @test total_density(u) == Pa + Pb
    @test alpha_density(u) == Pa
    @test beta_density(u) == Pb
    @test total_density(r) == P
    @test alpha_density(r) == P / 2
    @test beta_density(r) == P / 2
    # Each accessor returns a new matrix, so changing it leaves the result as it was.
    alpha_density(u)[1, 1] = 7
    total_density(r)[1, 1] = 7
    @test u.density[1] == Pa && r.density[1] == P
    # A result owns `Matrix` and `Vector` copies of wrapped inputs.
    rv = SCFResult(RestrictedReference(), -1.0, 3, (view(P, :, :),), (F,), (C,), (view(ε, :),), (occ,), 2, 2, ec, hist)
    @test rv.density[1] isa Matrix{Float64} && rv.density[1] == P
    @test rv.mo_energies[1] isa Vector{Float64}
    # Arrays with offset axes, or of another element type than T, are refused.
    using OffsetArrays: OffsetArray
    Po = OffsetArray(P, 0:2, 0:2)
    @test_throws "scf: SCFResult density must have 1-based axes" SCFResult(
        RestrictedReference(), -1.0, 3, (Po,), (F,), (C,), (ε,), (occ,), 2, 2, ec, hist
    )
    @test_throws "scf: SCFResult mo_energies must have 1-based axes" SCFResult(
        RestrictedReference(), -1.0, 3, (P,), (F,), (C,), (OffsetArray(ε, 0:2),), (occ,), 2, 2, ec, hist
    )
    ec32 = EnergyComponents{Float32}(ntuple(i -> Float32(i), 10)...)
    hist32 = IterationRecord{Float32}[]
    @test_throws "scf: SCFResult density must hold Float32 arrays, got Float64" SCFResult(
        RestrictedReference(), -1.0f0, 3, (P,), (F,), (C,), (ε,), (occ,), 2, 2, ec32, hist32
    )
    @test_throws "scf: SCFResult occupations must hold Float64 arrays, got Float32" SCFResult(
        RestrictedReference(), -1.0, 3, (P,), (F,), (C,), (ε,), (Float32.(occ),), 2, 2, ec, hist
    )
    @test_throws "scf: SCFResult fock must hold Float64 arrays, got Float32" SCFResult(
        UnrestrictedReference(), -1.0, 3, (Pa, Pb), (F, Float32.(F)), (C, C), (ε, ε), (occ, occ), 2, 1, ec, hist
    )
    @test_throws "scf: SCFResult mo_coefficients must hold Float64 arrays, got Float32" SCFResult(
        RestrictedReference(), -1.0, 3, (P,), (F,), (Float32.(C),), (ε,), (occ,), 2, 2, ec, hist
    )
    s = SCFSummary{Float64}(-1.0, 3, 2, 1, 2)
    @test (s.energy, s.iterations, s.n_alpha, s.n_beta, s.nspin, s.correlation_energy) === (-1.0, 3, 2, 1, 2, 0.0)
    @test SCFSummary{Float64}(-1.0, 3, 2, 1, 2, -0.1).correlation_energy === -0.1
end
