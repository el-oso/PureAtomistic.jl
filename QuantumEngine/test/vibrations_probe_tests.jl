# The route-B probe of `test/scans/ad_scf_probe_b.jl`: its StrictMode proofs and its Hessian and
# polar tensor against central differences of step 06's gradient at the SCF's 1e-10 mapping.
@testmodule ProbeB begin
    using QuantumEngine
    using QuantumEngine.SCF: SCFOptions, HartreeFock, PackedJK, RestrictedReference, run_scf, dipole_moment
    using QuantumEngine.Integrals: dipole
    using QuantumEngine.Gradients: Evaluator
    Base.include(@__MODULE__, joinpath(pkgdir(QuantumEngine), "test", "scans", "ad_scf_probe_b.jl"))

    const OPTIONS = SCFOptions(; energy_tol = 1.0e-10)
    const TIGHT = SCFOptions(; energy_tol = 1.0e-12, commutator_tol = 1.0e-10, density_tol = 1.0e-10, max_iterations = 300)

    scf(mol, options) = (bs = build_basis(mol, "sto-3g"); (bs, run_scf(RestrictedReference(), mol, bs, HartreeFock(PackedJK()); options)))

    """The route-B Hessian and polar tensor of `mol` (RHF/STO-3G) at the 1e-10 mapping."""
    function probe(mol)
        bs, r = scf(mol, OPTIONS)
        return ADSCFProbeB.probe_hessian_b(mol, bs, r.mo_coefficients[1], r.mo_energies[1], r.n_alpha, r.fock[1])
    end

    """The energy, gradient and dipole of `mol` (RHF/STO-3G) at `options`."""
    function evaluate(mol, options)
        E, G = Evaluator(HartreeFock(PackedJK()), "sto-3g"; scf_options = options)(mol)
        bs, r = scf(mol, options)
        return (E, G, collect(dipole_moment(r, dipole(bs), mol)))
    end

    """
        spread(mol) -> (δG, δμ)

    The noise of one evaluation in the central differences: the largest difference of the gradient
    and of the dipole at the 1e-10 mapping from their values at a tighter SCF, and at least the
    rounding of their largest terms, 16 eps times the largest nuclear-repulsion force `Z_a Z_b / R²`
    and the largest nuclear dipole term `Z_a |R_a|`. The rounding floor matters for small symmetric
    molecules, whose SCF reaches the same digits at both tolerances.
    """
    function spread(mol)
        _, G, μ = evaluate(mol, OPTIONS)
        _, Gt, μt = evaluate(mol, TIGHT)
        atoms = mol.atoms
        force = maximum(a.Z * b.Z / sum(abs2, a.position - b.position) for a in atoms for b in atoms if a !== b; init = 0.0)
        nuclear = maximum(a.Z * sqrt(sum(abs2, a.position)) for a in atoms)
        return max(maximum(abs, G .- Gt), 16eps() * force), max(maximum(abs, μ .- μt), 16eps() * nuclear)
    end
end

@testitem "probe: StrictMode policy" tags = [:checks] setup = [ProbeB] begin
    using StrictModeTest: test_signatures
    using QuantumEngine
    B = ProbeB.ADSCFProbeB
    M, V, A3 = Matrix{Float64}, Vector{Float64}, Array{Float64, 3}
    mol = Molecule([Atom("H", [0.0, 0.0, -0.7]), Atom("H", [0.0, 0.0, 0.7])])
    BS = typeof(build_basis(mol, "sto-3g"))
    MOL = typeof(mol)
    sigs = Any[
        (B.probe_hessian_b, (MOL, BS, M, V, Int, M)),
        (B.eri_hessian, (BS, M, Int)),
        (B.fock_derivative_2e, (BS, M, Int)),
        (B.one_electron_first, (BS, MOL)),
        (B.one_electron_hessian, (BS, MOL, M, M)),
        (B.nuclear_hessian, (MOL,)),
        (B.dipole_derivative_term, (BS, M, Int)),
        (B.PackedERI, (BS,)),
        (B.solve_cphf, (A3, B.PackedERI, M, M, V, V)),
        (B.jk_multi!, (A3, B.PackedERI, A3)),
        (B.contract_batch!, (A3, A3, Float64, Int, Int, Int, Int)),
        (B.response_apply!, (A3, A3, B.PackedERI, M, M, M, A3, A3, M, M, M, M, M)),
    ]
    @test all(f -> f.status === :pass, test_signatures(sigs; guarantees = (:typestable, :noboxing)))
    noalloc = filter(s -> endswith(string(nameof(s[1])), "!"), sigs)
    @test all(f -> f.status === :pass, test_signatures(noalloc; guarantees = (:noalloc,)))
end

# Each item: the probe's Hessian, symmetric before symmetrization to 1e3 eps ‖H‖, and its polar
# tensor, against central differences at h = 1e-3 within `fd_bound` (the Richardson term of the
# pair at h and 2h plus the noise term from `ProbeB.spread`).
@testmodule ProbeBCheck begin
    using Test
    using LinearAlgebra: norm
    using ..FDHessian: fd_hessian, fd_bound
    using ..ProbeB: probe, evaluate, spread, OPTIONS

    function check(mol)
        res = probe(mol)
        H, apt = res.H, res.apt
        @test !any(isnan, H) && !any(isnan, apt)
        @test res.asym <= 1.0e3 * eps() * norm(H)
        ev = m -> evaluate(m, OPTIONS)
        H1, A1 = fd_hessian(ev, mol; h = 1.0e-3)
        H2, A2 = fd_hessian(ev, mol; h = 2.0e-3)
        δG, δμ = spread(mol)
        Hs = (H .+ H') ./ 2
        @test all(abs.(Hs .- H1) .<= fd_bound(H1, H2, δG, 1.0e-3))
        @test all(abs.(apt .- A1) .<= fd_bound(A1, A2, δμ, 1.0e-3))
        return res
    end
end

@testitem "probe: h2" tags = [:checks] setup = [Fixtures, FDHessian, ProbeB, ProbeBCheck] begin
    ProbeBCheck.check(Fixtures.h2_rhf_sto3g_min())
end

@testitem "probe: water" tags = [:checks] setup = [Fixtures, FDHessian, ProbeB, ProbeBCheck] begin
    ProbeBCheck.check(Fixtures.water_rhf_sto3g_min())
end

# N₂'s π orbitals are degenerate: the response equations stay regular (the occupied–virtual gaps
# are not zero), and the Hessian has the same accuracy.
@testitem "probe: n2 degenerate" tags = [:checks] setup = [Fixtures, FDHessian, ProbeB, ProbeBCheck] begin
    ProbeBCheck.check(Fixtures.n2())
end
