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
    # The scan of `probe_hessian_b` reads the bodies of what it calls, `eri_hessian` and `fock_derivative_2e` included, and takes most of the time of the item; judging
    # those two again by themselves repeats it.
    @test all(f -> f.status === :pass, test_signatures(sigs[[1; 4:end]]; guarantees = (:typestable, :noboxing)))
    noalloc = filter(s -> endswith(string(nameof(s[1])), "!"), sigs)
    @test all(f -> f.status === :pass, test_signatures(noalloc; guarantees = (:noalloc,)))
end

# tensor, against the Richardson extrapolate of central differences at h = 1e-3, 2e-3 and 4e-3
# within the bound of `fd_reference`, with the evaluation error the larger of the spread of
# `spread` and the rounding of `rounding_scale`. A positive control: the Hessian moved by ten
# times the bound fails the same comparison on every entry.
@testmodule ProbeBCheck begin
    using Test
    using LinearAlgebra: norm
    using ..FDHessian: fd_hessian, fd_reference, rounding_scale, with_positions
    using ..ProbeB: probe, evaluate, OPTIONS, TIGHT
    using QuantumEngine: build_basis

    """
        spread(mol, h) -> (δG, δμ)

    The largest difference of the gradient and of the dipole at the 1e-10 mapping from their values
    at a tighter SCF, over `mol` and the 6N geometries of the central differences at step `h`: the
    error of each evaluation the differences divide. Where a displacement breaks the symmetry of
    `mol` the SCF converges differently, so the spread at `mol` alone can be zero.
    """
    function spread(mol, h)
        X0 = [a.position[k] for k in 1:3, a in mol.atoms]
        δG = δμ = 0.0
        for j in 0:length(X0), s in (h, -h)
            X = copy(X0)
            j > 0 && (X[j] += s)
            m = with_positions(mol, X)
            _, G, μ = evaluate(m, OPTIONS)
            _, Gt, μt = evaluate(m, TIGHT)
            δG = max(δG, maximum(abs, G .- Gt))
            δμ = max(δμ, maximum(abs, μ .- μt))
        end
        return δG, δμ
    end

    function compare(res, mol)
        H, apt = res.H, res.apt
        @test !any(isnan, H) && !any(isnan, apt)
        @test res.asym <= 1.0e3 * eps() * norm(H)
        ev = m -> evaluate(m, OPTIONS)
        h = 1.0e-3
        H1, A1 = fd_hessian(ev, mol; h)
        H2, A2 = fd_hessian(ev, mol; h = 2h)
        H4, A4 = fd_hessian(ev, mol; h = 4h)
        δG, δμ = spread(mol, h)
        sG, sμ = rounding_scale(mol, build_basis(mol, "sto-3g").nao)
        RH, bH = fd_reference(H1, H2, H4, max(δG, sG * eps()), h)
        RA, bA = fd_reference(A1, A2, A4, max(δμ, sμ * eps()), h)
        Hs = (H .+ H') ./ 2
        @test all(abs.(Hs .- RH) .<= bH)
        @test all(abs.(apt .- RA) .<= bA)
        @test all(abs.(Hs .+ 10 .* bH .- RH) .> bH)
        @test all(abs.(apt .+ 10 .* bA .- RA) .> bA)
        return res
    end

    check(mol) = compare(probe(mol), mol)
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
