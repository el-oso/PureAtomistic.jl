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
        (B.response_apply!, (A3, A3, B.PackedERI, M, M, M, A3, A3, M, M, M)),
    ]
    @test all(f -> f.status === :pass, test_signatures(sigs; guarantees = (:typestable, :noboxing)))
    noalloc = filter(s -> endswith(string(nameof(s[1])), "!"), sigs)
    @test all(f -> f.status === :pass, test_signatures(noalloc; guarantees = (:noalloc,)))
end

# Each item: the probe's Hessian, symmetric before symmetrization to 1e3 eps ‖H‖, and its polar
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

# The route-A probe of `test/scans/ad_scf_probe_dual.jl`: the SCF on first-order Taylor positions,
# its StrictMode proofs, and its Hessian and polar tensor against the same central differences.
@testmodule ProbeDual begin
    using QuantumEngine
    Base.include(@__MODULE__, joinpath(pkgdir(QuantumEngine), "test", "scans", "ad_scf_probe_dual.jl"))
end

@testitem "probe dual: StrictMode policy" tags = [:checks] setup = [ProbeDual] begin
    using StrictModeTest: test_signatures
    using QuantumEngine
    A = ProbeDual.ADSCFProbeDual
    mol = Molecule([Atom("H", [0.0, 0.0, -0.7]), Atom("H", [0.0, 0.0, 0.7])])
    MOL = typeof(mol)
    S9 = A.taylor_type(Val(9))
    sigs = Any[
        (A.taylor_molecule, (MOL, Type{S9}, UnitRange{Int})),
        (A.first_order!, (Array{Float64, 3}, Matrix{S9})),
    ]
    @test all(f -> f.status === :pass, test_signatures(sigs; guarantees = (:typestable, :noboxing)))
    noalloc = filter(s -> endswith(string(nameof(s[1])), "!"), sigs)
    @test all(f -> f.status === :pass, test_signatures(noalloc; guarantees = (:noalloc,)))
    # The entry points the probe is timed through: H₂ in chunks of 6, water in chunks of 9.
    entry = Any[(A.probe_hessian_dual, (MOL, Val{6}, Float64)), (A.probe_hessian_dual, (MOL, Val{9}, Float64))]
    @test all(f -> f.status === :pass, test_signatures(entry; guarantees = (:typestable, :noboxing)))
end

# Each item: the route-A Hessian and polar tensor through `ProbeBCheck.compare`, at
# `RESPONSE_TOL`. Measured against the route-B Hessian (its response solved to a relative residual
# of 1e-10), the largest difference is about 1.4 `response_tol` on water and N₂ from 1e-6 to 1e-10;
# the asymmetry of water's Hessian is 2.3e-10 at 1e-8 and 1.4e-12 at 1e-10, against the bound
# 1e3 eps ‖H‖ = 5.5e-13, so the items need 1e-11.
@testmodule ProbeDualCheck begin
    using ..ProbeBCheck: compare
    using ..ProbeDual: ADSCFProbeDual

    const RESPONSE_TOL = 1.0e-11

    check(mol, chunk::Val) = compare(ADSCFProbeDual.probe_hessian_dual(mol; chunk, response_tol = RESPONSE_TOL), mol)
end

@testitem "probe dual: h2" tags = [:checks] setup = [Fixtures, FDHessian, ProbeB, ProbeBCheck, ProbeDual, ProbeDualCheck] begin
    ProbeDualCheck.check(Fixtures.h2_rhf_sto3g_min(), Val(6))
end

@testitem "probe dual: water" tags = [:checks] setup = [Fixtures, FDHessian, ProbeB, ProbeBCheck, ProbeDual, ProbeDualCheck] begin
    ProbeDualCheck.check(Fixtures.water_rhf_sto3g_min(), Val(9))
end

# N₂'s π orbitals are degenerate; the eigenpairs of a Taylor matrix give no mixing within a
# degenerate pair, which leaves the density of the occupied pair and its derivative unchanged.
@testitem "probe dual: n2 degenerate" tags = [:checks] setup = [Fixtures, FDHessian, ProbeB, ProbeBCheck, ProbeDual, ProbeDualCheck] begin
    ProbeDualCheck.check(Fixtures.n2(), Val(6))
end


# PBE through PureXC on Taylor-valued densities (one batch of 64 points, restricted, first order in
# one variable along ρ̇, σ̇), the check route A needs to reach Kohn–Sham: the values should equal the
# Float64 evaluation and the first-order parts the chain rule of its order-2 outputs,
# `ė = vrho ρ̇ + vsigma σ̇`, `v̇rho = v2rho2 ρ̇ + v2rhosigma σ̇`, `v̇sigma = v2rhosigma ρ̇ + v2sigma2 σ̇`.
# PureXC does not evaluate on Taylor inputs: its thresholds call `ldexp` and `floatmin` on the input
# type (`PureXC/src/driver.jl:136`, reached from `gga/pbe_x.jl:330`), which have no Taylor methods,
# so the per-point result type is `Union{}` and `xc_evaluate!` throws before any point.
@testitem "probe dual: pbe on Taylor densities" tags = [:checks] begin
    using PureXC: pbe, xc_evaluate!, xc_outputs
    using PureTaylor: Taylor, value, coefficient
    S = Taylor{1, 1, 1, Float64, 2}
    n = 64
    ρ0 = [10.0^(-3 + 4 * (j - 1) / (n - 1)) for j in 1:n]
    σ0 = [0.3 * ρ0[j]^(8 / 3) * (1 + sin(j)) for j in 1:n]
    ρ1 = [cos(0.3j) * ρ0[j] for j in 1:n]
    σ1 = [sin(0.7j) * σ0[j] for j in 1:n]
    ρ, σ = S.(tuple.(ρ0, ρ1)), S.(tuple.(σ0, σ1))
    f = pbe(Float64)
    ref = xc_evaluate!(xc_outputs(f, Val(2), ρ0, σ0), f, Val(2), ρ0, σ0)
    @test_throws "is not concrete" xc_outputs(f, Val(1), ρ, σ)
    out = try
        xc_evaluate!(xc_outputs(f, Val(1), ρ, σ), f, Val(1), ρ, σ)
    catch
        nothing
    end
    @test_broken out isa NamedTuple
    if out isa NamedTuple
        d(x) = coefficient(x, (1,))
        @test isapprox(value.(vec(out.e)), vec(ref.e); rtol = 1.0e-13)
        @test isapprox(value.(vec(out.vrho)), vec(ref.vrho); rtol = 1.0e-13)
        @test isapprox(d.(vec(out.e)), vec(ref.vrho) .* ρ1 .+ vec(ref.vsigma) .* σ1; rtol = 1.0e-12)
        @test isapprox(d.(vec(out.vrho)), vec(ref.v2rho2) .* ρ1 .+ vec(ref.v2rhosigma) .* σ1; rtol = 1.0e-12)
        @test isapprox(d.(vec(out.vsigma)), vec(ref.v2rhosigma) .* ρ1 .+ vec(ref.v2sigma2) .* σ1; rtol = 1.0e-12)
    end
end
