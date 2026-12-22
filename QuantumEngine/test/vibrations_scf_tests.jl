# The SCF Hessian of `Evaluator`s: against central differences of the evaluator's own analytic
# gradient and of the SCF dipole, restricted and unrestricted, and its errors.

# The Hessian and polar tensor of `hessian(ev, mol)` at the 1e-10 mapping against the Richardson
# extrapolate of central differences at h, 2h and 4h within the bound of `fd_reference`, h = 1e-3
# (5e-4 for H2: its SCF ends on the same bits at every tolerance, so the evaluations carry rounding
# only, and at h = 1e-3 the h⁶ remainder, which the bound's leading-order truncation estimate
# omits, takes the H2 Hessian to 0.89 of the bound; at 5e-4 and 2.5e-4 it is at 0.20 and 0.21).
# The differences are taken at a much tighter SCF (`REFERENCE`) than the tested value: they divide each
# evaluation's error by 2h, and the convergence error of the SCF varies smoothly with the geometry, so
# it does not cancel. At the 1e-10 mapping it moves the extrapolated polar tensor of H3 by 1.5e-9,
# above the bound; at `REFERENCE` the extrapolate agrees with the analytic tensor to 5.6e-11 at
# h = 5e-4, 1e-3 and 2e-3. The error of each evaluation is the larger of its spread (the largest
# change of the gradient and the dipole between `TIGHT` and `REFERENCE`, over `mol` and the 6N
# displaced geometries) and the rounding of `rounding_scale`. A positive control: the Hessian moved by
# ten times the bound fails the same comparison on every entry.
@testmodule SCFHessianCheck begin
    using Test
    using QuantumEngine.Integrals: dipole
    using QuantumEngine.SCF: SCFOptions, HartreeFock, PackedJK, RestrictedReference, UnrestrictedReference, run_scf, dipole_moment
    using QuantumEngine.Gradients: Evaluator
    using QuantumEngine.Vibrations: hessian
    using QuantumEngine: build_basis
    using ..FDHessian: fd_hessian, fd_reference, rounding_scale, with_positions

    const OPTIONS = SCFOptions(; energy_tol = 1.0e-10)
    const TIGHT = SCFOptions(; energy_tol = 1.0e-12, commutator_tol = 1.0e-10, density_tol = 1.0e-10, max_iterations = 300)
    const REFERENCE = SCFOptions(; energy_tol = 1.0e-14, commutator_tol = 1.0e-12, density_tol = 1.0e-12, max_iterations = 500)

    reference(mol) = mol.multiplicity == 1 ? RestrictedReference() : UnrestrictedReference()

    # The energy, gradient and SCF dipole (about the origin) of HF/STO-3G at `mol`.
    function evaluate(mol, options)
        E, G = Evaluator(HartreeFock(PackedJK()), "sto-3g"; scf_options = options)(mol)
        bs = build_basis(mol, "sto-3g")
        r = run_scf(reference(mol), mol, bs, HartreeFock(PackedJK()); options)
        return (E, G, collect(dipole_moment(r, dipole(bs), mol)))
    end

    function spread(mol, h)
        X0 = [a.position[k] for k in 1:3, a in mol.atoms]
        δG = δμ = 0.0
        for j in 0:length(X0), s in (h, -h)
            X = copy(X0)
            j > 0 && (X[j] += s)
            m = with_positions(mol, X)
            _, G, μ = evaluate(m, REFERENCE)
            _, Gt, μt = evaluate(m, TIGHT)
            δG = max(δG, maximum(abs, G .- Gt))
            δμ = max(δμ, maximum(abs, μ .- μt))
        end
        return δG, δμ
    end

    function check(mol; h = 1.0e-3)
        hr = hessian(Evaluator(HartreeFock(PackedJK()), "sto-3g"; scf_options = OPTIONS), mol)
        H, apt = Matrix(hr.hessian), hr.apt
        @test all(isfinite, H) && all(isfinite, apt)
        ev = m -> evaluate(m, REFERENCE)
        H1, A1 = fd_hessian(ev, mol; h)
        H2, A2 = fd_hessian(ev, mol; h = 2h)
        H4, A4 = fd_hessian(ev, mol; h = 4h)
        δG, δμ = spread(mol, h)
        sG, sμ = rounding_scale(mol, build_basis(mol, "sto-3g").nao)
        RH, bH = fd_reference(H1, H2, H4, max(δG, sG * eps()), h)
        RA, bA = fd_reference(A1, A2, A4, max(δμ, sμ * eps()), h)
        println("scf hessian: largest |H − R| / bound = ", maximum(abs.(H .- RH) ./ bH), ", |apt − R| / bound = ", maximum(abs.(apt .- RA) ./ bA))
        @test all(abs.(H .- RH) .<= bH)
        @test all(abs.(apt .- RA) .<= bA)
        @test all(abs.(H .+ 10 .* bH .- RH) .> bH)
        @test all(abs.(apt .+ 10 .* bA .- RA) .> bA)
        E, G = evaluate(mol, OPTIONS)
        @test hr.energy ≈ E
        @test hr.gradient ≈ G
        n = length(mol.atoms)
        # Translation and polar-tensor sum rule, as in "scf hessian: h2 smoke".
        @test maximum(abs(sum(H[3(a - 1) + k, 3(b - 1) + l] for b in 1:n)) for a in 1:n, k in 1:3, l in 1:3) <= 64 * eps() * maximum(abs, H)
        @test maximum(abs(sum(apt[k, 3(a - 1) + l] for a in 1:n) - (k == l ? mol.charge : 0)) for k in 1:3, l in 1:3) <= 64 * eps()
        @test hr.residual <= 1.0e-8
        return hr
    end
end

# The FD comparisons are :checks items (each runs 6N + 1 SCF pairs at three steps); the per-push item
# checks the invariances of the same Hessians.
@testitem "scf hessian: rhf h2 fd" tags = [:checks] setup = [Fixtures, FDHessian, SCFHessianCheck] begin
    hr = SCFHessianCheck.check(Fixtures.h2_rhf_sto3g_min(); h = 5.0e-4)
    @test hr.route === :scf
end

@testitem "scf hessian: uhf h3 fd" tags = [:checks] setup = [Fixtures, FDHessian, SCFHessianCheck] begin
    SCFHessianCheck.check(Fixtures.h3_ts_guess())
end

# Runs, finite and symmetric (a `Symmetric` result), with the translation invariance
# Σ_b H[(a, k), (b, l)] = 0 for every a, k, l and the polar-tensor sum rule
# Σ_a apt[k, (a, l)] = charge δ_kl, both exact for the analytic Hessian of atom-centered basis
# functions. Restricted H2 (with two workers when there are threads), unrestricted H3, the Hessian
# without the dipole, and the error of a path that is not built.
@testitem "scf hessian: h2 smoke" setup = [Fixtures] begin
    using QuantumEngine.Vibrations: hessian
    using QuantumEngine.SCF: SCFOptions, HartreeFock, PackedJK, RIJK
    using QuantumEngine: build_basis
    using QuantumEngine.Gradients: Evaluator
    opts = SCFOptions(; energy_tol = 1.0e-10)
    for mol in (Fixtures.h2_rhf_sto3g_min(), Fixtures.h3_ts_guess())
        hr = hessian(Evaluator(HartreeFock(PackedJK()), "sto-3g"; scf_options = opts), mol)
        H, apt, n = Matrix(hr.hessian), hr.apt, length(mol.atoms)
        @test all(isfinite, H) && all(isfinite, apt)
        @test hr.route === :scf && hr.residual <= 1.0e-8
        trans = maximum(abs(sum(H[3(a - 1) + k, 3(b - 1) + l] for b in 1:n)) for a in 1:n, k in 1:3, l in 1:3)
        rule = maximum(abs(sum(apt[k, 3(a - 1) + l] for a in 1:n) - (k == l ? mol.charge : 0)) for k in 1:3, l in 1:3)
        println("scf hessian invariances: translation ", trans, ", apt sum rule ", rule, " (max |H| ", maximum(abs, H), ")")
        # Measured on H2 and H3 on two hosts: translation ≤ 7.6 eps of max |H|, sum rule ≤ 15 eps.
        @test trans <= 64 * eps() * maximum(abs, H)
        @test rule <= 64 * eps()
        @test size(hessian(Evaluator(HartreeFock(PackedJK()), "sto-3g"; scf_options = opts), mol; dipole = false).apt) == (0, 0)
        if Threads.nthreads() >= 2 && mol.multiplicity == 1
            hr2 = hessian(Evaluator(HartreeFock(PackedJK()), "sto-3g"; scf_options = opts, nworkers = 2), mol)
            @test isapprox(Matrix(hr2.hessian), H; rtol = 1.0e-10)
        end
    end
    mol = Fixtures.h2_rhf_sto3g_min()
    ev = Evaluator(HartreeFock(RIJK(build_basis(mol, "sto-3g"))), "sto-3g")
    @test_throws "vibrations: the SCF Hessian of HartreeFock(RIJK) is not built; Hartree–Fock on PackedJK or DirectJK is" hessian(ev, mol)
end
