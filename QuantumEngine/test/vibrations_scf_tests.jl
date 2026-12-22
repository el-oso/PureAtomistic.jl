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
    using QuantumEngine.SCF: SCFOptions, HartreeFock, KohnSham, PackedJK, RestrictedReference, UnrestrictedReference, run_scf, dipole_moment
    using QuantumEngine.DFT: resolve_functional, grid_level_spec
    using QuantumEngine.Gradients: Evaluator
    using QuantumEngine.Vibrations: hessian
    using QuantumEngine: build_basis
    using ..FDHessian: fd_hessian, fd_reference, rounding_scale, with_positions

    const OPTIONS = SCFOptions(; energy_tol = 1.0e-10, max_iterations = 200)
    const TIGHT = SCFOptions(; energy_tol = 1.0e-12, commutator_tol = 1.0e-10, density_tol = 1.0e-10, max_iterations = 300)
    const REFERENCE = SCFOptions(; energy_tol = 1.0e-12, commutator_tol = 3.0e-12, density_tol = 3.0e-12, max_iterations = 500)

    reference(mol) = mol.multiplicity == 1 ? RestrictedReference() : UnrestrictedReference()

    # The method of a functional name, on PackedJK: Hartree–Fock for `:hf`, Kohn–Sham on the level-1
    # grid otherwise.
    method_of(name) = name === :hf ? HartreeFock(PackedJK()) :
        KohnSham(resolve_functional(Val(name), Float64), PackedJK(); grid = grid_level_spec(1))

    # The energy, gradient and SCF dipole (about the origin) of `name`/STO-3G at `mol`.
    function evaluate(mol, options, name = :hf)
        E, G = Evaluator(method_of(name), "sto-3g"; scf_options = options)(mol)
        bs = build_basis(mol, "sto-3g")
        r = run_scf(reference(mol), mol, bs, method_of(name); options)
        return (E, G, collect(dipole_moment(r, dipole(bs), mol)))
    end

    function spread(mol, h, name = :hf; reference = REFERENCE, tight = TIGHT)
        X0 = [a.position[k] for k in 1:3, a in mol.atoms]
        δG = δμ = 0.0
        for j in 0:length(X0), s in (h, -h)
            X = copy(X0)
            j > 0 && (X[j] += s)
            m = with_positions(mol, X)
            _, G, μ = evaluate(m, reference, name)
            _, Gt, μt = evaluate(m, tight, name)
            δG = max(δG, maximum(abs, G .- Gt))
            δμ = max(δμ, maximum(abs, μ .- μt))
        end
        return δG, δμ
    end

    function check(mol; h = 1.0e-3, name = :hf, reference = REFERENCE, tight = TIGHT)
        hr = hessian(Evaluator(method_of(name), "sto-3g"; scf_options = OPTIONS), mol)
        H, apt = Matrix(hr.hessian), hr.apt
        @test all(isfinite, H) && all(isfinite, apt)
        ev = m -> evaluate(m, reference, name)
        H1, A1 = fd_hessian(ev, mol; h)
        H2, A2 = fd_hessian(ev, mol; h = 2h)
        H4, A4 = fd_hessian(ev, mol; h = 4h)
        δG, δμ = spread(mol, h, name; reference, tight)
        sG, sμ = rounding_scale(mol, build_basis(mol, "sto-3g").nao)
        RH, bH = fd_reference(H1, H2, H4, max(δG, sG * eps()), h)
        RA, bA = fd_reference(A1, A2, A4, max(δμ, sμ * eps()), h)
        println("scf hessian $name: largest |H − R| / bound = ", maximum(abs.(H .- RH) ./ bH), ", |apt − R| / bound = ", maximum(abs.(apt .- RA) ./ bA))
        @test all(abs.(H .- RH) .<= bH)
        @test all(abs.(apt .- RA) .<= bA)
        @test all(abs.(H .+ 10 .* bH .- RH) .> bH)
        @test all(abs.(apt .+ 10 .* bA .- RA) .> bA)
        E, G = evaluate(mol, OPTIONS, name)
        @test hr.energy ≈ E
        @test hr.gradient ≈ G
        n = length(mol.atoms)
        # Translation and polar-tensor sum rule, as in "scf hessian: h2 smoke". The Hessian of a rigid
        # translation holds to rounding only with an exact response: on Kohn–Sham water the sums fall
        # from 3e-12 at the relative residual 8e-10 to 3e-15 at 1e-12, so the bound adds three times the
        # residual times the largest entry (measured up to 1.6 times, the OH polar tensor in
        # "scf hessian: ks invariances tight").
        trans = maximum(abs(sum(H[3(a - 1) + k, 3(b - 1) + l] for b in 1:n)) for a in 1:n, k in 1:3, l in 1:3)
        rule = maximum(abs(sum(apt[k, 3(a - 1) + l] for a in 1:n) - (k == l ? mol.charge : 0)) for k in 1:3, l in 1:3)
        println("scf hessian $name invariances: translation ", trans, ", apt sum rule ", rule, ", residual ", hr.residual, " (max |H| ", maximum(abs, H), ", max |apt| ", maximum(abs, apt), ")")
        @test trans <= (64 * eps() + 3 * hr.residual) * maximum(abs, H)
        @test rule <= 64 * eps() + 3 * hr.residual * maximum(abs, apt)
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

# Restricted Kohn–Sham on the level-1 grid: LDA, GGA, a hybrid and a meta-GGA.
@testitem "scf hessian: rks water lda fd" tags = [:checks] setup = [Fixtures, FDHessian, SCFHessianCheck] begin
    SCFHessianCheck.check(Fixtures.water_rhf_sto3g_min(); name = :lda)
end

@testitem "scf hessian: rks water pbe fd" tags = [:checks] setup = [Fixtures, FDHessian, SCFHessianCheck] begin
    SCFHessianCheck.check(Fixtures.water_rhf_sto3g_min(); name = :pbe)
end

@testitem "scf hessian: rks water pbe0 fd" tags = [:checks] setup = [Fixtures, FDHessian, SCFHessianCheck] begin
    SCFHessianCheck.check(Fixtures.water_rhf_sto3g_min(); name = :pbe0)
end

@testitem "scf hessian: rks water tpss fd" tags = [:checks] setup = [Fixtures, FDHessian, SCFHessianCheck] begin
    SCFHessianCheck.check(Fixtures.water_rhf_sto3g_min(); name = :tpss)
end

# Unrestricted Kohn–Sham: the H3 doublet in PBE on the level-1 grid. Its ground state is not
# degenerate. The OH radical (X ²Π) is not used: at geometries stretched along its axis the SCF stops
# moving the energy (ΔE 1e-14) while the density still changes by 1e-7 and ‖[F, P]‖ stays near 4e-8
# after 500 iterations, consistent with a rotation within its degenerate π pair.
@testitem "scf hessian: uks h3 pbe fd" tags = [:checks] setup = [Fixtures, FDHessian, SCFHessianCheck] begin
    SCFHessianCheck.check(Fixtures.h3_ts_guess(); name = :pbe)
end

# The invariances of Kohn–Sham with the response solved to 1e-11, so that the residual term of the
# bound (as in the FD items) is near rounding and cannot hide a violation. Measured: translation
# 2.0e-15, 1.2e-14 and 3.9e-14, sum rule 1.0e-14, 2.8e-14 and 7.5e-13 (LDA and PBE0 water, PBE OH),
# with residuals 1.0e-12, 8.3e-12 and 1.6e-12; the bound is that of the FD items.
@testitem "scf hessian: ks invariances tight" tags = [:checks] setup = [Fixtures, SCFHessianCheck] begin
    using QuantumEngine.Vibrations: hessian
    using QuantumEngine.Gradients: Evaluator
    S = SCFHessianCheck
    for (mol, name) in ((Fixtures.water_rhf_sto3g_min(), :lda), (Fixtures.water_rhf_sto3g_min(), :pbe0), (Fixtures.oh_radical(), :pbe))
        hr = hessian(Evaluator(S.method_of(name), "sto-3g"; scf_options = S.OPTIONS), mol; response_tol = 1.0e-11)
        H, apt, n = Matrix(hr.hessian), hr.apt, length(mol.atoms)
        trans = maximum(abs(sum(H[3(a - 1) + k, 3(b - 1) + l] for b in 1:n)) for a in 1:n, k in 1:3, l in 1:3)
        rule = maximum(abs(sum(apt[k, 3(a - 1) + l] for a in 1:n) - (k == l ? mol.charge : 0)) for k in 1:3, l in 1:3)
        println("scf hessian $name tight invariances: translation ", trans, ", apt sum rule ", rule, ", residual ", hr.residual)
        @test hr.residual <= 1.0e-11
        @test trans <= (64 * eps() + 3 * hr.residual) * maximum(abs, H)
        @test rule <= 64 * eps() + 3 * hr.residual * maximum(abs, apt)
    end
end

# Runs, finite and symmetric (a `Symmetric` result), with the translation invariance
# Σ_b H[(a, k), (b, l)] = 0 for every a, k, l and the polar-tensor sum rule
# Σ_a apt[k, (a, l)] = charge δ_kl, both exact for the analytic Hessian of atom-centered basis
# functions. Restricted H2 (with two workers when there are threads), unrestricted H3, the Hessian
# without the dipole, and the error of a path that is not built.
@testitem "scf hessian: h2 smoke" setup = [Fixtures] begin
    using QuantumEngine.Vibrations: hessian
    using QuantumEngine.SCF: SCFOptions, HartreeFock, KohnSham, PackedJK, RIJ, RIJK
    using QuantumEngine.DFT: resolve_functional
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
    end
    mol = Fixtures.h2_rhf_sto3g_min()
    ev = Evaluator(HartreeFock(RIJK(build_basis(mol, "sto-3g"))), "sto-3g")
    @test_throws "vibrations: the SCF Hessian of HartreeFock(RIJK) is not built; Hartree–Fock and Kohn–Sham on PackedJK or DirectJK are" hessian(ev, mol)
    @test_throws "vibrations: the SCF Hessian of KohnSham(RIJ) is not built" hessian(Evaluator(KohnSham(resolve_functional(Val(:lda), Float64), RIJ(build_basis(mol, "sto-3g"))), "sto-3g"), mol)
    @test_throws "vibrations: the functional b2plyp has a PT2 term; the double-hybrid Hessian is not built" hessian(Evaluator(KohnSham(resolve_functional(Val(:b2plyp), Float64), PackedJK()), "sto-3g"), mol)
end

@testitem "scf hessian: workers" setup = [Fixtures] begin
    using QuantumEngine.Vibrations: hessian, _hessian_workers
    using QuantumEngine.SCF: SCFOptions, HartreeFock, KohnSham, PackedJK
    using QuantumEngine.DFT: resolve_functional
    using QuantumEngine.Gradients: Evaluator
    # The pools of the kernel, the perturbed matrices and the response are open together, so their
    # shares hold `n − 1` threads in all, with or without a kernel.
    for n in 1:16, src in (nothing, :xc)
        w = _hessian_workers(n, src)
        @test all(>=(1), w) && sum(w .- 1) == n - 1 && (isnothing(src) ? w[1] == 1 : true)
    end
    # Every default thread as a worker gives the serial result, for Hartree–Fock and for Kohn–Sham.
    n = Threads.nthreads(:default)
    @test n >= 2
    mol = Fixtures.h2_rhf_sto3g_min()
    opts = SCFOptions(; energy_tol = 1.0e-10)
    for method in (HartreeFock(PackedJK()), KohnSham(resolve_functional(Val(:lda), Float64), PackedJK()))
        H1 = Matrix(hessian(Evaluator(method, "sto-3g"; scf_options = opts), mol).hessian)
        Hn = Matrix(hessian(Evaluator(method, "sto-3g"; scf_options = opts, nworkers = n), mol).hessian)
        @test isapprox(Hn, H1; rtol = 1.0e-10)
    end
end
