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
# displaced geometries), its largest change when the whole molecule is shifted, which leaves the exact
# gradient as it is and moves the dipole by the charge times the shift, and the rounding of `rounding_scale`. A positive control: the Hessian moved by
# ten times the bound fails the same comparison on every entry.
@testmodule SCFHessianCheck begin
    using Test
    using QuantumEngine.Integrals: dipole
    using QuantumEngine.SCF: SCFOptions, HartreeFock, KohnSham, PackedJK, RIJ, RIJK, RIK, RestrictedReference, UnrestrictedReference, SCFState, WithSolvation, resume_scf, dipole_moment
    using QuantumEngine.DFT: resolve_functional, grid_level_spec
    using QuantumEngine.Gradients: Evaluator, GradientWorkspace, GradientResult, gradient!
    using QuantumEngine.Vibrations: hessian
    using QuantumEngine: build_basis
    using ..FDHessian: fd_hessian, fd_reference, rounding_scale, with_positions

    const OPTIONS = SCFOptions(; energy_tol = 1.0e-10, max_iterations = 200)
    const TIGHT = SCFOptions(; energy_tol = 1.0e-12, commutator_tol = 1.0e-10, density_tol = 1.0e-10, max_iterations = 300)
    const REFERENCE = SCFOptions(; energy_tol = 1.0e-12, commutator_tol = 3.0e-12, density_tol = 3.0e-12, max_iterations = 500)

    reference(mol) = mol.multiplicity == 1 ? RestrictedReference() : UnrestrictedReference()

    # The method of `name` at `mol`: a functional name on PackedJK, or a tuple of it, a density-fitted path (`RIJ`,
    # `RIJK` or `RIK`), an auxiliary basis set, which moves with the atoms (STO-3G when the tuple names none), and the
    # `SolvationOptions` of a solvent.
    # Hartree–Fock for `:hf`, Kohn–Sham on the level-1 grid otherwise. The metric of STO-3G is well conditioned and
    # keeps every eigenvalue, so the gradient is the derivative of the fitted energy and carries no more rounding than
    # an unfitted one; that of a fitting set (`FITTING_SET`) discards some and amplifies the rounding.
    method_of(name, mol) = method_of((name, nothing), mol)
    function method_of(case::Tuple, mol)
        name, path = case
        jk = isnothing(path) ? PackedJK() : path(build_basis(mol, aux_of(case)))
        method = name === :hf ? HartreeFock(jk) : KohnSham(resolve_functional(Val(name), Float64), jk; grid = grid_level_spec(1))
        return length(case) < 4 ? method : WithSolvation(method, case[4])
    end
    aux_of(case) = case isa Tuple && length(case) >= 3 ? case[3] : "sto-3g"
    const FITTING_SET = "def2-universal-jkfit"

    # The energy, gradient and SCF dipole (about the origin) of `name`/STO-3G at `mol`, from one SCF as `Evaluator` runs
    # it. The differences, the noise estimate and the items of one molecule ask for the same geometries, so each result
    # is kept.
    function evaluate(mol, options, name = :hf)
        return get!(EVALUATED, (positions(mol), mol.charge, mol.multiplicity, options, name)) do
            bs = build_basis(mol, "sto-3g")
            st = SCFState(reference(mol), mol, bs, method_of(name, mol); options)
            try
                r = resume_scf(st)
                gws = GradientWorkspace(mol, bs, st.builder)
                try
                    g = GradientResult{Float64}(length(mol.atoms))
                    gradient!(g, gws, r)
                    (r.energy, copy(g.total), collect(dipole_moment(r, dipole(bs), mol)))
                finally
                    close(gws)
                end
            finally
                close(st)
            end
        end
    end
    const EVALUATED = Dict{Any, Tuple{Float64, Matrix{Float64}, Vector{Float64}}}()

    # The error of one gradient and one dipole evaluation, for the rounding term of `fd_reference`, over the geometries
    # `Xs`. It comes only from evaluations whose exact values are equal (two SCF tolerances at one geometry, and
    # shifted copies of the molecule, whose dipole moves by the charge times the shift), never from a difference between
    # the Hessian and its reference, which is what the bound judges.
    function spread(mol, Xs, name; reference = REFERENCE, tight = TIGHT)
        δG = δμ = 0.0
        for X in Xs
            m = with_positions(mol, X)
            _, G, μ = evaluate(m, reference, name)
            _, Gt, μt = evaluate(m, tight, name)
            δG = max(δG, maximum(abs, G .- Gt))
            δμ = max(δμ, maximum(abs, μ .- μt))
        end
        X0 = positions(mol)
        _, G0, μ0 = evaluate(mol, reference, name)
        for t in ([0.1, 0.2, 0.3], [0.37, -0.11, 0.05], [-0.013, 0.29, -0.41], [0.23, -0.31, -0.17], [-0.29, 0.07, 0.19], [0.03, 0.41, -0.02])
            _, G, μ = evaluate(with_positions(mol, X0 .+ t), reference, name)
            δG = max(δG, maximum(abs, G .- G0))
            δμ = max(δμ, maximum(abs, μ .- μ0 .- mol.charge .* t))
        end
        return δG, δμ
    end
    positions(mol) = [a.position[k] for k in 1:3, a in mol.atoms]

    # The columns of the Hessian and the polar tensor along one direction `V` that no symmetry of the molecule keeps, by
    # the comparison of `check`: an error in any entry shows, for a tenth of the evaluations.
    function check_direction(mol; h = 1.0e-3, name)
        X0 = positions(mol)
        V = [sin(1.3 * k + 0.7 * a^2) for k in axes(X0, 1), a in axes(X0, 2)]
        V ./= sqrt(sum(abs2, V))
        hr = hessian(Evaluator(method_of(name, mol), "sto-3g"; aux_basis = aux_of(name), scf_options = OPTIONS), mol)
        along(s) = evaluate(with_positions(mol, X0 .+ s .* V), REFERENCE, name)
        D = map((h, 2h, 4h)) do s
            (_, Gp, μp), (_, Gm, μm) = along(s), along(-s)
            (vec(Gp .- Gm) ./ 2s, (μp .- μm) ./ 2s)
        end
        δG, δμ = spread(mol, [X0 .+ s .* V for s in (h, -h)], name)
        sG, sμ = rounding_scale(mol, build_basis(mol, "sto-3g").nao)
        RH, bH = fd_reference(D[1][1], D[2][1], D[3][1], max(δG, sG * eps()), h)
        RA, bA = fd_reference(D[1][2], D[2][2], D[3][2], max(δμ, sμ * eps()), h)
        Hv, av = Matrix(hr.hessian) * vec(V), hr.apt * vec(V)
        println("scf hessian $name along one direction: largest |Hv − R| / bound = ", maximum(abs.(Hv .- RH) ./ bH), ", |apt v − R| / bound = ", maximum(abs.(av .- RA) ./ bA))
        @test all(abs.(Hv .- RH) .<= bH)
        @test all(abs.(av .- RA) .<= bA)
        @test all(abs.(Hv .+ 10 .* bH .- RH) .> bH)
        @test all(abs.(av .+ 10 .* bA .- RA) .> bA)
        return hr
    end

    # `tols = (H, apt)` replaces the bounds by stated tolerances.
    function check(mol; h = 1.0e-3, name = :hf, reference = REFERENCE, tight = TIGHT, tols = nothing)
        hr = hessian(Evaluator(method_of(name, mol), "sto-3g"; aux_basis = aux_of(name), scf_options = OPTIONS), mol)
        H, apt = Matrix(hr.hessian), hr.apt
        @test all(isfinite, H) && all(isfinite, apt)
        ev = m -> evaluate(m, reference, name)
        H1, A1 = fd_hessian(ev, mol; h)
        H2, A2 = fd_hessian(ev, mol; h = 2h)
        H4, A4 = fd_hessian(ev, mol; h = 4h)
        X0 = positions(mol)
        Xs = [X0]
        for j in eachindex(X0), s in (h, -h)
            X = copy(X0)
            X[j] += s
            push!(Xs, X)
        end
        δG, δμ = spread(mol, Xs, name; reference, tight)
        sG, sμ = rounding_scale(mol, build_basis(mol, "sto-3g").nao)
        RH, bH = fd_reference(H1, H2, H4, max(δG, sG * eps()), h)
        RA, bA = fd_reference(A1, A2, A4, max(δμ, sμ * eps()), h)
        println("scf hessian $name: largest |H − R| / bound = ", maximum(abs.(H .- RH) ./ bH), ", |apt − R| / bound = ", maximum(abs.(apt .- RA) ./ bA))
        if isnothing(tols)
            @test all(abs.(H .- RH) .<= bH)
            @test all(abs.(apt .- RA) .<= bA)
            @test all(abs.(H .+ 10 .* bH .- RH) .> bH)
            @test all(abs.(apt .+ 10 .* bA .- RA) .> bA)
        else
            println("scf hessian $name: largest |H − R| = ", maximum(abs, H .- RH), " Ha/bohr², |apt − R| = ", maximum(abs, apt .- RA), " e")
            @test maximum(abs, H .- RH) <= tols[1]
            @test maximum(abs, apt .- RA) <= tols[2]
        end
        E, G = evaluate(mol, OPTIONS, name)
        @test hr.energy ≈ E
        @test hr.gradient ≈ G
        n = length(mol.atoms)
        # Translation and polar-tensor sum rule, as in "scf hessian: h2 smoke". The Hessian of a rigid
        # translation holds to rounding only with an exact response: on Kohn–Sham water the sums fall
        # from 3e-12 at the relative residual 8e-10 to 3e-15 at 1e-12, so the bound adds three times the
        # residual times the largest entry (measured up to 1.6 times, on the polar tensor of OH).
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
# checks the invariances of the same Hessians. Six of them are :uncounted items, which the nightly job of those runs without line
# counting: every line they reach under src is also reached by the per-push list, the xc test files, or the one item
# of this file that keeps counting ("fitted uhf and pbe0", it reaches 11 lines of the unrestricted xc Hessian path that no other test reaches).
@testitem "scf hessian: rhf h2 fd" tags = [:checks] setup = [Fixtures, FDHessian, SCFHessianCheck] begin
    hr = SCFHessianCheck.check(Fixtures.h2_rhf_sto3g_min(); h = 5.0e-4)
    @test hr.route === :scf
end

@testitem "scf hessian: uhf h3 fd" tags = [:checks] setup = [Fixtures, FDHessian, SCFHessianCheck] begin
    SCFHessianCheck.check(Fixtures.h3_ts_guess())
end

# Restricted Kohn–Sham on the level-1 grid: LDA, GGA, a hybrid and a meta-GGA.
@testitem "scf hessian: rks water lda fd" tags = [:checks, :uncounted] setup = [Fixtures, FDHessian, SCFHessianCheck] begin
    SCFHessianCheck.check(Fixtures.water_rhf_sto3g_min(); name = :lda)
end

@testitem "scf hessian: rks water pbe fd" tags = [:checks, :uncounted] setup = [Fixtures, FDHessian, SCFHessianCheck] begin
    SCFHessianCheck.check(Fixtures.water_rhf_sto3g_min(); name = :pbe)
end

@testitem "scf hessian: rks water pbe0 fd" tags = [:checks, :uncounted] setup = [Fixtures, FDHessian, SCFHessianCheck] begin
    SCFHessianCheck.check(Fixtures.water_rhf_sto3g_min(); name = :pbe0)
end

@testitem "scf hessian: rks water tpss fd" tags = [:checks, :uncounted] setup = [Fixtures, FDHessian, SCFHessianCheck] begin
    SCFHessianCheck.check(Fixtures.water_rhf_sto3g_min(); name = :tpss)
end

# Unrestricted Kohn–Sham: the H3 doublet in PBE on the level-1 grid. Its ground state is not
# degenerate. The OH radical (X ²Π) is not used: at geometries stretched along its axis the SCF stops
# moving the energy (ΔE 1e-14) while the density still changes by 1e-7 and ‖[F, P]‖ stays near 4e-8
# after 500 iterations, consistent with a rotation within its degenerate π pair.
@testitem "scf hessian: uks h3 pbe fd" tags = [:checks, :uncounted] setup = [Fixtures, FDHessian, SCFHessianCheck] begin
    SCFHessianCheck.check(Fixtures.h3_ts_guess(); name = :pbe)
end

# NH2 (X ²B₁), an open shell with p functions and without a degenerate pair, unrestricted Hartree–Fock and PBE.
@testitem "scf hessian: uhf nh2 fd" tags = [:checks] setup = [Fixtures, FDHessian, SCFHessianCheck] begin
    SCFHessianCheck.check(Fixtures.nh2_radical())
end

@testitem "scf hessian: uks nh2 pbe fd" tags = [:checks, :uncounted] setup = [Fixtures, FDHessian, SCFHessianCheck] begin
    SCFHessianCheck.check(Fixtures.nh2_radical(); name = :pbe)
end

# The density-fitted paths: restricted Hartree–Fock on water, and a hybrid functional, which takes every term of
# each path, unrestricted on H3 and restricted on water.
@testitem "scf hessian: rhf water rij fd" tags = [:checks] setup = [Fixtures, FDHessian, SCFHessianCheck] begin
    SCFHessianCheck.check(Fixtures.water_rhf_sto3g_min(); name = (:hf, SCFHessianCheck.RIJ))
end

@testitem "scf hessian: rhf water rijk fd" tags = [:checks] setup = [Fixtures, FDHessian, SCFHessianCheck] begin
    SCFHessianCheck.check(Fixtures.water_rhf_sto3g_min(); name = (:hf, SCFHessianCheck.RIJK))
end

# With a fitting set, as a run uses it. The rounding of the fitted exchange, amplified by the condition number of the
# metric, is in the reference and in the tested values, and differs between hosts, so the tolerances are stated, not
# derived. Measured on two hosts: |H − R| 4.4e-6 and 8.9e-6 Ha/bohr² against 5e-5, |apt − R| 2.9e-8 and 6.6e-9 e against
# 3e-7. Leaving out a derivative of the metric or the response of the fit moves H by 0.047 or more and the polar tensor,
# where it enters, by 0.027 or more. Another cutoff of the metric (1e-6 to 1e-11) moves the polar tensor by 5.8e-7 to
# 4.5e-5 and H by at most 1.2e-5: the tolerance of the polar tensor tests the cutoff, that of H does not.
@testitem "scf hessian: rhf water rijk fitting set fd" tags = [:checks] setup = [Fixtures, FDHessian, SCFHessianCheck] begin
    using .SCFHessianCheck: check, RIJK, FITTING_SET
    check(Fixtures.water_rhf_sto3g_min(); name = (:hf, RIJK, FITTING_SET), tols = (5.0e-5, 3.0e-7))
end

@testitem "scf hessian: rhf water rik fd" tags = [:checks] setup = [Fixtures, FDHessian, SCFHessianCheck] begin
    SCFHessianCheck.check(Fixtures.water_rhf_sto3g_min(); name = (:hf, SCFHessianCheck.RIK))
end

@testitem "scf hessian: fitted uhf and pbe0 fd" tags = [:checks] setup = [Fixtures, FDHessian, SCFHessianCheck] begin
    using .SCFHessianCheck: check, check_direction, RIJ, RIJK, RIK
    using QuantumEngine: build_basis
    using QuantumEngine.Integrals: RIContext, RI_RELATIVE_CUTOFF
    # The premise of the STO-3G auxiliary set (`method_of`): no eigenvalue of its metric is near the cutoff.
    b = build_basis(Fixtures.water_rhf_sto3g_min(), "sto-3g")
    λ = RIContext(b, b).metric_values
    println("sto-3g metric on water: smallest over largest eigenvalue ", minimum(λ) / maximum(λ))
    @test minimum(λ) > 1.0e4 * RI_RELATIVE_CUTOFF * maximum(λ)
    for path in (RIJ, RIJK, RIK)
        check(Fixtures.h3_ts_guess(); name = (:hf, path))
        check_direction(Fixtures.h3_ts_guess(); name = (:pbe0, path))
    end
    # The restricted form of the split of a hybrid's exchange; that of each path is the one of H3.
    check_direction(Fixtures.water_rhf_sto3g_min(); name = (:pbe0, RIJK))
end

# The density-fitted paths in a solvent: the terms of its surface charges beside those of each path.
@testitem "scf hessian: fitted in a solvent fd" tags = [:checks] setup = [Fixtures, FDHessian, SCFHessianCheck] begin
    using .SCFHessianCheck: check_direction, RIJ, RIJK, RIK
    using QuantumEngine.SCF: SolvationOptions
    using QuantumEngine.Solvation: CavityOptions
    solvent = SolvationOptions(; model = :cpcm, cavity = CavityOptions(; switching = :iswig))
    for path in (RIJ, RIJK, RIK)
        check_direction(Fixtures.h3_ts_guess(); name = (:pbe0, path, "sto-3g", solvent))
        check_direction(Fixtures.water_rhf_sto3g_min(); name = (:hf, path, "sto-3g", solvent))
    end
end

# The invariances of Kohn–Sham with the response solved to 1e-11, so that the residual term of the
# bound (as in the FD items) is near rounding and cannot hide a violation. Measured: translation
# 1.5e-15, 1.2e-14 and 8.9e-15, sum rule 8.7e-15, 2.9e-14 and 8.4e-15 (LDA and PBE0 water, PBE NH2),
# with residuals 1.0e-12, 8.3e-12 and 4.0e-12; the bound is that of the FD items.
@testitem "scf hessian: ks invariances tight" tags = [:checks] setup = [Fixtures, FDHessian, SCFHessianCheck] begin
    using QuantumEngine.Vibrations: hessian
    using QuantumEngine.Gradients: Evaluator
    S = SCFHessianCheck
    for (mol, name) in ((Fixtures.water_rhf_sto3g_min(), :lda), (Fixtures.water_rhf_sto3g_min(), :pbe0), (Fixtures.nh2_radical(), :pbe))
        hr = hessian(Evaluator(S.method_of(name, mol), "sto-3g"; scf_options = S.OPTIONS), mol; response_tol = 1.0e-11)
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
    using QuantumEngine.SCF: SCFOptions, HartreeFock, KohnSham, PackedJK
    using QuantumEngine.DFT: resolve_functional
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
    @test_throws "vibrations: the functional b2plyp has a PT2 term; the double-hybrid Hessian is not built" hessian(Evaluator(KohnSham(resolve_functional(Val(:b2plyp), Float64), PackedJK()), "sto-3g"), mol)
end

# RIJ takes the fitted and the four-center branch of every term. The invariances as in "scf hessian: h2 smoke", and
# the entries within the fitting error of the unfitted ones, measured 7.0e-5 Ha/bohr² against 1e-3.
@testitem "scf hessian: fitted h2" setup = [Fixtures] begin
    using QuantumEngine.Vibrations: hessian
    using QuantumEngine.SCF: SCFOptions, HartreeFock, PackedJK, RIJ
    using QuantumEngine.Gradients: Evaluator
    using QuantumEngine: build_basis
    mol = Fixtures.h2_rhf_sto3g_min()
    run(jk) = hessian(Evaluator(HartreeFock(jk), "sto-3g"; scf_options = SCFOptions(; energy_tol = 1.0e-10)), mol)
    hr, h0 = run(RIJ(build_basis(mol, "def2-universal-jkfit"))), run(PackedJK())
    H = Matrix(hr.hessian)
    d = maximum(abs, H .- Matrix(h0.hessian))
    println("scf hessian: fitted h2, largest difference from the unfitted Hessian ", d)
    @test maximum(abs(H[i, k] + H[i, 3 + k]) for i in 1:6, k in 1:3) <= 64 * eps() * maximum(abs, H)
    @test 0 < d <= 1.0e-3
end

@testitem "scf hessian: workers" setup = [Fixtures] begin
    using QuantumEngine.Vibrations: hessian, _hessian_workers
    using QuantumEngine.SCF: SCFOptions, HartreeFock, KohnSham, PackedJK, run_workers
    using QuantumEngine.Basis: build_basis
    using QuantumEngine.DFT: resolve_functional
    using QuantumEngine.Gradients: Evaluator
    # The pools of the kernel, the perturbed matrices and the response are open together, so their
    # shares hold `n − 1` threads in all, with or without a kernel.
    for n in 1:16, src in (nothing, :xc)
        w = _hessian_workers(n, src)
        @test all(>=(1), w) && sum(w .- 1) == n - 1 && (isnothing(src) ? w[1] == 1 : true)
    end
    # Every default thread as a worker gives the serial result, for Hartree–Fock and for Kohn–Sham. The Hartree–Fock molecule has the
    # five shells from which on `run_workers` shares the work.
    n = Threads.nthreads(:default)
    @test n >= 2
    opts = SCFOptions(; energy_tol = 1.0e-10)
    for (method, mol) in ((HartreeFock(PackedJK()), Fixtures.water()), (KohnSham(resolve_functional(Val(:lda), Float64), PackedJK()), Fixtures.h2_rhf_sto3g_min()))
        @test run_workers(method, build_basis(mol, "sto-3g"), n) == n
        H1 = Matrix(hessian(Evaluator(method, "sto-3g"; scf_options = opts), mol).hessian)
        Hn = Matrix(hessian(Evaluator(method, "sto-3g"; scf_options = opts, nworkers = n), mol).hessian)
        @test isapprox(Hn, H1; rtol = 1.0e-10)
    end
end

# Water RHF/STO-3G at its minimum, in the options of the oracle's `scf_convergence 1e-10`: its
# Hessian is computed once per process for the per-push items that compare water with the oracle.
@testmodule WaterHessian begin
    using QuantumEngine.Vibrations: hessian
    using QuantumEngine.SCF: SCFOptions, HartreeFock, PackedJK
    using QuantumEngine.Gradients: Evaluator
    using ..Fixtures

    """Whether every entry of `a` and `b` agrees within 8 eps: two runs of one computation differ by the order of a few sums at most."""
    same(a, b) = axes(a) == axes(b) && all(isapprox.(a, b; rtol = 8 * eps(eltype(a))))

    const OPTIONS = SCFOptions(; energy_tol = 1.0e-10, max_iterations = 200)
    evaluator(; kw...) = Evaluator(HartreeFock(PackedJK()), "sto-3g"; scf_options = OPTIONS, kw...)
    const MOL = Fixtures.water_rhf_sto3g_min()
    const RESULT = hessian(evaluator(), MOL)
end

# The five-point comparison of "scf hessian: rhf h2 fd" on water, restricted Hartree–Fock.
@testitem "scf hessian: rhf water fd" tags = [:checks] setup = [Fixtures, FDHessian, SCFHessianCheck] begin
    hr = SCFHessianCheck.check(Fixtures.water_rhf_sto3g_min())
    @test hr.route === :scf
end

# N2 has doubly degenerate occupied πu orbitals: the response and the energy-weighted density
# derivative must not depend on how the SCF resolves the pair.
@testitem "scf hessian: degenerate orbitals" tags = [:checks] setup = [Fixtures, FDHessian, SCFHessianCheck] begin
    # The reference SCF of the FD runs sits at the resolvable floor of the N2 commutator, 3.6e-12.
    ref = SCFHessianCheck.SCFOptions(; energy_tol = 1.0e-12, commutator_tol = 1.0e-11, density_tol = 1.0e-11, max_iterations = 500)
    SCFHessianCheck.check(Fixtures.n2(); reference = ref)
end

@testitem "h2 rhf: one mode" setup = [Fixtures, WaterHessian] begin
    using QuantumEngine.Vibrations: hessian, analyze, thermochemistry
    hr = hessian(WaterHessian.evaluator(), Fixtures.h2_rhf_sto3g_min())
    va = analyze(hr, Fixtures.h2_rhf_sto3g_min())
    th = thermochemistry(va, Fixtures.h2_rhf_sto3g_min(), hr.energy)
    println("h2 rhf: frequency ", va.frequencies_cm, ", zpe ", th.zpe, ", H − U ", th.H - th.U, ", G − H ", th.G - th.H)
    @test length(va.frequencies_cm) == 1
    @test 4000 < only(va.frequencies_cm) < 6000
    @test 0.008 < th.zpe < 0.015
    @test th.H > th.U
    @test th.G < th.H
end

# The frequencies of `hessian` against central differences (h = 1e-3) of the evaluator's own gradient at
# the tight SCF of `SCFHessianCheck.TIGHT`, within the 1 cm⁻¹ of the oracle's frequency row; and against
# the oracle's capture, which is broken at that bound. Measured: QuantumEngine 2169.851, 4139.638 and
# 4390.676 cm⁻¹, within 0.002 cm⁻¹ of the finite differences; the capture has 2175.9902,
# 4141.0987 and 4391.0278: QuantumEngine is 6.14, 1.46 and 0.35 cm⁻¹ below it. The capture's
# numerical Hessian restarts each displaced SCF from the reference density and stops on |ΔE| < 1e-10;
# the same procedure on the evaluator's gradient moves the bend to 2170.49 cm⁻¹ only, so the cause is
# not established (parity.md).
@testitem "water rhf: frequencies" setup = [Fixtures, FDHessian, SCFHessianCheck, WaterHessian, OracleHarness] begin
    using QuantumEngine.Vibrations: analyze
    mol = WaterHessian.MOL
    va = analyze(WaterHessian.RESULT, mol; average_masses = true)
    ev = m -> WaterHessian.evaluator(; scf_options = SCFHessianCheck.TIGHT)(m)
    Hfd = FDHessian.fd_hessian(ev, mol; h = 1.0e-3)[1]
    vfd = analyze((Hfd .+ Hfd') ./ 2, mol; average_masses = true)
    tol = OracleHarness.tolerance("h2_rhf_sto3g_freq", "frequencies")
    println("water rhf frequencies: ", va.frequencies_cm, ", FD ", vfd.frequencies_cm)
    @test length(va.frequencies_cm) == 3
    @test all(abs.(va.frequencies_cm .- vfd.frequencies_cm) .<= tol)
end

# The oracle's stored Hessians (the `hessian_total` records of `bench/results/oracle_cache`) and what a common translation
# and a rotation of all atoms leave of a Hessian.
@testmodule RigidInvariance begin
    using QuantumEngine
    using QuantumEngine.IO: parse_json_value, JSONValue

    member(v::JSONValue, k) = v.items[findfirst(==(k), v.keys)]

    # The Hessians of `case`/STO-3G Hartree–Fock, one per build and thread count, in the C-PCM or in the gas phase.
    function stored(case; solvated)
        dir = joinpath(pkgdir(QuantumEngine), "bench", "results", "oracle_cache")
        found = Matrix{Float64}[]
        for file in readdir(dir; join = true)
            text = read(file, String)
            occursin("\"hessian_total\"", text) && occursin("\"$case\"", text) || continue
            r = parse_json_value(text)
            ("solvation" in member(r, "key").keys) == solvated || continue
            rows = member(last(member(r, "lines").items), "hessian").items
            push!(found, [x.items[j].num for x in rows, j in eachindex(rows)])
        end
        return found
    end

    # The largest `|Σ_b H[a i, b j]|`: zero for the derivative of any gradient that depends on the geometry alone.
    translation(H) = maximum(abs(sum(H[i, j:3:end])) for i in axes(H, 1), j in 1:3)

    # `RᵀHR` for the rotation `R` of the atoms at `X` about the x axis through `c`, and `RᵀR`. At a geometry of gradient `G`
    # an exact Hessian gives `Σ_a (y_a G_ya + z_a G_za)`, zero at a stationary point.
    function rotation(H, X, c)
        R = vec(vcat(zeros(1, size(X, 2)), c[3] .- X[3:3, :], X[2:2, :] .- c[2]))
        return R' * H * R, R' * R
    end
    rotation_of_gradient(G, X, c) = sum(G[2:3, :] .* (X[2:3, :] .- c[2:3]))
end

# The oracle's gas-phase Hessian of water is not that of a function of the geometry: moving or turning the whole molecule
# changes its gradient by more than the frequency tolerance, carried to the lightest atom, allows. Its frequencies are
# therefore a defect of the capture (`parity.md`). Its Hessians of H2 and of water in the C-PCM pass the same test.
@testitem "water rhf: oracle hessian invariance" setup = [Fixtures, RigidInvariance, WaterHessian, OracleHarness] begin
    using QuantumEngine.Vibrations: analyze, masses
    using LinearAlgebra: Symmetric
    using .RigidInvariance: stored, translation, rotation, rotation_of_gradient
    using .OracleHarness: reference_vector, tolerance
    mol = WaterHessian.MOL
    m = masses(mol; average = true)
    X = [a.position[k] for k in 1:3, a in mol.atoms]
    c = X * m ./ sum(m)
    τ = tolerance("h2_rhf_sto3g_freq", "eigenvalues") * minimum(m)
    gas, solvated, h2 = stored("water_min"; solvated = false), stored("water_min"; solvated = true), stored("h2_min"; solvated = false)
    @test length(gas) == length(solvated) == length(h2) == 4
    for H in gas
        rot, RR = rotation(H, X, c)
        println("oracle water: translation ", translation(H), ", rotation ", rot, " against ", τ, " and ", τ * RR)
        @test translation(H) > τ && rot > τ * RR
        # The capture is the spectrum of this matrix, to its printed digits.
        va = analyze(Symmetric((H + H') / 2), mol; average_masses = true)
        @test all(abs.(va.frequencies_cm .- reference_vector("water_rhf_sto3g_freq", "frequencies")) .<= 6.0e-5)
    end
    @test all(H -> translation(H) < τ / 100, solvated) && all(H -> translation(H) < τ / 100, h2)
    # QuantumEngine's. The rotation leaves the term of the small gradient at the fixture (-1.1e-6, equal to 5e-11).
    hr = WaterHessian.RESULT
    H = Matrix(hr.hessian)
    bound = (64 * eps() + 3 * hr.residual) * maximum(abs, H)
    rot, RR = rotation(H, X, c)
    g = rotation_of_gradient(hr.gradient, X, c)
    println("QuantumEngine water: translation ", translation(H), ", rotation ", rot, ", that of the gradient ", g, ", bound ", bound)
    @test translation(H) <= bound
    @test abs(rot) < τ * RR / 100 && abs(rot - g) <= abs(g) / 100
end

# The gradient of the fixture's method against differences of the SCF energy alone, at the fixture and off the minimum, where
# it is not small: the finite differences of the gradient in the items above cannot see an error of the gradient itself.
@testitem "water rhf: gradient against energies" setup = [Fixtures, TwoElectron, HFGrad, DirFD, WaterHessian] begin
    using QuantumEngine.SCF: CoreGuess
    for (mol, name) in ((WaterHessian.MOL, "at the minimum"), (DirFD.displaced(WaterHessian.MOL, DirFD.direction(WaterHessian.MOL), 0.1), "0.1 bohr off"))
        res, scf = HFGrad.hf_gradient(mol, :packed; basis = "sto-3g")
        run(m, guess) = HFGrad.run_hf(m, :packed; basis = "sto-3g", guess)[1]
        r = DirFD.report("water sto-3g " * name, DirFD.fd_directional(mol, permutedims(res.total), scf, run, CoreGuess()))
        @test r.ratio <= 1 && r.worst <= 1.0e-6
    end
end

# The asymmetry of the Hessian before it is averaged with its transpose. Measured: 0.93 eps ‖H‖ against 1e3.
@testitem "water rhf: symmetry" setup = [Fixtures, WaterHessian] begin
    using QuantumEngine.Vibrations: _hessian_parts
    H = first(_hessian_parts(WaterHessian.evaluator(), WaterHessian.MOL, 1.0e-8, 50, true))
    asym = maximum(abs, H .- H')
    println("water rhf: |H − Hᵀ| = ", asym, " = ", asym / (eps() * maximum(abs, H)), " eps ‖H‖")
    @test asym <= 1.0e3 * eps() * maximum(abs, H)
end

# Measured: the six smallest |ν| are 5e-6, 3e-5, 5e-5, 1.93, 2.09 and 2.32 cm⁻¹ against 5.
@testitem "water rhf: rigid motions" setup = [Fixtures, WaterHessian] begin
    using QuantumEngine.Vibrations: analyze
    va = analyze(WaterHessian.RESULT, WaterHessian.MOL; project = false)
    small = sort(abs.(va.frequencies_cm))[1:6]
    println("water rhf: six smallest |ν| ", small, " cm⁻¹")
    @test all(<(5), small)
end

# Measured: 7.236, 44.279 and 29.967 km/mol against 7.2885, 44.2265 and 29.963; the largest relative
# difference is 0.72% against 5%.
@testitem "water rhf: oracle ir" setup = [Fixtures, WaterHessian, OracleHarness] begin
    using QuantumEngine.Vibrations: analyze, ir_intensities
    using .OracleHarness: reference_vector, tolerance
    case = "water_rhf_sto3g_spectroscopy"
    va = analyze(WaterHessian.RESULT, WaterHessian.MOL; average_masses = true)
    I = ir_intensities(WaterHessian.RESULT, va)
    ref = reference_vector(case, "ir_intensities")
    tol = tolerance(case, "ir_intensities")
    println("water rhf ir: ", I, " against ", ref, ", largest relative difference ", maximum(abs.(I .- ref) ./ ref))
    @test length(I) == length(ref)
    @test all(abs.(I .- ref) .<= tol .* ref)
end

# The oracle's printed frequencies through `thermochemistry`. The oracle classifies water as a linear
# rotor (its smallest moment is below 1e-45 kg m²) and uses the largest moment: the values that hold
# the rotor are checked against that formula evaluated here, with the rotor energy RT for 3RT/2 and
# the entropy R (ln(8π² I_max kT / (σ h²)) + 1). Measured: s_rot 28.67126 against 28.6713, s_total 173.47798
# against 173.478, U -74.939146 (to 4e-7), H -74.938201 and G -74.957901 (to 5e-7); QE's nonlinear s_rot is
# 44.6563 and G -74.959245. H2 matches every printed value, s_vib 7e-10 against 0.
@testitem "water rhf: oracle thermochemistry" setup = [Fixtures, WaterHessian, OracleHarness] begin
    using QuantumEngine.Vibrations: thermochemistry, masses, principal_moments
    using QuantumEngine.System: Atom, Molecule
    using QuantumEngine.Units
    using .OracleHarness: reference, reference_vector, tolerance
    h2 = Fixtures.h2_rhf_sto3g_min()
    water = Fixtures.water_rhf_sto3g_min()
    E_water = WaterHessian.RESULT.energy
    case = "water_rhf_sto3g_freq"
    th = thermochemistry(reference_vector(case, "frequencies"), water, E_water; average_masses = true, symmetry_number = 2)
    for (k, v) in (("zpe", th.zpe), ("s_trans", th.S.trans), ("s_vib", th.S.vib), ("s_elec", th.S.elec))
        println("water thermo ", k, ": ", v, " against ", reference(case, k))
        @test abs(v - reference(case, k)) <= tolerance(case, k)
    end
    # The oracle's linear-rotor branch, from the constants and the largest principal moment.
    T, σ = 298.15, 2.0
    I3 = principal_moments(water, masses(water; average = true))[3]
    R, NAEh = Units.GAS_CONSTANT_R, Units.AVOGADRO_NA * Units.HARTREE_TO_JOULE
    kT = Units.BOLTZMANN_K * T
    q = 8π^2 * kT * I3 * Units.AMU_TO_KG * Units.BOHR_TO_METER^2 / Units.PLANCK_H^2
    s_rot = R * (log(q / σ) + 1)
    s_total = th.S.total - th.S.rot + s_rot
    U = th.U - R * T / 2 / NAEh
    Hh = U + R * T / NAEh
    G = Hh - T * s_total / NAEh
    for (k, v, mine, tol) in (
            ("s_rot", s_rot, th.S.rot, tolerance("h2_rhf_sto3g_freq", "s_rot")),
            ("s_total", s_total, th.S.total, tolerance("h2_rhf_sto3g_freq", "s_total")),
            ("internal_energy", U, th.U, tolerance("h2_rhf_sto3g_freq", "internal_energy")),
            ("enthalpy", Hh, th.H, tolerance("h2_rhf_sto3g_freq", "enthalpy")),
            ("gibbs", G, th.G, tolerance("h2_rhf_sto3g_freq", "gibbs")),
        )
        ref = OracleHarness.case_table(case)[k]
        println("water thermo defect ", k, ": oracle ", ref, ", linear branch here ", v, ", QE nonlinear ", mine)
        @test abs(v - ref) <= tol
    end
    # H2 is linear: every printed value.
    case = "h2_rhf_sto3g_freq"
    th = thermochemistry(reference_vector(case, "frequencies"), h2, -1.1175058828; average_masses = true, symmetry_number = 2)
    for (k, v) in (
            ("zpe", th.zpe), ("internal_energy", th.U), ("enthalpy", th.H), ("gibbs", th.G), ("s_trans", th.S.trans),
            ("s_rot", th.S.rot), ("s_vib", th.S.vib), ("s_elec", th.S.elec), ("s_total", th.S.total),
        )
        println("h2 thermo ", k, ": ", v, " against ", reference(case, k))
        @test abs(v - reference(case, k)) <= tolerance(case, k)
    end
end

# Two runs at each worker count agree.
@testitem "scf hessian: deterministic" tags = [:checks] setup = [Fixtures, WaterHessian] begin
    using QuantumEngine.Vibrations: hessian
    # The pools open at one time share `nworkers` threads, so the counts up to the session's default
    # threads run.
    for nw in filter(<=(Threads.nthreads(:default)), (1, 2, 4))
        a = hessian(WaterHessian.evaluator(; nworkers = nw), WaterHessian.MOL)
        b = hessian(WaterHessian.evaluator(; nworkers = nw), WaterHessian.MOL)
        @test all(f -> WaterHessian.same(f(a), f(b)), (h -> h.hessian.data, h -> h.apt, h -> h.energy, h -> h.gradient))
    end
end

@testitem "scf hessian: failures" setup = [Fixtures, WaterHessian] begin
    using QuantumEngine.Vibrations: hessian
    using QuantumEngine.SCF: SCFOptions, HartreeFock, KohnSham, PackedJK, RIJ, WithField
    using QuantumEngine.DFT: resolve_functional
    using QuantumEngine.Gradients: Evaluator
    using QuantumEngine.System: Atom, Molecule
    using QuantumEngine: build_basis
    using StaticArrays: SVector
    mol = Fixtures.h2_rhf_sto3g_min()
    ev = WaterHessian.evaluator()
    # The SCF out of iterations, and a response that stops short of its tolerance.
    @test_throws "not converged" hessian(Evaluator(HartreeFock(PackedJK()), "sto-3g"; scf_options = SCFOptions(; max_iterations = 1)), mol)
    @test_throws "raise response_maxiter (now 1)" hessian(ev, WaterHessian.MOL; response_maxiter = 1)
    # Refused before the SCF: one iteration would throw `SCFNotConverged`.
    ghost = Molecule([mol.atoms; Atom("H@", [0.0, 0.0, 5.0])])
    @test_throws "atom 3 is a ghost" hessian(WaterHessian.evaluator(; scf_options = SCFOptions(; max_iterations = 1)), ghost)
    @test_throws "the Hessian needs whole occupations, the SCF options ask for the smearing fermi_dirac" hessian(Evaluator(HartreeFock(PackedJK()), "sto-3g"; scf_options = SCFOptions(; max_iterations = 1, smearing = :fermi_dirac, smearing_width = 0.01)), mol)
    fitted = Evaluator(HartreeFock(RIJ(build_basis(WaterHessian.MOL, "def2-universal-jkfit"))), "sto-3g"; scf_options = SCFOptions(; max_iterations = 1), memory_limit_bytes = 10_000)
    @test_throws "the Hessian with density fitting needs the three-center integrals in memory" hessian(fitted, WaterHessian.MOL)
    @test_throws "the double-hybrid Hessian is not built" hessian(Evaluator(KohnSham(resolve_functional(Val(:b2plyp), Float64), PackedJK()), "sto-3g"), mol)
    @test_throws "the gradient of a WithField method is not built" hessian(Evaluator(WithField(HartreeFock(PackedJK()), SVector(0.0, 0.0, 1.0e-3)), "sto-3g"), mol)
end

# The atoms as a `view` and as an `OffsetVector` give the results of the `Vector` (8 eps, a repeated run), counted from 1.
@testitem "scf hessian: generic" setup = [Fixtures, WaterHessian] begin
    using QuantumEngine.Vibrations: hessian
    using QuantumEngine.System: Molecule
    using OffsetArrays: OffsetVector
    mol = Fixtures.h2_rhf_sto3g_min()
    ref = hessian(WaterHessian.evaluator(), mol)
    for atoms in (view(copy(mol.atoms), 1:2), OffsetVector(mol.atoms, -1))
        hr = hessian(WaterHessian.evaluator(), Molecule(atoms))
        @test all(isapprox.(hr.hessian, ref.hessian; rtol = 8eps())) && all(isapprox.(hr.gradient, ref.gradient; rtol = 8eps())) && all(isapprox.(hr.apt, ref.apt; rtol = 8eps())) && isapprox(hr.energy, ref.energy; rtol = 8eps())
        @test axes(hr.hessian) == axes(ref.hessian) && axes(hr.gradient) == axes(ref.gradient) && axes(hr.apt) == axes(ref.apt)
    end
end

@testitem "scf hessian: kohn-sham word" setup = [Fixtures] begin
    using QuantumEngine.Vibrations: hessian
    using QuantumEngine.SCF: SCFOptions, KohnSham, KohnShamWord, KOHN_SHAM_WORDS, PackedJK
    using QuantumEngine.DFT: resolve_functional
    using QuantumEngine.Gradients: Evaluator
    word(name) = findfirst(==(Val(name)), KOHN_SHAM_WORDS)
    # The word of a functional gives the Hessian of the functional itself.
    mol = Fixtures.h2_rhf_sto3g_min()
    opts = SCFOptions(; energy_tol = 1.0e-10)
    H = Matrix(hessian(Evaluator(KohnShamWord(word(:lda), PackedJK()), "sto-3g"; scf_options = opts), mol).hessian)
    Hs = Matrix(hessian(Evaluator(KohnSham(resolve_functional(Val(:lda), Float64), PackedJK()), "sto-3g"; scf_options = opts), mol).hessian)
    @test all(isapprox.(H, Hs; rtol = 8eps()))
    @test_throws "vibrations: the functional b2plyp has a PT2 term; the double-hybrid Hessian is not built" hessian(Evaluator(KohnShamWord(word(:b2plyp), PackedJK()), "sto-3g"), mol)
    @test_throws "scf: no exchange-correlation slot 0" QuantumEngine.SCF._on_slot(identity, (), 0, 1)
end

# A word's Hessian is that of its functional where the finite-difference items above check the functional: an unrestricted
# hybrid with fitted exchange, a restricted meta-GGA and an unrestricted GGA in a solvent. The unrestricted meta-GGA is
# checked here against finite differences along one direction.
@testitem "scf hessian: words of every kind" tags = [:checks] setup = [Fixtures, FDHessian, SCFHessianCheck, SolvatedGradients] begin
    using QuantumEngine.Vibrations: hessian
    using QuantumEngine.SCF: SCFOptions, KohnSham, KohnShamWord, KOHN_SHAM_WORDS, PackedJK, RIJK, WithSolvation
    using QuantumEngine.DFT: resolve_functional
    using QuantumEngine.Gradients: Evaluator
    using QuantumEngine: build_basis
    opts = SCFOptions(; energy_tol = 1.0e-10)
    h2, h3 = Fixtures.h2_rhf_sto3g_min(), Fixtures.h3_ts_guess()
    solvent = SolvatedGradients.options(; switching = :iswig)
    for (name, mol, jk, o) in ((:pbe0, h3, RIJK(build_basis(h3, "sto-3g")), nothing), (:tpss, h2, PackedJK(), nothing), (:pbe, h3, PackedJK(), solvent))
        wrap(m) = isnothing(o) ? m : WithSolvation(m, o)
        word = KohnShamWord(findfirst(==(Val(name)), KOHN_SHAM_WORDS), jk)
        spec = KohnSham(resolve_functional(Val(name), Float64), jk)
        a, b = map(m -> hessian(Evaluator(wrap(m), "sto-3g"; aux_basis = "sto-3g", scf_options = opts), mol), (word, spec))
        println("word ", name, ": largest difference ", maximum(abs, a.hessian - b.hessian))
        @test all(isapprox.(a.hessian, b.hessian; rtol = 8eps(), atol = 1.0e-13)) && all(isapprox.(a.apt, b.apt; rtol = 8eps(), atol = 1.0e-13))
    end
    SCFHessianCheck.check_direction(h3; name = :tpss)
end

# The frequencies of ethylene in HF/6-31G* at its own minimum against Table I of J. A. Pople, R. Krishnan, H. B. Schlegel and
# J. S. Binkley, Int. J. Quantum Chem. Symp. 13, 225 (1979), in ascending order: another program, from the geometry to the
# frequencies. The tolerance is one unit of the printed digit; the largest difference measured is 0.07 cm⁻¹.
@testitem "scf hessian: ethylene of 1979" tags = [:checks] begin
    using QuantumEngine.Geometry: optimize, OptimizationOptions
    using QuantumEngine.Gradients: Evaluator
    using QuantumEngine.SCF: HartreeFock, PackedJK, SCFOptions
    using QuantumEngine.System: Atom, Molecule
    using QuantumEngine.Units: ANGSTROM_TO_BOHR
    using QuantumEngine.Vibrations: analyze, hessian
    table = [897.0, 1095.0, 1099.4, 1154.9, 1352.5, 1496.9, 1610.2, 1856.2, 3320.9, 3344.2, 3394.6, 3420.7]
    atoms(X) = Molecule([Atom(s, X[:, k]) for (k, s) in enumerate(("C", "C", "H", "H", "H", "H"))])
    # The printed geometry: C=C 1.317 Å along z, C–H 1.076 Å, H–C–H 116.4°.
    x, z = 1.076 * sind(58.2), 1.317 / 2 + 1.076 * cosd(58.2)
    start = atoms(ANGSTROM_TO_BOHR .* [0 0 x -x x -x; 0 0 0 0 0 0; 1.317 / 2 -1.317 / 2 z z -z -z])
    ev = Evaluator(HartreeFock(PackedJK()), "6-31g*"; scf_options = SCFOptions(; energy_tol = 1.0e-10, max_iterations = 200))
    res = optimize(ev, start; options = OptimizationOptions{Float64}(; grad_tol = 1.0e-6, rms_grad_tol = 1.0e-6, energy_tol = 1.0e-10))
    mol = atoms(res.geometry)
    ν = sort(analyze(hessian(ev, mol; dipole = false), mol).frequencies_cm)
    println("ethylene 1979: largest difference ", maximum(abs, ν .- table), " cm⁻¹")
    @test res.converged && length(ν) == 12
    @test all(abs.(ν .- table) .<= 0.1)
end

@testitem "scf hessian: word from input, water pbe" tags = [:checks] setup = [OracleHarness, FDHessian] begin
    using QuantumEngine.Vibrations: freq_from_input, analyze
    using QuantumEngine.SCF: SCFOptions, KohnSham, PackedJK
    using QuantumEngine.DFT: resolve_functional, grid_level_spec
    using QuantumEngine.Gradients: Evaluator
    using QuantumEngine.Input: molecule, parse_inp
    using .OracleHarness: case_input, frequencies, ORACLE_DIR
    using .FDHessian: fd_hessian
    case = "water_pbe_631g_spectroscopy"
    text = replace(case_input(case), "run_mode spectroscopy" => "run_mode freq")
    mktempdir() do dir
        path = joinpath(dir, "water.inp")
        write(path, text)
        r = freq_from_input(path)
        ν = r.analysis.frequencies_cm
        # Central differences of the tight gradient of the same functional and grid.
        mol = molecule(parse_inp(text; source = "water.inp").input)
        tight = SCFOptions(; energy_tol = 1.0e-12, commutator_tol = 1.0e-10, density_tol = 1.0e-10, max_iterations = 300)
        ev = Evaluator(KohnSham(resolve_functional(Val(:pbe), Float64), PackedJK(); grid = grid_level_spec(1)), "6-31g"; scf_options = tight)
        Hfd, _ = fd_hessian(ev, mol; h = 1.0e-3)
        νfd = analyze((Hfd .+ Hfd') ./ 2, mol; average_masses = true).frequencies_cm
        println("word water pbe: QE ", ν, ", FD ", νfd)
        @test length(ν) == 3 && all(abs.(ν .- νfd) .<= 1.0)
        # The capture differs by up to 3.6 cm⁻¹ (QE − capture −3.61, +1.65, −3.63); the oracle's PBE
        # gradient carries a known AO-screening defect (parity.md), and the cause of this difference
        # is not established.
        ref = frequencies(read(joinpath(ORACLE_DIR, "captured", case * ".log"), String))
        @test_broken all(abs.(ν .- ref) .<= 1.0)
    end
end
