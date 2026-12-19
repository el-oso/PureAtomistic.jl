# The Kohn-Sham gradient of a converged SCF: the components against their kernels, the oracle's
# gradients, the translational and rotational invariance, the Hartree-Fock limit, Float32, a worker
# count, the errors and the StrictMode policy. The central-difference items are in
# gradients_ks_fd_tests.jl, gradients_ks_fd2_tests.jl and gradients_uks_tests.jl, which use the
# test module below.

@testmodule KSGrad begin
    using QuantumEngine
    using QuantumEngine.System: Atom, Molecule
    using QuantumEngine.SCF: SCFState, SCFOptions, resume_scf, KohnSham, RestrictedReference, UnrestrictedReference, DefaultGuess
    using QuantumEngine.DFT: resolve_functional, grid_level_spec, AtomicGridSpec
    using QuantumEngine.Gradients: gradient
    using QuantumEngine.SCF: SADGuess
    using ..TwoElectron: path_of, oh_radical, fd_check
    using ..HFGrad: moved

    export run_ks, ks_energy, ks_gradient, rotation, grid_level_spec, fd_oh

    """
        run_ks(mol, name, path; basis, grid, ref, guess) -> (scf, builder, bs)

    The converged run of `KohnSham` with the functional `name` on the J/K path `path` and `grid`, at the tight
    tolerances of the finite-difference items: restricted for a singlet, unrestricted otherwise.
    """
    function run_ks(
            mol, name::Symbol, path::Symbol; basis = "6-31g*", grid = grid_level_spec(3), guess = DefaultGuess(),
            ref = mol.multiplicity == 1 ? RestrictedReference() : UnrestrictedReference(), max_iterations = 300,
            energy_tol = 1.0e-12,
        )
        bs = build_basis(mol, basis)
        opts = SCFOptions(; max_iterations, energy_tol, commutator_tol = 1.0e-9, density_tol = 1.0e-10)
        m = KohnSham(resolve_functional(Val(name), Float64), path_of(path, mol); grid)
        st = SCFState(ref, mol, bs, m; options = opts, guess)
        scf = try
            resume_scf(st)
        finally
            close(st)
        end
        return scf, st.builder, bs
    end

    ks_energy(mol, name, path; kw...) = run_ks(mol, name, path; kw...)[1].energy

    function ks_gradient(mol, name, path; kw...)
        scf, b, bs = run_ks(mol, name, path; kw...)
        return gradient(mol, bs, scf, b), scf
    end

    """
        fd_oh(coords) -> (worst, ratio, noise, drift)

    The `TwoElectron.fd_check` of the unrestricted RI-J PBE gradient of the OH radical (6-31G*) on 75 radial
    shells and 770 Lebedev points for the coordinates `coords`, with the superposition of atomic densities
    as the second guess; `drift` is the largest entry of the sum of the gradient over the atoms. OH is a Π
    state, whose rotation about the bond axis is flat to 5e-11 Ha only on 770 Lebedev points (docs/src/scf.md).
    """
    function fd_oh(coords)
        oh = oh_radical()
        grid = AtomicGridSpec(75, 770)
        res, _ = ks_gradient(oh, :pbe, :rij; basis = "6-31g*", grid)
        E(a, k, s) = ks_energy(moved(oh, a, k, s), :pbe, :rij; basis = "6-31g*", grid)
        E2(a, k, s) = ks_energy(moved(oh, a, k, s), :pbe, :rij; basis = "6-31g*", grid, guess = SADGuess())
        return (fd_check(E, permutedims(res.total), coords; other = E2)..., maximum(abs, sum(res.total; dims = 2)))
    end

    "The rotation by `θ` about the unit axis `k` (1, 2 or 3)."
    function rotation(k::Int, θ)
        c, s = cos(θ), sin(θ)
        k == 1 && return [1.0 0.0 0.0; 0.0 c -s; 0.0 s c]
        k == 2 && return [c 0.0 s; 0.0 1.0 0.0; -s 0.0 c]
        return [c -s 0.0; s c 0.0; 0.0 0.0 1.0]
    end
end

@testitem "ks gradient: components" setup = [Fixtures, TwoElectron, HFGrad, KSGrad] begin
    using QuantumEngine.DFT: XCGradientWorkspace, xc_gradient!
    using QuantumEngine.Gradients: TwoElectronGradientWorkspace, two_electron_gradient!
    using QuantumEngine.SCF: exact_exchange
    for (mol, name, grid) in (
            (Fixtures.water(), :pbe0, KSGrad.grid_level_spec(1)), (Fixtures.o2_triplet(), :b3lyp, KSGrad.grid_level_spec(1)),
        )
        # `energy_tol = 2e-12`: O2's resolvable floor in Float64 is 1.01e-12.
        scf, b, bs = KSGrad.run_ks(mol, name, :packed; basis = "6-31g", grid, energy_tol = 2.0e-12)
        res = QuantumEngine.Gradients.gradient(mol, bs, scf, b)
        nat = length(mol.atoms)
        # Each exchange-correlation component equals the kernel on the builder's grid and the SCF densities.
        xcw = XCGradientWorkspace(QuantumEngine.DFT.XCSpec(b.xc.ws.name, b.xc.ws.job.f, b.xc.ws.family), b.xc.ws.job.grid, bs, mol)
        G = zeros(nat, 3)
        xc_gradient!(G, xcw, scf.density...)
        @test res.components.xc == permutedims(xcw.xc)
        @test res.components.xc_weight == permutedims(xcw.xc_weight)
        close(xcw)
        # The two-electron component carries the exchange fraction of the functional.
        tw = TwoElectronGradientWorkspace(b.hf, bs)
        fill!(G, 0)
        two_electron_gradient!(G, tw, scf, exact_exchange(b))
        @test res.components.two_electron == permutedims(G)
        close(tw)
        @test exact_exchange(b) < 1
        @test res.total == res.components.nuclear .+ res.components.one_electron .+ res.components.pulay .+ res.components.two_electron .+
            res.components.xc .+ res.components.xc_weight
        # The weight term is load-bearing: it is nonzero.
        @test maximum(abs, res.components.xc_weight) > 1.0e-4
    end
end

@testitem "ks gradient: oracle" setup = [Fixtures, TwoElectron, HFGrad, KSGrad] begin
    using TOML
    using LinearAlgebra: norm
    using QuantumEngine.System: Atom, Molecule
    using QuantumEngine.Units: ANGSTROM_TO_BOHR
    refs = TOML.parsefile(joinpath(pkgdir(QuantumEngine), "test", "oracle", "references.toml"))["gradient"]
    function molecule_of(t)
        atoms = map(split(strip(t["geometry"]), '\n')) do line
            f = split(line)
            Atom(String(f[1]), [parse(Float64, x) * ANGSTROM_TO_BOHR for x in f[2:4]])
        end
        return Molecule(atoms; charge = t["charge"], multiplicity = t["multiplicity"])
    end
    # Class (c) pins, measured: the largest |G − G_oracle| of the total (Ha/bohr) is 4.0e-5 (water PBE),
    # 6.1e-5 (PBE0), 3.6e-5 (B3LYP), 4.0e-5 (RI-J PBE), 3.6e-5 (O2 PBE) and 4.1e-5 (O2 B3LYP); that of the sum
    # of the exchange-correlation components, relative to its largest entry, 9.4e-5, 1.2e-4, 7.1e-5, 9.4e-5,
    # 8.3e-5 and 7.1e-5. The oracle's AO screening (|φ| > 1e-15, dft_ks_oracle_tests.jl) moves its
    # energies from ours by 1.5e-6 (water PBE), 6.0e-7 (B3LYP) and 1.5e-5 and 2.9e-5 Ha (O2), and its
    # exchange-correlation gradient with them. Each pin is about twice the measured value.
    for (case, pin, pinxc, path) in (
            ("water_pbe_631g", 8.0e-5, 1.9e-4, :packed), ("water_pbe0_631g", 1.2e-4, 2.5e-4, :packed), ("water_b3lyp_631g", 7.0e-5, 1.4e-4, :packed),
            ("water_rij_pbe_631g_universal", 8.0e-5, 1.9e-4, :rij), ("o2_uks_pbe_631g", 7.0e-5, 1.7e-4, :packed),
            ("o2_uks_b3lyp_631g", 8.0e-5, 1.4e-4, :packed),
        )
        t = refs[case]
        mol = molecule_of(t)
        res, scf = KSGrad.ks_gradient(
            mol, Symbol(t["method"]), path; basis = t["basis"], grid = KSGrad.grid_level_spec(t["grid_level"]), max_iterations = 1000,
            energy_tol = 2.0e-12,
        )
        worst = maximum(abs, vec(res.total) .- t["gradient"])
        xc = vec(res.components.xc .+ res.components.xc_weight)
        dxc = maximum(abs, xc .- t["xc"]) / max(1.0, maximum(abs, t["xc"]))
        println("ks gradient oracle $(case): max |G − G_oracle| = $(worst), xc relative = $(dxc), energy difference = $(scf.energy - t["energy"])")
        @test worst <= pin
        @test dxc <= pinxc
    end
    # The first step of the oracle's optimization (water PBE/6-31G, grid level 1) prints |grad| = 4.746e-2, the
    # Euclidean norm of the nine gradient entries of its own capture; ours at the same geometry agrees to 1e-4.
    t = refs["water_pbe_631g"]
    res, _ = KSGrad.ks_gradient(molecule_of(t), :pbe, :packed; basis = "6-31g", grid = KSGrad.grid_level_spec(1))
    @test abs(norm(t["gradient"]) - 4.746e-2) <= 1.0e-4  # the printed value is the norm of the capture
    println("ks gradient oracle: |grad| = ", norm(res.total), " against 4.746e-2")
    @test abs(norm(res.total) - 4.746e-2) <= 1.0e-4
end

@testitem "ks gradient: invariance" setup = [Fixtures, TwoElectron, HFGrad, KSGrad] begin
    using LinearAlgebra: cross
    using QuantumEngine.System: Atom, Molecule
    mol = Fixtures.water()
    kw = (basis = "6-31g", grid = KSGrad.grid_level_spec(1))
    res, _ = KSGrad.ks_gradient(mol, :pbe, :packed; kw...)
    # A rigid translation changes the grid only by the same translation.
    shifted = Molecule([Atom(a.symbol, a.position .+ [0.4, -0.7, 0.9]) for a in mol.atoms])
    res2, _ = KSGrad.ks_gradient(shifted, :pbe, :packed; kw...)
    println("ks gradient translation: ", maximum(abs, res2.total .- res.total))
    @test maximum(abs, res2.total .- res.total) <= 1.0e-10
    # A Lebedev grid is not rotationally invariant, so the energy changes under a rigid rotation and its
    # torque is not zero: the torque Σ_A R_A × G_A about axis n equals the derivative of the energy under a
    # rotation about n, checked by central differences (steps h and 2h of 1e-4 rad, Richardson estimate of
    # the truncation error, the noise of two converged runs from different guesses). Measured on water at grid
    # level 1: the torque is below 2e-15 on each axis and the central differences are 7e-11, 0 and 4e-10, within
    # their noise (the ripple of the grid under rotation is below the noise of the energy).
    τ = sum(cross(mol.atoms[A].position, res.total[:, A]) for A in 1:3)
    h = 1.0e-4
    for k in 1:3
        E(θ, guess = QuantumEngine.SCF.DefaultGuess()) =
            KSGrad.ks_energy(HFGrad.rotated(mol, KSGrad.rotation(k, θ)), :pbe, :packed; kw..., guess)
        g(s) = (E(s) - E(-s)) / 2s
        δE = max(abs(E(h) - E(h, QuantumEngine.SCF.CoreGuess())), abs(E(-h) - E(-h, QuantumEngine.SCF.CoreGuess())))
        g1, g2 = g(h), g(2h)
        t = abs(g2 - g1) / 3
        println("ks gradient torque axis $(k): analytic = $(τ[k]), FD = $(g1), t = $(t), δE/h = $(δE / h)")
        @test abs(τ[k] - g1) <= 2 * (t + δE / h)
    end
end

@testitem "ks gradient: rhf limit" setup = [Fixtures, TwoElectron, HFGrad, KSGrad] begin
    using QuantumEngine.Gradients: gradient
    using QuantumEngine.SCF: RestrictedReference, UnrestrictedReference
    for (mol, path, ref) in ((Fixtures.water(), :packed, RestrictedReference()), (TwoElectron.oh_radical(), :direct, UnrestrictedReference()))
        scf, b, bs = KSGrad.run_ks(mol, :rhf, path; basis = "6-31g")
        @test isnothing(b.xc)
        res = gradient(mol, bs, scf, b)
        # The same result through the Hartree-Fock builder of the Kohn-Sham builder: `==`.
        hf = gradient(mol, bs, scf, b.hf)
        @test res.total == hf.total
        @test res.components == hf.components
        @test all(iszero, res.components.xc) && all(iszero, res.components.xc_weight)
        # A Hartree-Fock run of the same system and path (a separate SCF, both converged to 1e-12 Ha).
        ref_res, _ = HFGrad.hf_gradient(mol, path; ref, max_iterations = 1000)
        d = maximum(abs, res.total .- ref_res.total)
        println("ks gradient rhf limit: max |G_KS(rhf) − G_HF| = ", d)
        @test d <= 1.0e-12  # class (c): measured 0.0 (the same orbitals and densities)
    end
end

@testitem "ks gradient: float32 and workers" setup = [Fixtures, TwoElectron, HFGrad, KSGrad] begin
    using QuantumEngine
    using QuantumEngine.System: Atom, Molecule
    using QuantumEngine.SCF: SCFState, resume_scf, KohnSham, DirectJK, RestrictedReference
    using QuantumEngine.DFT: resolve_functional, grid_level_spec
    using QuantumEngine.Gradients: gradient
    mol = Fixtures.water()
    res64, scf64 = KSGrad.ks_gradient(mol, :pbe0, :direct; basis = "6-31g", grid = grid_level_spec(1))
    mol32 = Molecule([Atom(a.symbol, Float32.(a.position)) for a in mol.atoms])
    bs32 = build_basis(mol32, "6-31g", Float32)
    st = SCFState(RestrictedReference(), mol32, bs32, KohnSham(resolve_functional(Val(:pbe0), Float32), DirectJK(); grid = grid_level_spec(1)))
    scf32 = try
        resume_scf(st)
    finally
        close(st)
    end
    res32 = gradient(mol32, bs32, scf32, st.builder)
    d = maximum(abs.(Float64.(res32.total) .- res64.total))
    println("ks gradient float32: max |G32 − G64| = ", d)
    @test eltype(res32.total) === Float32
    @test d <= 3.0e-4
    # Two workers split the exchange-correlation batches differently from one worker and sum their
    # accumulators in another order; the difference is rounding (class (c): measured 9.1e-14).
    scf, b, bs = KSGrad.run_ks(mol, :pbe, :packed; basis = "6-31g", grid = grid_level_spec(1))
    r1 = gradient(mol, bs, scf, b; nworkers = 1)
    r2 = gradient(mol, bs, scf, b; nworkers = 2)
    println("ks gradient workers: max |G2 − G1| = ", maximum(abs, r2.total .- r1.total))
    @test maximum(abs, r2.total .- r1.total) <= 2.0e-13
    @test gradient(mol, bs, scf, b; nworkers = 2).total == r2.total
end

@testitem "ks gradient: errors" setup = [Fixtures, TwoElectron, HFGrad, KSGrad] begin
    using QuantumEngine.SCF: AbstractFockBuilder
    using QuantumEngine.Gradients: GradientWorkspace, GradientResult, gradient!
    mol = Fixtures.water()
    scf, b, bs = KSGrad.run_ks(mol, :pbe, :packed; basis = "6-31g", grid = KSGrad.grid_level_spec(1))
    @test_throws "gradients: nworkers must be at least 1, got 0" GradientWorkspace(mol, bs, b; nworkers = 0)
    ws = GradientWorkspace(mol, bs, b)
    @test_throws "gradients: res must be 3 × 3, got 3 × 2" gradient!(GradientResult{Float64}(2), ws, scf)
    # A result of another basis.
    small, _, _ = KSGrad.run_ks(mol, :pbe, :packed; basis = "sto-3g", grid = KSGrad.grid_level_spec(1))
    @test_throws "gradients: the SCF result is for 7 basis functions" gradient!(GradientResult{Float64}(3), ws, small)
    close(ws)
    # The occupations of the result must sum to the electron count.
    bad = QuantumEngine.SCF.SCFResult{typeof(scf.reference), 1, Float64}(
        scf.reference, scf.energy, scf.iterations, scf.density, scf.fock, scf.mo_coefficients, scf.mo_energies,
        (scf.occupations[1] .* 0.9,), scf.n_alpha, scf.n_beta, scf.energy_components, scf.history,
    )
    @test_throws "gradients: the occupations sum to" QuantumEngine.Gradients.gradient(mol, bs, bad, b)
end

# A double hybrid has a PT2 term the gradient does not differentiate: the workspace refuses it before any
# worker pool starts, on every J/K path; a hybrid without PT2 is not refused.
@testitem "ks gradient: double hybrid" setup = [Fixtures, TwoElectron, HFGrad, KSGrad] begin
    using QuantumEngine.Gradients: GradientWorkspace, gradient
    using QuantumEngine.Errors: NotImplemented
    mol = Fixtures.water()
    for f in (:b2plyp, :dsd_pbep86, :mpw2plyp)
        scf, b, bs = KSGrad.run_ks(mol, f, :packed; basis = "sto-3g", grid = KSGrad.grid_level_spec(1))
        @test_throws NotImplemented gradient(mol, bs, scf, b)
        @test_throws "10 §10b double-hybrid gradient" gradient(mol, bs, scf, b)
        @test_throws "gradients: the functional $f has a PT2 term" GradientWorkspace(mol, bs, b)
    end
    scf, b, bs = KSGrad.run_ks(mol, :b2plyp, :rij; basis = "sto-3g", grid = KSGrad.grid_level_spec(1))
    @test_throws NotImplemented gradient(mol, bs, scf, b)
    # The open-shell reference refuses too.
    scf, b, bs = KSGrad.run_ks(Fixtures.o2_triplet(), :b2plyp, :packed; basis = "sto-3g", grid = KSGrad.grid_level_spec(1), energy_tol = 2.0e-12)
    @test_throws NotImplemented gradient(Fixtures.o2_triplet(), bs, scf, b)
    for name in (:pbe0, :rhf)
        s, bld, bas = KSGrad.run_ks(mol, name, :packed; basis = "sto-3g", grid = KSGrad.grid_level_spec(1))
        @test gradient(mol, bas, s, bld) isa QuantumEngine.Gradients.GradientResult
    end
end

@testitem "ks gradient: determinism at four workers" begin
    using QuantumEngine
    child = joinpath(pkgdir(QuantumEngine), "test", "threads", "gradients_child.jl")
    cmd = `$(Base.julia_cmd()) -t 4,0 --gcthreads=1,0 --startup-file=no --project=$(Base.active_project()) $child ks`
    out = IOBuffer()
    ok = success(pipeline(addenv(cmd, "JULIA_LOAD_PATH" => join(LOAD_PATH, Sys.iswindows() ? ";" : ":")); stdout = out, stderr = out))
    ok || print(String(take!(out)))
    @test ok
end

@testitem "gradient!: allocation-free (Kohn-Sham)" tags = [:checks] setup = [Fixtures, TwoElectron, HFGrad, KSGrad] begin
    using QuantumEngine.Gradients: Gradients, GradientWorkspace, GradientResult, gradient!
    using StrictModeTest: @test_noalloc, test_signatures
    sigs = Any[]
    # Restricted and unrestricted functionals, and the builder with no functional (no exchange-correlation term).
    for (mol, name, path, grid) in (
            (Fixtures.water(), :pbe0, :packed, KSGrad.grid_level_spec(1)), (Fixtures.o2_triplet(), :pbe, :direct, KSGrad.grid_level_spec(1)),
            (Fixtures.water(), :rhf, :packed, KSGrad.grid_level_spec(1)),
        )
        scf, b, bs = KSGrad.run_ks(mol, name, path; basis = "6-31g", grid, energy_tol = 2.0e-12)
        ws = GradientWorkspace(mol, bs, b)
        res = GradientResult{Float64}(length(mol.atoms))
        @test (@test_noalloc gradient!(res, ws, scf)) === res
        push!(
            sigs, (gradient!, (typeof(res), typeof(ws), typeof(scf))), (close, (typeof(ws),)),
            (Gradients._two_electron_workspace, (typeof(b), typeof(bs), Int)),
            (Gradients._split_workers, (typeof(b), Int)), (Gradients._refuse_pt2, (typeof(b),)),
            (Gradients._refuse_pt2, (typeof(b.xc),)),
            (Gradients._xc_terms!, (typeof(res), typeof(ws.xc), Matrix{Float64}, typeof(scf))),
            (Gradients._close_xc, (typeof(ws.xc),)),
        )
        isnothing(ws.xc) || push!(sigs, (Gradients._store_xc!, (typeof(res), typeof(ws.xc))))
        close(ws)
    end
    @test all(f -> f.status === :pass, test_signatures(sigs; guarantees = (:typestable, :noboxing)))
end
