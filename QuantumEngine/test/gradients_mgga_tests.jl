# The meta-GGA (TPSS) exchange-correlation gradient: the τ term at fixed densities against central
# differences of the energy it differentiates, the Kohn-Sham gradient of water/6-31G* against
# central differences of the SCF energy and against the oracle's capture, and the StrictMode proofs.

@testitem "mgga gradient: fd at fixed density" setup = [Fixtures, XCGradCheck] begin
    mol = XCGradCheck.skew(Fixtures.water())
    P = XCGradCheck.density_of(mol, "6-31g*")
    coords = ((1, 1), (2, 2), (3, 3))
    for level in (1, 3)
        G = XCGradCheck.gradient(mol, "6-31g*", :tpss, level, P)
        E(a, k, s) = XCGradCheck.energy(XCGradCheck.moved(mol, a, k, s), "6-31g*", :tpss, level, P)
        worst, ratio, noise = XCGradCheck.fd_check(E, G, coords)
        println("mgga gradient fd: tpss level $(level): max |G − g_FD| = $(worst), ratio = $(ratio), δE/h = $(noise)")
        @test ratio <= 1
        @test maximum(abs, sum(G; dims = 1)) <= 1.0e-10
    end
end

@testitem "mgga gradient: closed shell equals unrestricted" setup = [Fixtures, XCGradCheck] begin
    using QuantumEngine: build_basis
    using QuantumEngine.DFT: build_grid, grid_level_spec, resolve_functional, XCGradientWorkspace, xc_gradient!
    mol = XCGradCheck.skew(Fixtures.water())
    P = XCGradCheck.density_of(mol, "6-31g")
    bs = build_basis(mol, "6-31g")
    grid = build_grid(mol, bs, grid_level_spec(1))
    ws = XCGradientWorkspace{Float64}(resolve_functional(Val(:tpss), Float64), grid, bs, mol)
    G = zeros(3, 3)
    xc_gradient!(G, ws, P)
    # The closed-shell result through spin densities: the same terms, α and β.
    Gu = zeros(3, 3)
    xc_gradient!(Gu, ws, P ./ 2, P ./ 2)
    d = maximum(abs, G .- Gu)
    println("mgga gradient closed shell: max |G − Gu| = $(d), max |G| = $(maximum(abs, G))")
    # Class (c): the two forms sum the same terms in a different order; pinned at 1e-12.
    @test d <= 1.0e-12
    close(ws)
end

@testitem "mgga gradient: fd at fixed density, open shell" setup = [Fixtures, XCGradCheck, UXCGradCheck] begin
    mol = XCGradCheck.skew(Fixtures.o2_triplet())
    Pα, Pβ = UXCGradCheck.densities(mol, "6-31g")
    G = UXCGradCheck.gradient(mol, "6-31g", :tpss, 1, Pα, Pβ)
    E(a, k, s) = UXCGradCheck.energy(UXCGradCheck.moved(mol, a, k, s), "6-31g", :tpss, 1, Pα, Pβ)
    worst, ratio, noise = XCGradCheck.fd_check(E, G, ((1, 1), (2, 2), (1, 3)))
    println("mgga gradient fd: O2 tpss: max |G − g_FD| = $(worst), ratio = $(ratio), δE/h = $(noise)")
    @test ratio <= 1
    @test maximum(abs, sum(G; dims = 1)) <= 1.0e-10
end

# Water/6-31G* on the default grid of level 3, three coordinates (O x, H1 y, H2 z), 7-point stencils at
# u = 4e-3 bohr (`TwoElectron.fd_check`), the noise the largest of the fit residual, the energy difference of
# two converged runs from different guesses and 1e-11 Ha.
@testitem "ks gradient: tpss fd" setup = [Fixtures, TwoElectron, HFGrad, KSGrad] begin
    using QuantumEngine.SCF: CoreGuess
    water = Fixtures.water()
    res, scf = KSGrad.ks_gradient(water, :tpss, :packed)
    G = permutedims(res.total)
    E(a, k, s) = KSGrad.ks_energy(HFGrad.moved(water, a, k, s), :tpss, :packed)
    E2(a, k, s) = KSGrad.ks_energy(HFGrad.moved(water, a, k, s), :tpss, :packed; guess = CoreGuess())
    worst, ratio, noise = TwoElectron.fd_check(E, G, ((1, 1), (2, 2), (3, 3)); other = E2)
    println("ks gradient fd: water tpss packed: max |G − g_FD| = $(worst), ratio = $(ratio), noise = $(noise)")
    @test ratio <= 1
    @test noise < 1.0e-7
    @test worst <= 1.0e-5
    @test maximum(abs, sum(res.total; dims = 2)) <= 1.0e-10
end

@testitem "ks gradient: tpss oracle" setup = [Fixtures, TwoElectron, HFGrad, KSGrad] begin
    using TOML
    using QuantumEngine.System: Atom, Molecule
    using QuantumEngine.Units: ANGSTROM_TO_BOHR
    t = TOML.parsefile(joinpath(pkgdir(QuantumEngine), "test", "oracle", "references.toml"))["gradient"]["water_tpss_631g"]
    atoms = map(split(strip(t["geometry"]), '\n')) do line
        f = split(line)
        Atom(String(f[1]), [parse(Float64, x) * ANGSTROM_TO_BOHR for x in f[2:4]])
    end
    mol = Molecule(atoms; charge = t["charge"], multiplicity = t["multiplicity"])
    res, scf = KSGrad.ks_gradient(
        mol, :tpss, :packed; basis = t["basis"], grid = KSGrad.grid_level_spec(t["grid_level"]), max_iterations = 1000, energy_tol = 2.0e-12,
    )
    worst = maximum(abs, vec(res.total) .- t["gradient"])
    xc = vec(res.components.xc .+ res.components.xc_weight)
    dxc = maximum(abs, xc .- t["xc"]) / max(1.0, maximum(abs, t["xc"]))
    println("ks gradient oracle water_tpss_631g: max |G − G_oracle| = $(worst), xc relative = $(dxc), energy difference = $(scf.energy - t["energy"])")
    # Class (c), measured: max |G − G_oracle| 4.4e-4 and the exchange-correlation sum 6.3e-4 relative to its
    # largest entry; the one-electron and two-electron components differ by 6.5e-3 and 6.2e-3 and cancel in
    # the total: the oracle's TPSS density differs from ours. The defect recorded for this capture is the
    # oracle's AO screening by value, which drops the AO's gradient with it (energy +4.1e-7 Ha here); the
    # PBE gradient differs by 4.0e-5. The QuantumEngine gradient is the derivative of its own energy
    # (ks gradient: tpss fd); each pin is about twice the measured value.
    @test worst <= 9.0e-4
    @test dxc <= 1.3e-3
end

@testitem "xc_gradient!: allocation-free (meta-GGA)" tags = [:checks] setup = [Fixtures, XCGradCheck] begin
    using QuantumEngine: build_basis
    using QuantumEngine.DFT: DFT, build_grid, grid_level_spec, resolve_functional, XCGradientWorkspace, xc_gradient!
    using QuantumEngine.System: Atom, Molecule
    using StrictModeTest: @test_noalloc, test_signatures
    mol = Fixtures.water()
    P = XCGradCheck.density_of(mol, "6-31g")
    for T in (Float64, Float32)
        mol_T = Molecule([Atom(a.symbol, T.(a.position)) for a in mol.atoms])
        bs = build_basis(mol_T, "6-31g", T)
        grid = build_grid(mol_T, bs, grid_level_spec(1), T)
        ws = XCGradientWorkspace{T}(resolve_functional(Val(:tpss), T), grid, bs, mol_T)
        G = zeros(T, 3, 3)
        PT = T.(P)
        @test (@test_noalloc xc_gradient!(G, ws, PT)) === G
        @test (@test_noalloc xc_gradient!(G, ws, PT ./ 2, PT ./ 2)) === G
        J = typeof(ws.job)
        W = eltype(ws.job.workers)
        M = Matrix{T}
        w1 = ws.job.workers[1]
        sigs = Any[
            (xc_gradient!, (M, typeof(ws), M)), (xc_gradient!, (M, typeof(ws), M, M)),
            (DFT.chunk!, (J, Int, Int)), (DFT._xc_gradient_batch!, (W, J, Int)), (DFT._xc_products!, (W, M)),
            (DFT._xc_basis_term!, (W, J, UnitRange{Int})), (DFT._xc_gradient_run!, (M, typeof(ws), Bool)),
            (DFT._check_gradient_sizes, (M, typeof(ws))), (DFT._xc_grad_worker, (Type{T}, typeof(ws.job.f), Int, Int, Int)),
            (DFT._energy_density, (typeof(w1.out), Int)), (DFT._xc_tau_term!, (W, J, UnitRange{Int}, Val{:mgga})),
            (DFT._xc_tau_term!, (W, J, UnitRange{Int}, Val{:gga})), (close, (typeof(ws),)),
            (DFT._vtau, (typeof(DFT._output_views(w1.out, 1)), Int, Int, Val{:mgga})),
            (DFT._vtau, (typeof(DFT._output_views(w1.out, 1)), Int, Int, Val{:gga})),
        ]
        @test all(f -> f.status === :pass, test_signatures(sigs; guarantees = (:typestable, :noboxing)))
        close(ws)
    end
end
