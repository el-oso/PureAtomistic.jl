# The Hartree-Fock gradient of a converged SCF against central differences of the SCF energy on the
# J/K paths, with the components, invariance, level shift and smearing, the occupation check, the
# refused builders, Float32, a worker count and the StrictMode policy.

@testmodule HFGrad begin
    using QuantumEngine
    using QuantumEngine.System: Atom, Molecule
    using QuantumEngine.SCF: SCFState, SCFOptions, resume_scf, HartreeFock, RestrictedReference, UnrestrictedReference, DefaultGuess
    using QuantumEngine.Gradients: GradientWorkspace, GradientResult, gradient!, gradient
    using ..TwoElectron: path_of

    export run_hf, total_energy, hf_gradient, rotated, moved

    """`mol` with coordinate `k` of atom `a` moved by `s` bohr; the charge and multiplicity are kept."""
    function moved(mol, a, k, s)
        atoms = [Atom(x.symbol, [x.position[i] + (n == a && i == k ? s : 0.0) for i in 1:3]) for (n, x) in enumerate(mol.atoms)]
        return Molecule(atoms; charge = mol.charge, multiplicity = mol.multiplicity)
    end

    # The converged run of `mol` on `path` with the tight tolerances of the finite-difference items.
    function run_hf(mol, path::Symbol; ref = RestrictedReference(), basis = "6-31g", max_iterations = 200, guess = DefaultGuess())
        bs = build_basis(mol, basis)
        opts = SCFOptions(; max_iterations, energy_tol = 1.0e-12, commutator_tol = 1.0e-9, density_tol = 1.0e-10)
        st = SCFState(ref, mol, bs, HartreeFock(path_of(path, mol)); options = opts, guess)
        scf = try
            resume_scf(st)
        finally
            close(st)
        end
        return scf, st.builder, bs
    end

    total_energy(mol, path; kw...) = run_hf(mol, path; kw...)[1].energy

    function hf_gradient(mol, path; kw...)
        scf, b, bs = run_hf(mol, path; kw...)
        return gradient(mol, bs, scf, b), scf
    end

    """`mol` with every position multiplied by the rotation `R`."""
    rotated(mol, R) = Molecule([Atom(a.symbol, R * a.position) for a in mol.atoms]; multiplicity = mol.multiplicity, charge = mol.charge)
end

@testitem "hf gradient: fd" setup = [Fixtures, TwoElectron, HFGrad] begin
    using QuantumEngine.SCF: RestrictedReference, UnrestrictedReference, CoreGuess, SADGuess
    water = Fixtures.water()
    # The nine coordinates of water on the direct path, and three coordinates on each of the other four
    # paths. Every SCF energy is converged to 1e-12 Ha; the finite-difference noise is the largest of the
    # fit residual, the energy difference between two converged runs from different guesses (the core
    # guess for restricted runs, the superposition of atomic densities for unrestricted runs), and the
    # scatter σ = 1e-11 Ha bound on the energy (measured 4e-12 to 8e-12 Ha on
    # water RIJK and RIK, 11 points 1e-7 bohr apart), see `TwoElectron.fd_check`.
    all9 = [(a, k) for a in 1:3 for k in 1:3]
    three = ((1, 1), (2, 2), (3, 3))
    for (mol, path, ref, basis, coords, name) in (
            (water, :direct, RestrictedReference(), "6-31g*", all9, "water direct"),
            (water, :packed, RestrictedReference(), "6-31g*", three, "water packed"),
            (water, :rij, RestrictedReference(), "6-31g*", three, "water rij"),
            (water, :rijk, RestrictedReference(), "6-31g*", three, "water rijk"),
            (water, :rik, RestrictedReference(), "6-31g*", three, "water rik"),
            (TwoElectron.oh_radical(), :direct, UnrestrictedReference(), "6-31g*", ((1, 3), (2, 3)), "OH direct"),
            (TwoElectron.oh_radical(), :rijk, UnrestrictedReference(), "6-31g*", ((1, 3), (2, 3)), "OH rijk"),
        )
        res, scf = HFGrad.hf_gradient(mol, path; ref, basis)
        G = permutedims(res.total)
        other = ref isa RestrictedReference ? CoreGuess() : SADGuess()
        E(a, k, s) = HFGrad.total_energy(HFGrad.moved(mol, a, k, s), path; ref, basis)
        E2(a, k, s) = HFGrad.total_energy(HFGrad.moved(mol, a, k, s), path; ref, basis, guess = other)
        worst, ratio, noise = TwoElectron.fd_check(E, G, coords; other = E2)
        println("hf gradient fd: $(name): max |G − g_FD| = $(worst), ratio = $(ratio), noise = $(noise)")
        @test ratio <= 1
        @test noise < 1.0e-7
        @test worst <= 1.0e-6
        @test maximum(abs, sum(res.total; dims = 2)) <= 1.0e-10
    end
end

@testitem "hf gradient: charged" setup = [Fixtures, TwoElectron, HFGrad] begin
    using QuantumEngine.System: Atom, Molecule
    using QuantumEngine.Units: ANGSTROM_TO_BOHR
    using QuantumEngine.SCF: CoreGuess
    # H3O+ in C3v, r(OH) = 0.976 Å, angle HOH = 111.3 degrees, every atom moved off the symmetry planes.
    geo = [("O", [0.0, 0.0, 0.0]), ("H", [0.930448, 0.0, -0.29469]), ("H", [-0.465224, 0.805792, -0.29469]), ("H", [-0.465224, -0.805792, -0.29469])]
    mol = Molecule([Atom(s, (x .+ 0.03 .* sin.(3n .+ (1:3))) .* ANGSTROM_TO_BOHR) for (n, (s, x)) in enumerate(geo)]; charge = 1)
    res, _ = HFGrad.hf_gradient(mol, :direct)
    G = permutedims(res.total)
    E(a, k, s) = HFGrad.total_energy(HFGrad.moved(mol, a, k, s), :direct)
    E2(a, k, s) = HFGrad.total_energy(HFGrad.moved(mol, a, k, s), :direct; guess = CoreGuess())
    worst, ratio, noise = TwoElectron.fd_check(E, G, ((1, 1), (2, 3), (3, 2), (4, 1)); other = E2)
    println("hf gradient fd: H3O+: max |G − g_FD| = $(worst), ratio = $(ratio), noise = $(noise)")
    @test ratio <= 1
    @test worst <= 1.0e-6
end

@testitem "hf gradient: components" setup = [Fixtures, TwoElectron, HFGrad] begin
    using QuantumEngine.Gradients: nuclear_repulsion_gradient!, OneElectronGradientWorkspace, one_electron_gradient!,
        pulay_gradient!, energy_weighted_density!, TwoElectronGradientWorkspace, two_electron_gradient!
    mol = Fixtures.water()
    res, scf = HFGrad.hf_gradient(mol, :direct)
    scf2, b, bs = HFGrad.run_hf(mol, :direct)
    n = bs.nao
    G = zeros(3, 3)
    nuclear_repulsion_gradient!(G, mol)
    @test res.components.nuclear == permutedims(G)
    gw = OneElectronGradientWorkspace(bs)
    fill!(G, 0)
    one_electron_gradient!(G, gw, scf2.density[1], mol)
    @test res.components.one_electron == permutedims(G)
    W = zeros(n, n)
    X = zeros(n, 2n)
    energy_weighted_density!(W, X, scf2.mo_coefficients[1], scf2.mo_energies[1], scf2.occupations[1], scf2.n_alpha + scf2.n_beta)
    fill!(G, 0)
    pulay_gradient!(G, gw, W)
    @test res.components.pulay == permutedims(G)
    close(gw)
    tw = TwoElectronGradientWorkspace(b, bs)
    fill!(G, 0)
    two_electron_gradient!(G, tw, scf2, 1.0)
    @test res.components.two_electron == permutedims(G)
    close(tw)
    @test res.total == res.components.nuclear .+ res.components.one_electron .+ res.components.pulay .+ res.components.two_electron
    @test all(iszero, res.components.xc) && all(iszero, res.components.xc_weight)
end

@testitem "hf gradient: oracle" setup = [Fixtures, TwoElectron, HFGrad] begin
    using TOML
    using QuantumEngine.System: Atom, Molecule
    using QuantumEngine.Units: ANGSTROM_TO_BOHR
    using QuantumEngine.SCF: RestrictedReference, UnrestrictedReference
    refs = TOML.parsefile(joinpath(pkgdir(QuantumEngine), "test", "oracle", "references.toml"))["gradient"]
    function molecule_of(t)
        atoms = map(split(strip(t["geometry"]), '\n')) do line
            f = split(line)
            Atom(String(f[1]), [parse(Float64, x) * ANGSTROM_TO_BOHR for x in f[2:4]])
        end
        return Molecule(atoms; charge = t["charge"], multiplicity = t["multiplicity"])
    end
    # Class (c) pins, measured: the largest |G − G_oracle| of the total (Ha/bohr) is 3.8e-8 for water,
    # 2.0e-7 for H3O+ and 1.95e-6 for OH, whose oracle SCF energy lies 7.1e-9 Ha above ours (an
    # unconverged oracle density moves the gradient at first order in the density error). The
    # components, of size up to 20, agree within 8.1e-6 of their largest entry (1e-5 pin). RIJK water
    # differs by 1.7e-7 (the exchange metric cut moves the energy by 1.0e-7 Ha from the oracle's).
    for (case, ref, pin, path) in (
            ("water_rhf_631g", RestrictedReference(), 1.0e-7, :direct), ("oh_uhf_631g", UnrestrictedReference(), 3.0e-6, :direct),
            ("h3o_plus_rhf_631g", RestrictedReference(), 5.0e-7, :direct), ("water_rijk_631g_universal", RestrictedReference(), 3.0e-7, :rijk),
        )
        t = refs[case]
        mol = molecule_of(t)
        res, scf = HFGrad.hf_gradient(mol, path; ref, basis = t["basis"], max_iterations = 1000)
        worst = maximum(abs, vec(res.total) .- t["gradient"])
        println("hf gradient oracle $(case): max |G − G_oracle| = $(worst), energy difference = $(scf.energy - t["energy"])")
        @test worst <= pin
        for (name, key) in ((:nuclear, "nuclear"), (:one_electron, "one_electron"), (:pulay, "pulay"), (:two_electron, "two_electron"))
            d = maximum(abs, vec(res.components[name]) .- t[key]) / max(1.0, maximum(abs, t[key]))
            println("  component $(name): relative difference $(d)")
            @test d <= 1.0e-5
        end
    end
    # The oracle builds the Pulay term of CN- from six occupied orbitals where the anion has seven: its
    # gradient differs from the one of the energy, which central differences confirm.
    t = refs["cn_anion_rhf_631g"]
    mol = molecule_of(t)
    res, scf = HFGrad.hf_gradient(mol, :direct; basis = t["basis"])
    @test maximum(abs, vec(res.total) .- t["gradient"]) > 1.0e-3
    G = permutedims(res.total)
    E(a, k, s) = HFGrad.total_energy(HFGrad.moved(mol, a, k, s), :direct; basis = t["basis"])
    worst, ratio, noise = TwoElectron.fd_check(E, G, ((2, 3),))
    println("hf gradient CN-: ratio = $(ratio), δE/h = $(noise)")
    @test ratio <= 1
end

@testitem "hf gradient: invariance" setup = [Fixtures, TwoElectron, HFGrad] begin
    using QuantumEngine.System: Atom, Molecule
    mol = Fixtures.water_eri()
    res, _ = HFGrad.hf_gradient(mol, :direct)
    # A rigid translation changes nothing but rounding.
    shifted = Molecule([Atom(a.symbol, a.position .+ [0.4, -0.7, 0.9]) for a in mol.atoms])
    res2, _ = HFGrad.hf_gradient(shifted, :direct)
    println("hf gradient translation: ", maximum(abs, res2.total .- res.total))
    @test maximum(abs, res2.total .- res.total) <= 1.0e-10
    # A rotation rotates every atom's gradient.
    c, s = cos(0.7), sin(0.7)
    R = [c -s 0.0; s c 0.0; 0.0 0.0 1.0] * [1.0 0.0 0.0; 0.0 cos(0.4) -sin(0.4); 0.0 sin(0.4) cos(0.4)]
    res3, _ = HFGrad.hf_gradient(HFGrad.rotated(mol, R), :direct)
    println("hf gradient rotation: ", maximum(abs, res3.total .- R * res.total))
    @test maximum(abs, res3.total .- R * res.total) <= 1.0e-8
end

@testitem "hf gradient: level shift and smearing" setup = [Fixtures, TwoElectron, HFGrad] begin
    using QuantumEngine
    using QuantumEngine.SCF: SCFState, SCFOptions, resume_scf, HartreeFock, DirectJK, RestrictedReference
    using QuantumEngine.Gradients: gradient
    mol = Fixtures.water()
    bs = build_basis(mol, "6-31g")
    base = (max_iterations = 300, energy_tol = 1.0e-12, commutator_tol = 1.0e-9, density_tol = 1.0e-10)
    function run_with(m; kw...)
        st = SCFState(RestrictedReference(), m, build_basis(m, "6-31g"), HartreeFock(DirectJK()); options = SCFOptions(; base..., kw...))
        scf = try
            resume_scf(st)
        finally
            close(st)
        end
        return scf, st.builder
    end
    # A level shift leaves the converged energy, orbitals and stored orbital energies unchanged (the
    # energies differ by 6e-11 Ha, measured), so the gradient equals the unshifted one. Class (c) pin:
    # the measured difference is 2.7e-11.
    scf0, b0 = run_with(mol)
    scf1, b1 = run_with(mol; level_shift = 0.3)
    G0 = gradient(mol, bs, scf0, b0).total
    G1 = gradient(mol, bs, scf1, b1).total
    println("hf gradient level shift: max |G1 − G0| = ", maximum(abs, G1 .- G0))
    @test maximum(abs, G1 .- G0) <= 1.0e-9
    # A smeared run is differentiated with its fractional occupations: against central differences of its energy.
    kw = (smearing = :gaussian, smearing_width = 0.01)
    scfs, bsm = run_with(mol; kw...)
    Gs = permutedims(gradient(mol, bs, scfs, bsm).total)
    E(a, k, s) = run_with(HFGrad.moved(mol, a, k, s); kw...)[1].energy
    worst, ratio, noise = TwoElectron.fd_check(E, Gs, ((1, 3), (2, 2)))
    println("hf gradient smeared: max |G − g_FD| = $(worst), ratio = $(ratio), δE/h = $(noise)")
    @test ratio <= 1
end

@testitem "hf gradient: errors" setup = [Fixtures, TwoElectron, HFGrad] begin
    using QuantumEngine.SCF: SCFResult, KohnSham, fock_builder, DirectJK, RestrictedReference
    using QuantumEngine.DFT: resolve_functional
    using QuantumEngine.Gradients: GradientWorkspace, GradientResult, gradient!, gradient
    mol = Fixtures.water()
    scf, b, bs = HFGrad.run_hf(mol, :direct)
    # Occupations that do not sum to the electron count.
    bad = SCFResult{typeof(scf.reference), 1, Float64}(
        scf.reference, scf.energy, scf.iterations, scf.density, scf.fock, scf.mo_coefficients, scf.mo_energies,
        (scf.occupations[1] .* 0.9,), scf.n_alpha, scf.n_beta, scf.energy_components, scf.history,
    )
    @test_throws "gradients: the occupations sum to" gradient(mol, bs, bad, b)
    # A result of another size, a result array of another size.
    ws = GradientWorkspace(mol, bs, b)
    @test_throws "gradients: res must be 3 × 3, got 3 × 2" gradient!(GradientResult{Float64}(2), ws, scf)
    small, _, _ = HFGrad.run_hf(mol, :direct; basis = "sto-3g")
    @test_throws "gradients: the SCF result is for 7 basis functions" gradient!(GradientResult{Float64}(3), ws, small)
    close(ws)
    # A Kohn–Sham builder is not a Hartree–Fock builder.
    n = bs.nao
    z = zeros(n, n)
    ks = fock_builder(KohnSham(resolve_functional(Val(:pbe), Float64), DirectJK()), RestrictedReference(), bs, mol, z, z; nworkers = 1, memory_limit_bytes = 512_000_000)
    @test_throws "gradients: the Hartree-Fock gradient supports the HFBuilder and RIBuilder" GradientWorkspace(mol, bs, ks)
    close(ks)
    # Functions on an atom the molecule lacks.
    @test_throws "gradients: the basis set has functions on atom 3, above the 1 atoms of the molecule" GradientWorkspace(
        QuantumEngine.System.Molecule(mol.atoms[1:1]), bs, b
    )
end

@testitem "hf gradient: float32 and workers" setup = [Fixtures, TwoElectron, HFGrad] begin
    using QuantumEngine
    using QuantumEngine.System: Atom, Molecule
    using QuantumEngine.SCF: SCFState, SCFOptions, resume_scf, HartreeFock, DirectJK, RestrictedReference
    using QuantumEngine.Gradients: gradient
    mol = Fixtures.water()
    res64, scf64 = HFGrad.hf_gradient(mol, :direct)
    mol32 = Molecule([Atom(a.symbol, Float32.(a.position)) for a in mol.atoms])
    bs32 = build_basis(mol32, "6-31g", Float32)
    st = SCFState(RestrictedReference(), mol32, bs32, HartreeFock(DirectJK()))
    scf32 = try
        resume_scf(st)
    finally
        close(st)
    end
    res32 = gradient(mol32, bs32, scf32, st.builder)
    println("hf gradient float32: max |G32 − G64| = ", maximum(abs.(Float64.(res32.total) .- res64.total)))
    @test eltype(res32.total) === Float32
    # Class (c) pin: the measured difference is 1.1e-5.
    @test maximum(abs.(Float64.(res32.total) .- res64.total)) <= 3.0e-5
    # The one-electron terms on two workers equal the serial result.
    scf, b, bs = HFGrad.run_hf(mol, :direct)
    r1 = gradient(mol, bs, scf, b; nworkers = 1)
    r2 = gradient(mol, bs, scf, b; nworkers = 2)
    @test r1.total == r2.total
    @test gradient(mol, bs, scf, b; nworkers = 2).total == r2.total
end

@testitem "hf gradient: determinism at four workers" begin
    using QuantumEngine
    child = joinpath(pkgdir(QuantumEngine), "test", "threads", "gradients_child.jl")
    cmd = `$(Base.julia_cmd()) -t 4,0 --gcthreads=1,0 --startup-file=no --project=$(Base.active_project()) $child hf`
    out = IOBuffer()
    ok = success(pipeline(addenv(cmd, "JULIA_LOAD_PATH" => join(LOAD_PATH, Sys.iswindows() ? ";" : ":")); stdout = out, stderr = out))
    ok || print(String(take!(out)))
    @test ok
end

@testitem "gradient!: allocation-free" tags = [:checks] setup = [Fixtures, TwoElectron, HFGrad] begin
    using QuantumEngine.Gradients: Gradients, GradientWorkspace, GradientResult, gradient!
    using StrictModeTest: @test_noalloc, test_signatures
    mol = Fixtures.water()
    sigs = Any[]
    for (path, ref) in ((:direct, QuantumEngine.SCF.RestrictedReference()), (:packed, QuantumEngine.SCF.RestrictedReference()), (:rijk, QuantumEngine.SCF.RestrictedReference()))
        scf, b, bs = HFGrad.run_hf(mol, path; ref)
        ws = GradientWorkspace(mol, bs, b)
        res = GradientResult{Float64}(3)
        @test (@test_noalloc gradient!(res, ws, scf)) === res
        push!(sigs, (gradient!, (typeof(res), typeof(ws), typeof(scf))), (close, (typeof(ws),)))
        close(ws)
    end
    scf, b, bs = HFGrad.run_hf(TwoElectron.oh_radical(), :direct; ref = QuantumEngine.SCF.UnrestrictedReference(), max_iterations = 1000)
    ws = GradientWorkspace(TwoElectron.oh_radical(), bs, b)
    res = GradientResult{Float64}(2)
    @test (@test_noalloc gradient!(res, ws, scf)) === res
    append!(
        sigs, Any[
            (gradient!, (typeof(res), typeof(ws), typeof(scf))),
            (Gradients._total_densities!, (typeof(ws), typeof(scf))),
        (Gradients._electron_counts, (typeof(scf),)),
        (Gradients._accumulate!, (Matrix{Float64}, Matrix{Float64})),
        (Gradients.energy_weighted_density!, (Matrix{Float64}, Matrix{Float64}, Matrix{Float64}, Vector{Float64}, Vector{Float64}, Int)),
        (Gradients._store!, (Matrix{Float64}, Matrix{Float64}, Matrix{Float64})),
            (close, (typeof(ws),)),
        ]
    )
    @test all(f -> f.status === :pass, test_signatures(sigs; guarantees = (:typestable, :noboxing)))
    close(ws)
end
