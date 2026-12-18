# The unrestricted exchange-correlation gradient at fixed spin densities: against the restricted
# gradient for a closed shell, against central differences of the energy (O2 triplet, OH radical)
# and for a hydrogen atom, whose β density is exactly zero.

@testmodule UXCGradCheck begin
    using QuantumEngine: build_basis
    using QuantumEngine.System: Atom, Molecule
    using QuantumEngine.SCF: run_scf, UnrestrictedReference, HartreeFock, DirectJK, SCFOptions
    using QuantumEngine.DFT: build_grid, grid_level_spec, resolve_functional, XCWorkspace, xc_energy_potential!,
        XCGradientWorkspace, xc_gradient!

    export densities, moved, energy, gradient

    # Spin densities of an unrestricted Hartree–Fock run. The gradient is checked at whatever fixed
    # densities it is given, so the run only supplies realistic ones: its energy tolerance is loose
    # and its iteration limit raised because the default limit does not converge the O2 triplet.
    function densities(mol, basis)
        r = run_scf(UnrestrictedReference(), mol, build_basis(mol, basis), HartreeFock(DirectJK()); options = SCFOptions(max_iterations = 200, energy_tol = 1.0e-9))
        return r.density[1], r.density[2]
    end

    function moved(mol, a, k, s)
        atoms = [Atom(x.symbol, [x.position[i] + (n == a && i == k ? s : 0.0) for i in 1:3]) for (n, x) in enumerate(mol.atoms)]
        return Molecule(atoms; multiplicity = mol.multiplicity, charge = mol.charge)
    end

    function energy(mol, basis, method, level, Pα, Pβ)
        bs = build_basis(mol, basis)
        grid = build_grid(mol, bs, grid_level_spec(level))
        ws = XCWorkspace{Float64}(resolve_functional(Val(method), Float64), grid, bs)
        try
            return xc_energy_potential!(zeros(bs.nao, bs.nao), zeros(bs.nao, bs.nao), ws, Pα, Pβ)
        finally
            close(ws)
        end
    end

    function gradient(mol, basis, method, level, Pα, Pβ; nworkers = 1)
        bs = build_basis(mol, basis)
        grid = build_grid(mol, bs, grid_level_spec(level))
        ws = XCGradientWorkspace{Float64}(resolve_functional(Val(method), Float64), grid, bs, mol; nworkers)
        try
            G = zeros(length(mol.atoms), 3)
            xc_gradient!(G, ws, Pα, Pβ)
            return G
        finally
            close(ws)
        end
    end
end

@testitem "uxc gradient: closed shell equals restricted" setup = [Fixtures, XCGradCheck, UXCGradCheck] begin
    mol = XCGradCheck.skew(Fixtures.water())
    P = XCGradCheck.density_of(mol, "6-31g")
    for method in (:lda, :pbe, :b3lyp)
        G = XCGradCheck.gradient(mol, "6-31g", method, 1, P)
        Gu = UXCGradCheck.gradient(mol, "6-31g", method, 1, P ./ 2, P ./ 2)
        d = maximum(abs, G .- Gu)
        println("uxc gradient closed shell: $(method) max |G − Gu| = $(d), max |G| = $(maximum(abs, G))")
        # Class (c): the two forms sum the same terms in a different order; measured max |G − Gu| 5e-14 to
        # 1.4e-13 for LDA, PBE and B3LYP (max |G| 0.28), pinned at 1e-12.
        @test d <= 1.0e-12
    end
end

@testitem "uxc gradient: fd" setup = [Fixtures, XCGradCheck, UXCGradCheck] begin
    for (mol, coords, name) in (
            (XCGradCheck.skew(Fixtures.o2_triplet()), ((1, 1), (2, 2), (1, 3)), "O2"),
            (XCGradCheck.skew(Fixtures.oh_radical()), ((1, 1), (2, 2), (2, 3)), "OH"),
        ), method in (:pbe, :b3lyp)
        Pα, Pβ = UXCGradCheck.densities(mol, "6-31g")
        G = UXCGradCheck.gradient(mol, "6-31g", method, 1, Pα, Pβ)
        E(a, k, s) = UXCGradCheck.energy(UXCGradCheck.moved(mol, a, k, s), "6-31g", method, 1, Pα, Pβ)
        worst, ratio, noise = XCGradCheck.fd_check(E, G, coords)
        println("uxc gradient fd: $(name) $(method): max |G − g_FD| = $(worst), ratio = $(ratio), δE/h = $(noise)")
        @test ratio <= 1
        @test maximum(abs, sum(G; dims = 1)) <= 1.0e-10
    end
end

# H2+ has one α electron and no β electron: ρβ = 0, so the polarized functional sees an empty spin channel.
@testitem "uxc gradient: one electron" setup = [Fixtures, XCGradCheck, UXCGradCheck] begin
    using QuantumEngine.System: Atom, Molecule
    using QuantumEngine.Units: ANGSTROM_TO_BOHR
    mol = Molecule([Atom("H", [0.0, 0.0, 0.0]), Atom("H", [0.0, 0.0, 0.74 * ANGSTROM_TO_BOHR])]; charge = 1, multiplicity = 2)
    Pα, Pβ = UXCGradCheck.densities(mol, "6-31g")
    @test iszero(Pβ)
    for method in (:lda, :pbe, :b3lyp)
        G = UXCGradCheck.gradient(mol, "6-31g", method, 1, Pα, Pβ)
        @test all(isfinite, G)
        E(a, k, s) = UXCGradCheck.energy(UXCGradCheck.moved(mol, a, k, s), "6-31g", method, 1, Pα, Pβ)
        worst, ratio, noise = XCGradCheck.fd_check(E, G, ((1, 3), (2, 3)))
        println("uxc gradient one electron: $(method): max |G − g_FD| = $(worst), ratio = $(ratio)")
        @test ratio <= 1
    end
end

@testitem "uxc gradient: determinism at four workers" begin
    using QuantumEngine
    child = joinpath(pkgdir(QuantumEngine), "test", "threads", "gradients_child.jl")
    cmd = `$(Base.julia_cmd()) -t 4,0 --gcthreads=1,0 --startup-file=no --project=$(Base.active_project()) $child unrestricted`
    out = IOBuffer()
    ok = success(pipeline(addenv(cmd, "JULIA_LOAD_PATH" => join(LOAD_PATH, Sys.iswindows() ? ";" : ":")); stdout = out, stderr = out))
    ok || print(String(take!(out)))
    @test ok
end

@testitem "uxc gradient: StrictMode policy" tags = [:checks] setup = [Fixtures, UXCGradCheck] begin
    using QuantumEngine: build_basis
    using QuantumEngine.DFT: build_grid, grid_level_spec, resolve_functional, XCGradientWorkspace, xc_gradient!
    using StrictModeTest: @test_noalloc
    mol = Fixtures.oh_radical()
    Pα, Pβ = UXCGradCheck.densities(mol, "6-31g")
    bs = build_basis(mol, "6-31g")
    grid = build_grid(mol, bs, grid_level_spec(1))
    ws = XCGradientWorkspace{Float64}(resolve_functional(Val(:pbe), Float64), grid, bs, mol)
    G = zeros(2, 3)
    @test (@test_noalloc xc_gradient!(G, ws, Pα, Pβ)) === G
    @test (@test_noalloc xc_gradient!(G, ws, Pα, Pβ; include_weight_derivative = false)) === G
    close(ws)
    ws2 = XCGradientWorkspace{Float64}(resolve_functional(Val(:pbe), Float64), grid, bs, mol; nworkers = 2)
    @test (@test_noalloc xc_gradient!(G, ws2, Pα, Pβ)) === G
    close(ws2)
end

@testitem "uxc gradient: generic, float32 and errors" setup = [Fixtures, XCGradCheck, UXCGradCheck] begin
    using QuantumEngine: build_basis
    using QuantumEngine.System: Atom, Molecule
    using QuantumEngine.DFT: build_grid, grid_level_spec, resolve_functional, XCGradientWorkspace, xc_gradient!
    using OffsetArrays: OffsetArray
    mol = Fixtures.oh_radical()
    Pα, Pβ = UXCGradCheck.densities(mol, "6-31g")
    n = size(Pα, 1)
    bs = build_basis(mol, "6-31g")
    grid = build_grid(mol, bs, grid_level_spec(1))
    pbe = resolve_functional(Val(:pbe), Float64)
    ws = XCGradientWorkspace{Float64}(pbe, grid, bs, mol)
    G0 = zeros(2, 3)
    xc_gradient!(G0, ws, Pα, Pβ)
    G = zeros(2, 3)
    xc_gradient!(G, ws, view(Pα, :, :), view(Pβ, :, :))
    @test G == G0
    GO = OffsetArray(zeros(2, 3), 0:1, 5:7)
    xc_gradient!(GO, ws, OffsetArray(Pα, 3:(n + 2), 0:(n - 1)), OffsetArray(Pβ, 0:(n - 1), 3:(n + 2)))
    @test collect(GO) == G0
    # Without the Becke term the gradient differs from the full one; the rows still sum to zero.
    Gb = zeros(2, 3)
    xc_gradient!(Gb, ws, Pα, Pβ; include_weight_derivative = false)
    @test maximum(abs, Gb .- G0) > 1.0e-3
    @test maximum(abs, sum(Gb; dims = 1)) <= 1.0e-10
    @test_throws "dft: G must be 2 × 3, got 3 × 3" xc_gradient!(zeros(3, 3), ws, Pα, Pβ)
    @test_throws "dft: the α density matrix must be" xc_gradient!(zeros(2, 3), ws, zeros(n, n - 1), Pβ)
    @test_throws "dft: the β density matrix must be" xc_gradient!(zeros(2, 3), ws, Pα, zeros(n - 1, n))
    close(ws)
    @test_throws "dft: the exchange-correlation gradient supports the families lda and gga, not mgga" XCGradientWorkspace{Float64}(resolve_functional(Val(:tpss), Float64), grid, bs, mol)
    @test_throws "not none (method rhf)" XCGradientWorkspace{Float64}(resolve_functional(Val(:rhf), Float64), grid, bs, mol)
    # Float32 against Float64 at the same grid level; measured max difference 1.9e-4, pinned at 6e-4.
    mol32 = Molecule([Atom(a.symbol, Float32.(a.position)) for a in mol.atoms]; multiplicity = mol.multiplicity)
    bs32 = build_basis(mol32, "6-31g", Float32)
    grid32 = build_grid(mol32, bs32, grid_level_spec(1), Float32)
    ws32 = XCGradientWorkspace{Float32}(resolve_functional(Val(:pbe), Float32), grid32, bs32, mol32)
    G32 = zeros(Float32, 2, 3)
    xc_gradient!(G32, ws32, Float32.(Pα), Float32.(Pβ))
    close(ws32)
    println("uxc gradient float32: max |G32 − G64| = ", maximum(abs.(Float64.(G32) .- G0)))
    @test eltype(G32) === Float32
    @test maximum(abs.(Float64.(G32) .- G0)) <= 6.0e-4
end
