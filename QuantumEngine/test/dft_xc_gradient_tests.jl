# The restricted exchange-correlation gradient at a fixed density against central differences of
# the energy it differentiates, with the grid rebuilt at each displaced geometry.

@testmodule XCGradCheck begin
    using QuantumEngine: build_basis
    using QuantumEngine.System: Atom, Molecule
    using QuantumEngine.SCF: run_scf, RestrictedReference, HartreeFock, DirectJK, SCFOptions, total_density
    using QuantumEngine.DFT: build_grid, grid_level_spec, resolve_functional, XCWorkspace, xc_energy_potential!,
        XCGradientWorkspace, xc_gradient!

    export moved, energy, gradient, fd_check, density_of, skew

    # `mol` with every atom moved by a fixed offset of about 0.1 bohr in each direction, so that the
    # molecule has no symmetry plane and every component of its gradient is nonzero.
    skew(mol) = Molecule(
        [Atom(x.symbol, [x.position[i] + 0.1 * sin(3n + i) for i in 1:3]) for (n, x) in enumerate(mol.atoms)];
        multiplicity = mol.multiplicity, charge = mol.charge,
    )

    density_of(mol, basis) =
        total_density(run_scf(RestrictedReference(), mol, build_basis(mol, basis), HartreeFock(DirectJK()); options = SCFOptions(energy_tol = 1.0e-10)))

    function moved(mol, a, k, s)
        atoms = [Atom(x.symbol, [x.position[i] + (n == a && i == k ? s : 0.0) for i in 1:3]) for (n, x) in enumerate(mol.atoms)]
        return Molecule(atoms; multiplicity = mol.multiplicity, charge = mol.charge)
    end

    # E_xc of `P` for `mol` on the grid of `level` built at the geometry of `mol`.
    function energy(mol, basis, method, level, P)
        bs = build_basis(mol, basis)
        grid = build_grid(mol, bs, grid_level_spec(level))
        ws = XCWorkspace{Float64}(resolve_functional(Val(method), Float64), grid, bs)
        try
            return xc_energy_potential!(zeros(bs.nao, bs.nao), ws, P)
        finally
            close(ws)
        end
    end

    function gradient(mol, basis, method, level, P; weight = true, nworkers = 1)
        bs = build_basis(mol, basis)
        grid = build_grid(mol, bs, grid_level_spec(level))
        ws = XCGradientWorkspace{Float64}(resolve_functional(Val(method), Float64), grid, bs, mol; nworkers)
        try
            G = zeros(length(mol.atoms), 3)
            xc_gradient!(G, ws, P; include_weight_derivative = weight)
            return G
        finally
            close(ws)
        end
    end

    # (worst, ratio, noise): central differences at h = 1e-4 and 2h of `E(a, k, s)` for each `(a, k)`;
    # `noise` is δE/h with δE the largest residual of a degree-5 polynomial through the energy at
    # s = j h/2, j = -4:4, scaled by √3 (residual degrees of freedom); `ratio` is the largest
    # |G − g_FD(h)| / (2 (t + δE/h)) with t = |g_FD(2h) − g_FD(h)|/3 the Richardson estimate.
    function fd_check(E, G, coords)
        h = 1.0e-4
        xs = collect(-4:4) .* (h / 2)
        Vd = [x^p for x in xs, p in 0:5]
        worst, ratio, noise = 0.0, 0.0, 0.0
        for (a, k) in coords
            es = [E(a, k, s) for s in xs]
            g1 = (es[7] - es[3]) / 2h
            g2 = (es[9] - es[1]) / 4h
            δ = sqrt(3.0) * maximum(abs, es .- Vd * (Vd \ es)) / h
            d = abs(G[a, k] - g1)
            worst = max(worst, d)
            ratio = max(ratio, d / (2 * (abs(g2 - g1) / 3 + δ)))
            noise = max(noise, δ)
        end
        return worst, ratio, noise
    end
end

@testitem "xc gradient: fd at fixed density" setup = [Fixtures, XCGradCheck] begin
    mol = XCGradCheck.skew(Fixtures.water())
    P = XCGradCheck.density_of(mol, "6-31g*")
    coords = ((1, 1), (2, 2), (3, 3))
    for method in (:lda, :pbe, :blyp, :b3lyp), level in (1, 3)
        G = XCGradCheck.gradient(mol, "6-31g*", method, level, P)
        E(a, k, s) = XCGradCheck.energy(XCGradCheck.moved(mol, a, k, s), "6-31g*", method, level, P)
        worst, ratio, noise = XCGradCheck.fd_check(E, G, coords)
        println("xc gradient fd: $(method) level $(level): max |G − g_FD| = $(worst), ratio = $(ratio), δE/h = $(noise)")
        @test ratio <= 1
        # Every term is added to one atom and subtracted from another, so the rows sum to zero up to
        # rounding; pinned at 1e-10 (the sums run over 1e4 points).
        @test maximum(abs, sum(G; dims = 1)) <= 1.0e-10
    end
end

# Dropping the Becke weight term leaves a gradient that no longer differentiates the energy.
@testitem "xc gradient: weight term" setup = [Fixtures, XCGradCheck] begin
    mol = XCGradCheck.skew(Fixtures.water())
    P = XCGradCheck.density_of(mol, "6-31g*")
    coords = ((1, 1), (2, 2), (3, 3))
    G = XCGradCheck.gradient(mol, "6-31g*", :pbe, 1, P; weight = false)
    E(a, k, s) = XCGradCheck.energy(XCGradCheck.moved(mol, a, k, s), "6-31g*", :pbe, 1, P)
    worst, ratio, noise = XCGradCheck.fd_check(E, G, coords)
    println("xc gradient without the weight term: max |G − g_FD| = $(worst), ratio = $(ratio)")
    @test ratio > 1
end

@testitem "xc gradient: determinism at four workers" begin
    using QuantumEngine
    child = joinpath(pkgdir(QuantumEngine), "test", "threads", "gradients_child.jl")
    cmd = `$(Base.julia_cmd()) -t 4,0 --gcthreads=1,0 --startup-file=no --project=$(Base.active_project()) $child`
    out = IOBuffer()
    ok = success(pipeline(addenv(cmd, "JULIA_LOAD_PATH" => join(LOAD_PATH, Sys.iswindows() ? ";" : ":")); stdout = out, stderr = out))
    ok || print(String(take!(out)))
    @test ok
end

@testitem "xc gradient: generic and float32" setup = [Fixtures, XCGradCheck] begin
    using QuantumEngine: build_basis
    using QuantumEngine.System: Atom, Molecule
    using QuantumEngine.DFT: build_grid, grid_level_spec, resolve_functional, XCGradientWorkspace, xc_gradient!
    using OffsetArrays: OffsetArray
    mol = Fixtures.water()
    P = XCGradCheck.density_of(mol, "6-31g")
    n = size(P, 1)
    G0 = XCGradCheck.gradient(mol, "6-31g", :pbe, 1, P)
    bs = build_basis(mol, "6-31g")
    grid = build_grid(mol, bs, grid_level_spec(1))
    ws = XCGradientWorkspace{Float64}(resolve_functional(Val(:pbe), Float64), grid, bs, mol)
    G = zeros(3, 3)
    xc_gradient!(G, ws, view(P, :, :))
    @test G == G0
    GO = OffsetArray(zeros(3, 3), -1:1, 4:6)
    xc_gradient!(GO, ws, OffsetArray(P, 3:(n + 2), 0:(n - 1)))
    @test parent(GO) == G0
    # Accumulates into G.
    xc_gradient!(G, ws, P)
    @test G == 2 .* G0
    @test_throws "dft: G must be 3 × 3, got 2 × 3" xc_gradient!(zeros(2, 3), ws, P)
    @test_throws "dft: the density matrix must be" xc_gradient!(zeros(3, 3), ws, zeros(2, 2))
    close(ws)
    # Float32: the Float64 gradient of the same density. Class (c): measured max difference printed.
    mol32 = Molecule([Atom(a.symbol, Float32.(a.position)) for a in mol.atoms])
    bs32 = build_basis(mol32, "6-31g", Float32)
    grid32 = build_grid(mol32, bs32, grid_level_spec(1), Float32)
    ws32 = XCGradientWorkspace{Float32}(resolve_functional(Val(:pbe), Float32), grid32, bs32, mol32)
    G32 = zeros(Float32, 3, 3)
    xc_gradient!(G32, ws32, Float32.(P))
    close(ws32)
    println("xc gradient float32: max |G32 − G64| = ", maximum(abs.(Float64.(G32) .- G0)))
    @test eltype(G32) === Float32
    # Measured 1.46e-4 (max |G0| 0.28); the pin is 5e-4.
    @test maximum(abs.(Float64.(G32) .- G0)) <= 5.0e-4
    # A meta-GGA is refused.
    @test_throws "dft: the exchange-correlation gradient supports the families lda and gga" XCGradientWorkspace{Float64}(resolve_functional(Val(:tpss), Float64), grid, bs, mol)
end

@testitem "xc gradient: StrictMode policy" tags = [:checks] setup = [Fixtures, XCGradCheck] begin
    using QuantumEngine: build_basis
    using QuantumEngine.DFT: build_grid, grid_level_spec, resolve_functional, XCGradientWorkspace, xc_gradient!
    using QuantumEngine.DFT: DFT
    using StrictModeTest: @test_noalloc, test_signatures
    mol = Fixtures.water()
    P = XCGradCheck.density_of(mol, "6-31g")
    bs = build_basis(mol, "6-31g")
    grid = build_grid(mol, bs, grid_level_spec(1))
    ws = XCGradientWorkspace{Float64}(resolve_functional(Val(:pbe), Float64), grid, bs, mol)
    G = zeros(3, 3)
    @test (@test_noalloc xc_gradient!(G, ws, P)) === G
    @test (@test_noalloc xc_gradient!(G, ws, P; include_weight_derivative = false)) === G
    ws2 = XCGradientWorkspace{Float64}(resolve_functional(Val(:pbe), Float64), grid, bs, mol; nworkers = 2)
    @test (@test_noalloc xc_gradient!(G, ws2, P)) === G
    close(ws2)
    J = typeof(ws.job)
    W = eltype(ws.job.workers)
    M = Matrix{Float64}
    sigs = Any[
        (xc_gradient!, (M, typeof(ws), M)),
        (xc_gradient!, (M, typeof(ws), M, M)),
        (DFT.chunk!, (J, Int, Int)),
        (DFT._xc_gradient_batch!, (W, J, Int)),
        (DFT._xc_products!, (W, M)),
        (DFT._energy_density, (typeof(ws.job.workers[1].out), Int)),
        (DFT._xc_basis_term!, (W, J, UnitRange{Int})),
        (DFT._xc_gradient_run!, (M, typeof(ws), Bool)),
        (DFT._check_gradient_sizes, (M, typeof(ws))),
        (DFT._xc_grad_worker, (Type{Float64}, typeof(ws.job.f), Int, Int, Int)),
        (close, (typeof(ws),)),
    ]
    @test all(f -> f.status === :pass, test_signatures(sigs; guarantees = (:typestable, :noboxing)))
    close(ws)
end
