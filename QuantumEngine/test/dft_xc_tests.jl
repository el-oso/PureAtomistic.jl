# The restricted exchange-correlation energy and potential on the molecular grid.

@testmodule XCCheck begin
    using LinearAlgebra: Diagonal
    using QuantumEngine: build_basis
    using QuantumEngine.SCF: run_scf, RestrictedReference, HartreeFock, DirectJK, SCFOptions, total_density
    using QuantumEngine.DFT: build_grid, grid_level_spec, resolve_functional, XCWorkspace, xc_energy_potential!

    # The converged RHF run of `mol` in `name`.
    rhf(mol, name) =
        run_scf(RestrictedReference(), mol, build_basis(mol, name), HartreeFock(DirectJK()); options = SCFOptions(energy_tol = 1.0e-10))

    # A symmetric perturbation that keeps P ± h δP positive semi-definite for h < 1: a reweighting of
    # the occupied orbitals, so no density goes negative.
    function perturbation(r)
        C = r.mo_coefficients[1][:, 1:5]
        return 2 .* (C * Diagonal([1.0, -0.7, 0.4, 0.9, -0.3]) * C')
    end

    # E_xc and V_xc of the functional `method` for `P` on `grid`.
    function evaluate(method, grid, bs, P; nworkers = 1)
        ws = XCWorkspace{Float64}(resolve_functional(Val(method), Float64), grid, bs; nworkers)
        try
            V = zeros(bs.nao, bs.nao)
            E = xc_energy_potential!(V, ws, P)
            return E, V
        finally
            close(ws)
        end
    end
end

@testitem "xc: energy against a dense reference" setup = [Fixtures, XCCheck] begin
    using QuantumEngine: build_basis
    using QuantumEngine.SCF: total_density
    using QuantumEngine.DFT: AOBatch, evaluate_aos!, build_grid, grid_level_spec, resolve_functional
    using PureXC: xc_derivatives
    mol = Fixtures.water()
    bs = build_basis(mol, "6-31g")
    P = total_density(XCCheck.rhf(mol, "6-31g"))
    grid = build_grid(mol, bs, grid_level_spec(1))
    E, V = XCCheck.evaluate(:pbe, grid, bs, P)
    f = resolve_functional(Val(:pbe), Float64).functional
    # A scalar loop over every point with every shell, the density sums and the accumulations in
    # BigFloat, and PureXC's per-point derivatives in Float64.
    all_shells = collect(eachindex(bs.shells))
    b = AOBatch{Float64}(bs.nao, 1)
    Eref = Ref(big"0.0")
    Eabs = Ref(0.0)
    Vabs = zeros(bs.nao, bs.nao)
    Vref = zeros(BigFloat, bs.nao, bs.nao)
    Pb = BigFloat.(P)
    for p in axes(grid.points, 2)
        evaluate_aos!(b, bs, grid.points, p:p, all_shells)
        φ = BigFloat.(b.φ[1:bs.nao, 1])
        ∇φ = BigFloat.(b.∇φ[1:bs.nao, 1, :])
        Pφ = Pb * φ
        ρ = sum(φ .* Pφ)
        g = [2 * sum(∇φ[:, c] .* Pφ) for c in 1:3]
        σ = sum(abs2, g)
        d = xc_derivatives(f, Val(1), Float64(max(ρ, 0)), Float64(σ))
        w = BigFloat(grid.weights[p])
        Eref[] += w * d.e
        Eabs[] += abs(Float64(w) * d.e)
        # V = w [ vρ φφᵀ + 2 vσ ∇ρ·(∇φ φᵀ + φ ∇φᵀ) ]
        h = sum(g[c] .* ∇φ[:, c] for c in 1:3)
        Vref .+= w .* (d.vrho .* (φ * φ') .+ 2 .* d.vsigma .* (h * φ' .+ φ * h'))
        ha = abs.(Float64.(h)); pa = abs.(Float64.(φ))
        Vabs .+= abs(Float64(w)) .* (abs(d.vrho) .* (pa * pa') .+ 2 .* abs(d.vsigma) .* (ha * pa' .+ pa * ha'))
    end
    # A sum of n terms in Float64 errs by at most n eps times the sum of the absolute terms: the bound
    # is that for E (Σ|w e|) and entry by entry for V (Σ of the absolute terms of the entry). On water
    # at level 1 (67516 points) the measured errors are 1.3e-5 (E) and 9.4e-5 (V, largest entry) of their bounds.
    n = size(grid.points, 2)
    @test abs(E - Float64(Eref[])) <= n * eps() * Eabs[]
    @test all(abs.(V .- Float64.(Vref)) .<= n * eps() .* Vabs)
end

@testitem "xc: potential is the energy derivative" setup = [Fixtures, XCCheck] begin
    using QuantumEngine: build_basis
    using QuantumEngine.SCF: total_density
    using QuantumEngine.DFT: build_grid, grid_level_spec
    mol = Fixtures.water()
    bs = build_basis(mol, "6-31g")
    r = XCCheck.rhf(mol, "6-31g")
    P = total_density(r)
    dP = XCCheck.perturbation(r)
    grid = build_grid(mol, bs, grid_level_spec(1))
    # tr(V δP) against the central difference of E_xc[P + h δP], h = 1e-4: the difference is O(h²)
    # (1.8e-7 at h = 1e-3, 1.8e-9 at h = 1e-4 for PBE). Measured at h = 1e-4: PBE 1.8e-9, LDA 1.9e-9,
    # BLYP 1.8e-9, B3LYP 1.4e-9; bound 3e-9.
    h = 1.0e-4
    for method in (:pbe, :lda, :blyp, :b3lyp)
        _, V = XCCheck.evaluate(method, grid, bs, P)
        Ep, _ = XCCheck.evaluate(method, grid, bs, P .+ h .* dP)
        Em, _ = XCCheck.evaluate(method, grid, bs, P .- h .* dP)
        @test abs((Ep - Em) / 2h - sum(V .* dP)) <= 3.0e-9
    end
end

@testitem "xc: screening" setup = [Fixtures, XCCheck] begin
    using QuantumEngine: build_basis
    using QuantumEngine.SCF: total_density
    using QuantumEngine.DFT: build_grid, grid_level_spec, MolecularGrid
    for (mol, name) in ((Fixtures.water(), "6-31g"), (Fixtures.benzene(), "6-31g"))
        bs = build_basis(mol, name)
        P = total_density(XCCheck.rhf(mol, name))
        grid = build_grid(mol, bs, grid_level_spec(1))
        full = MolecularGrid(
            grid.points, grid.weights, grid.atom_of_point, grid.batches,
            [collect(eachindex(bs.shells)) for _ in grid.batches], grid.max_batch,
        )
        E, V = XCCheck.evaluate(:pbe, grid, bs, P)
        Ef, Vf = XCCheck.evaluate(:pbe, full, bs, P)
        # The screen drops a shell only where its value is below 1e-15, so the energy and the potential
        # change by at most about that. Measured |ΔE| and max |ΔV|: 0 and 0 for water, 0 and 1.3e-18 for
        # benzene; bound 1e-15 for both.
        @test abs(E - Ef) <= 1.0e-15
        @test maximum(abs.(V .- Vf)) <= 1.0e-15
    end
end

@testitem "xc: determinism at four workers" begin
    using QuantumEngine
    child = joinpath(pkgdir(QuantumEngine), "test", "threads", "xc_child.jl")
    cmd = `$(Base.julia_cmd()) -t 4,0 --gcthreads=1,0 --startup-file=no --project=$(Base.active_project()) $child`
    out = IOBuffer()
    ok = success(pipeline(addenv(cmd, "JULIA_LOAD_PATH" => join(LOAD_PATH, Sys.iswindows() ? ";" : ":")); stdout = out, stderr = out))
    ok || print(String(take!(out)))
    @test ok
end

@testitem "xc: generic" setup = [Fixtures, XCCheck] begin
    using QuantumEngine: build_basis
    using QuantumEngine.SCF: total_density
    using QuantumEngine.DFT: build_grid, grid_level_spec, resolve_functional, XCWorkspace, xc_energy_potential!
    using OffsetArrays: OffsetArray
    mol = Fixtures.water()
    bs = build_basis(mol, "6-31g")
    P = total_density(XCCheck.rhf(mol, "6-31g"))
    grid = build_grid(mol, bs, grid_level_spec(0))
    ws = XCWorkspace{Float64}(resolve_functional(Val(:pbe), Float64), grid, bs)
    V0 = zeros(bs.nao, bs.nao)
    E0 = xc_energy_potential!(V0, ws, P)
    n = bs.nao
    Vv = zeros(n, n)
    @test xc_energy_potential!(view(Vv, :, :), ws, view(P, :, :)) == E0
    @test Vv == V0
    VO = OffsetArray(zeros(n, n), 0:(n - 1), 5:(n + 4))
    @test xc_energy_potential!(VO, ws, OffsetArray(P, 3:(n + 2), 0:(n - 1))) == E0
    @test collect(VO) == V0
    # A Float32 grid and workspace: the energy within the precision of the weights.
    g32 = build_grid(mol, bs, grid_level_spec(0), Float32)
    ws32 = XCWorkspace{Float32}(resolve_functional(Val(:pbe), Float64), g32, bs)
    E32 = xc_energy_potential!(zeros(Float32, n, n), ws32, Float32.(P))
    # Measured |E32 - E64|: 1.2e-7. The bound is 1e-5, about 9 eps(Float32) |E|: the two grids differ by a few points.
    @test abs(E32 - E0) <= 1.0e-5
    close(ws)
    close(ws32)
end

@testitem "xc: errors" setup = [Fixtures, XCCheck] begin
    using QuantumEngine: build_basis
    using QuantumEngine.DFT: build_grid, grid_level_spec, resolve_functional, XCWorkspace, xc_energy_potential!
    mol = Fixtures.water()
    bs = build_basis(mol, "6-31g")
    grid = build_grid(mol, bs, grid_level_spec(0))
    pbe = resolve_functional(Val(:pbe), Float64)
    @test_throws "dft: the exchange-correlation potential supports the families lda and gga, not mgga (method tpss)" XCWorkspace{Float64}(resolve_functional(Val(:tpss), Float64), grid, bs)
    @test_throws "not none (method rhf)" XCWorkspace{Float64}(resolve_functional(Val(:rhf), Float64), grid, bs)
    @test_throws "dft: nworkers must be at least 1, got 0" XCWorkspace{Float64}(pbe, grid, bs; nworkers = 0)
    @test_throws "dft: the grid is a MolecularGrid{Float64} but the workspace is for Float32" XCWorkspace{Float32}(pbe, grid, bs)
    ws = XCWorkspace(pbe, grid, bs)
    n = bs.nao
    @test_throws "dft: V must be 13 × 13, got 12 × 13" xc_energy_potential!(zeros(n - 1, n), ws, zeros(n, n))
    @test_throws "dft: the density matrix must be 13 × 13, got 13 × 12" xc_energy_potential!(zeros(n, n), ws, zeros(n, n - 1))
    # A negative density that is not rounding: the error names the grid point.
    P = zeros(n, n)
    P[1, 1] = -1.0
    @test_throws "dft: density" xc_energy_potential!(zeros(n, n), ws, P)
    # A pooled workspace refuses to run after `close`.
    close(ws)
    ws2 = XCWorkspace(pbe, grid, bs; nworkers = 2)
    close(ws2)
    @test_throws "closed" xc_energy_potential!(zeros(n, n), ws2, zeros(n, n))
end

@testitem "xc: kernels hold the StrictMode policy" tags = [:checks] setup = [Fixtures, XCCheck] begin
    using QuantumEngine: build_basis
    using QuantumEngine.SCF: total_density
    using QuantumEngine.DFT: DFT, build_grid, grid_level_spec, resolve_functional, XCWorkspace, xc_energy_potential!
    using StrictModeTest: test_signatures, @test_noalloc
    mol = Fixtures.water()
    bs = build_basis(mol, "6-31g")
    P = total_density(XCCheck.rhf(mol, "6-31g"))
    n = bs.nao
    grid = build_grid(mol, bs, grid_level_spec(0))
    for method in (:lda, :pbe), nworkers in (1, 2)
        ws = XCWorkspace{Float64}(resolve_functional(Val(method), Float64), grid, bs; nworkers)
        V = zeros(n, n)
        @test (@test_noalloc xc_energy_potential!(V, ws, P)) isa Float64
        close(ws)
    end
    bs32 = build_basis(mol, "6-31g", Float32)
    grid32 = build_grid(mol, bs32, grid_level_spec(0), Float32)
    ws32 = XCWorkspace{Float32}(resolve_functional(Val(:pbe), Float32), grid32, bs32)
    V32 = zeros(Float32, n, n)
    @test (@test_noalloc xc_energy_potential!(V32, ws32, Float32.(P))) isa Float32
    close(ws32)
    ws = XCWorkspace{Float64}(resolve_functional(Val(:pbe), Float64), grid, bs)
    J = typeof(ws.job)
    W = eltype(ws.job.workers)
    M = Matrix{Float64}
    sigs = Any[
        (xc_energy_potential!, (M, typeof(ws), M)),
        (DFT.chunk!, (J, Int, Int)),
        (DFT._xc_batch!, (W, J, Int)),
        (DFT._copy_through_axes!, (M, M)),
        (close, (typeof(ws),)),
        (DFT._xc_family, (Nothing,)),
        (DFT._xc_family, (typeof(ws.job.f),)),
    ]
    @test all(f -> f.status === :pass, test_signatures(sigs; guarantees = (:typestable, :noboxing)))
    @test_throws "not mgga" DFT._xc_outputs(ws.job.f, ws.job.workers[1].batch, Val(:mgga))
    @test_throws "not none" DFT._xc_outputs_spin(nothing, ws.job.workers[1].batch, Val(:none))
    close(ws)
end
