# The restricted exchange-correlation energy and potential on the molecular grid.

@testmodule XCCheck begin
    using LinearAlgebra: Diagonal
    using QuantumEngine: build_basis
    using QuantumEngine.Integrals: Integrals, DeviceTask
    using QuantumEngine.SCF: run_scf, RestrictedReference, HartreeFock, DirectJK, SCFOptions, total_density
    using QuantumEngine.DFT: MolecularGrid, build_grid, grid_level_spec, resolve_functional, XCWorkspace, xc_energy_potential!, AOBatch, XCPoints, _device_host, ao_gradient, ao_values, evaluate_aos!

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

    # The work of a device on the host, in dense products. The numbers at the points `bad` are
    # replaced: ρ by -1 (`:density`), of β alone (`:beta`), τ by -1 (`:tau`), or all of them by NaN (`:nan`).
    struct HostDevice{G, B}
        grid::G
        bs::B
        bad::Vector{Int}
        kind::Symbol
    end
    function Integrals.device_work(job::HostDevice, host::Vector{Matrix{T}}, phase::Int) where {T}
        spins = isodd(phase) ? (1:1) : (1:2)
        phase > 2 && foreach(s -> fill!(host[6 + s], zero(T)), spins)
        for (ib, r) in enumerate(job.grid.batches), s in spins
            b = AOBatch{T}(job.bs.nao, length(r))
            evaluate_aos!(b, job.bs, job.grid.points, r, job.grid.shell_lists[ib])
            φ, idx, rows = Matrix(ao_values(b)), b.idx[1:b.nφ], (5s - 4):5s
            ∇φ = [Matrix(ao_gradient(b, c)) for c in 1:3]
            if phase <= 2
                P = host[s][idx, idx]
                D = view(host[2 + phase], rows, r)
                D[1, :] = sum(φ .* (P * φ); dims = 1)
                for c in 1:3
                    D[1 + c, :] = 2 .* sum(∇φ[c] .* (P * φ); dims = 1)
                end
                D[5, :] = sum(c -> sum(∇φ[c] .* (P * ∇φ[c]); dims = 1), 1:3) ./ 2
                points = [p for (p, q) in enumerate(r) if q in job.bad && !(job.kind === :beta && s == 1)]
                D[job.kind === :nan ? (1:5) : job.kind === :tau ? (5:5) : (1:1), points] .= job.kind === :nan ? T(NaN) : -one(T)
            else
                C = host[2 + phase][rows, r]
                B = φ .* C[1:1, :] .+ sum(c -> ∇φ[c] .* C[(1 + c):(1 + c), :], 1:3)
                host[6 + s][idx, idx] .+= φ * B' .+ B * φ' .+ 2 .* sum(c -> (∇φ[c] .* C[5:5, :]) * ∇φ[c]', 1:3)
            end
        end
        return nothing
    end

    # Give `ws` a `HostDevice` on `grid`.
    function add_device!(ws, grid::MolecularGrid{T}, bs; bad = Int[], kind = :density) where {T}
        job, w = ws.job, ws.job.workers[1]
        push!(job.device, DeviceTask{T}(HostDevice(grid, bs, bad, kind), _device_host(XCPoints(grid), job.P, job.Pβ, w.V, w.Vβ)))
        return ws
    end

    # E_xc, the potentials for one or two density matrices and the number of batches evaluated on the host, with a `HostDevice`.
    function evaluate_on_device(method, grid::MolecularGrid{T}, bs, Ps...; nworkers = 1, bad = Int[], kind = :density) where {T}
        ws = XCWorkspace{T}(resolve_functional(Val(method), T), grid, bs; nworkers)
        job = ws.job
        try
            add_device!(ws, grid, bs; bad, kind)
            Vs = map(P -> fill(T(NaN), size(P)), Ps)
            E = xc_energy_potential!(Vs..., ws, Ps...)
            return E, Vs, Int(sum(w -> w.energy[2], job.workers))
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
    using QuantumEngine.DFT: build_grid, grid_level_spec, resolve_functional, XCWorkspace, xc_energy_potential!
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

    # The same energy and potential with the densities and the potential formed on a device, for each family and for two spin
    # densities that differ. The entries are sums of products in another order: a measured margin (c), 3.6e-15 Ha at most (2026-12-23).
    coarse = build_grid(mol, bs, grid_level_spec(0))
    bound = 5.0e-14
    Pα, Pβ = P ./ 2 .+ 0.2 .* dP, P ./ 2 .- 0.1 .* dP
    for method in (:lda, :pbe, :tpss)
        E, V = XCCheck.evaluate(method, coarse, bs, P)
        for (nworkers, bad, kind) in ((2, Int[], :density), (1, [1, 700], :density), (1, [1, 700], :tau), (1, [1, 700], :nan))
            Ed, (Vd,), replaced = XCCheck.evaluate_on_device(method, coarse, bs, P; nworkers, bad, kind)
            @test replaced == length(bad)
            err = max(abs(Ed - E), maximum(abs, Vd .- V))
            @test err <= bound
        end
        ws = XCWorkspace{Float64}(resolve_functional(Val(method), Float64), coarse, bs)
        Vα, Vβ = zeros(bs.nao, bs.nao), zeros(bs.nao, bs.nao)
        E = xc_energy_potential!(Vα, Vβ, ws, Pα, Pβ)
        close(ws)
        for (bad, kind) in ((Int[], :density), ([1, 700], :beta), ([1, 700], :tau), ([1, 700], :nan))
            Ed, (Vdα, Vdβ), replaced = XCCheck.evaluate_on_device(method, coarse, bs, Pα, Pβ; bad, kind)
            @test replaced == length(bad)
            err = max(abs(Ed - E), maximum(abs, Vdα .- Vα), maximum(abs, Vdβ .- Vβ))
            @test err <= bound
        end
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

@testitem "xc: determinism at four workers" setup = [ThreadSections] begin
    @test ThreadSections.passed("xc: determinism at four workers")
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
    @test_throws "dft: the exchange-correlation potential supports the families lda, gga and mgga, not none (method rhf)" XCWorkspace{Float64}(resolve_functional(Val(:rhf), Float64), grid, bs)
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
    close(ws)
    @test_throws "dft: a device needs a KernelAbstractions backend (load KernelAbstractions and Metal, CUDA or AMDGPU), got a value of type String" XCWorkspace(pbe, grid, bs; backend = "x", nworkers = 2)
end

@testitem "xc: outputs reject a family that has no such outputs" setup = [Fixtures] begin
    using QuantumEngine: build_basis
    using QuantumEngine.DFT: DFT, build_grid, grid_level_spec, resolve_functional, XCWorkspace
    mol = Fixtures.water()
    bs = build_basis(mol, "6-31g")
    grid = build_grid(mol, bs, grid_level_spec(0))
    ws = XCWorkspace{Float64}(resolve_functional(Val(:pbe), Float64), grid, bs)
    @test_throws "not meta" DFT._xc_outputs(ws.job.f, ws.job.workers[1].batch, Val(:meta))
    @test_throws "not none" DFT._xc_outputs_spin(nothing, ws.job.workers[1].batch, Val(:none))
    close(ws)
end
