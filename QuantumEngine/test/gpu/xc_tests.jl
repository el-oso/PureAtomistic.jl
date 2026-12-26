# The exchange-correlation term on a device against the CPU workspace on the same grid.
@testmodule DeviceXCCheck begin
    using QuantumEngine: QuantumEngine, build_basis
    using QuantumEngine.Basis: BasisSet
    using QuantumEngine.SCF: run_scf, RestrictedReference, UnrestrictedReference, HartreeFock, DirectJK, SCFOptions, alpha_density, beta_density, total_density
    using QuantumEngine.DFT: XCWorkspace, build_grid, grid_level_spec, resolve_functional, xc_energy_potential!, XC_DENSITY, XC_POTENTIAL
    using QuantumEngine.Integrals: run_device!
    const ext = Base.get_extension(QuantumEngine, :QuantumEngineGPUExt)
    const OPTIONS = SCFOptions(energy_tol = 1.0e-10)

    scf(reference, mol) = run_scf(reference, mol, build_basis(mol, "6-31g"), HartreeFock(DirectJK()); options = OPTIONS)
    rhf(mol) = scf(RestrictedReference(), mol)
    uhf(mol) = scf(UnrestrictedReference(), mol)

    workspace(::Type{T}, method, grid, bs; kw...) where {T} = XCWorkspace{T}(resolve_functional(Val(method), T), grid, bs; kw...)

    # The energy and the potentials of one or two density matrices.
    function evaluate(ws, Ps::Matrix{T}...) where {T}
        Vs = map(P -> fill(T(NaN), size(P)), Ps)
        return xc_energy_potential!(Vs..., ws, Ps...), Vs...
    end
    function evaluate(::Type{T}, method, grid, bs, Ps::Matrix{T}...; kw...) where {T}
        ws = workspace(T, method, grid, bs; kw...)
        try
            return evaluate(ws, Ps...)
        finally
            close(ws)
        end
    end

    # The largest errors allowed, in Ha: of the energy, and of an entry of a potential. Measured margins (c) over the items below,
    # largest over four backends (2026-12-23): energy 1.2e-14 in Float64 (CUDA) and 4.8e-6 in Float32, potential 5.3e-15 (CPU backend)
    # and 1.2e-6 (CUDA).
    energy_bound(::Type{Float64}) = 1.0e-13
    energy_bound(::Type{Float32}) = 5.0e-5
    potential_bound(::Type{Float64}) = 5.0e-14
    potential_bound(::Type{Float32}) = 1.0e-5

    # The bytes of the device task on the CPU backend: measured on aarch64 (2026-12-23), twice that on another platform.
    const BYTES = Sys.ARCH === :aarch64 ? 1728 : 2 * 1728

    # The bytes that any thread allocates during one evaluation, the fewest of five, and those of the device task among them.
    bytes_per_call(V, ws, P) = minimum(_ -> (@allocated xc_energy_potential!(V, ws, P)), 1:5)
    device_bytes(d) = sum(phase -> minimum(_ -> (@allocated run_device!(d, phase)), 1:5), (XC_DENSITY, XC_POTENTIAL))

    # The largest error of the energy and of an entry of the potentials against the CPU workspace.
    function errors(::Type{T}, backend, method, mol, Ps...) where {T}
        bs = build_basis(mol, "6-31g", T)
        grid = build_grid(mol, bs, grid_level_spec(1), T)
        Qs = map(P -> Matrix{T}(P), Ps)
        E, Vs... = evaluate(T, method, grid, bs, Qs...)
        ws = workspace(T, method, grid, bs; backend, nworkers = 2)
        Ed, Vd... = try
            evaluate(ws, Qs...)
        finally
            close(ws)
        end
        println("batches evaluated on the host, ", method, ", ", T, ": ", Int(sum(w -> w.energy[2], ws.job.workers)), " of ", length(grid.batches))
        return Float64(abs(Ed - E)), Float64(maximum(map((V, W) -> maximum(abs, V .- W), Vs, Vd)))
    end
end

@testitem "gpu: xc closed shell" tags = [:gpu] setup = [GPUBackend, DeviceXCCheck, Fixtures] begin
    using .DeviceXCCheck: total_density, rhf, errors, energy_bound, potential_bound
    mol = Fixtures.water()
    P = total_density(rhf(mol))
    for T in precisions
        e, v = errors(T, backend, :pbe, mol, P)
        println("xc errors, water PBE, ", T, ": ", e, " ", v)
        @test e <= energy_bound(T) && v <= potential_bound(T)
    end
end

@testitem "gpu: xc closed shell, LDA and TPSS" tags = [:gpu] setup = [GPUBackend, DeviceXCCheck, Fixtures] begin
    using .DeviceXCCheck: total_density, rhf, errors, energy_bound, potential_bound
    mol = Fixtures.water()
    P = total_density(rhf(mol))
    for T in precisions, method in (:lda, :tpss)
        e, v = errors(T, backend, method, mol, P)
        println("xc errors, water ", method, ", ", T, ": ", e, " ", v)
        @test e <= energy_bound(T) && v <= potential_bound(T)
    end
end

@testitem "gpu: xc spin" tags = [:gpu] setup = [GPUBackend, DeviceXCCheck, Fixtures] begin
    using .DeviceXCCheck: alpha_density, beta_density, uhf, errors, energy_bound, potential_bound
    r = uhf(Fixtures.oh_radical())
    for T in precisions
        e, v = errors(T, backend, :tpss, Fixtures.oh_radical(), alpha_density(r), beta_density(r))
        println("xc errors, OH TPSS, ", T, ": ", e, " ", v)
        @test e <= energy_bound(T) && v <= potential_bound(T)
    end
end

@testitem "gpu: xc spin, PBE and one electron" tags = [:gpu] setup = [GPUBackend, DeviceXCCheck, Fixtures] begin
    using QuantumEngine: build_basis
    using QuantumEngine.DFT: build_grid, grid_level_spec
    using .DeviceXCCheck: alpha_density, beta_density, total_density, rhf, uhf, evaluate, errors, energy_bound, potential_bound
    oh, h = uhf(Fixtures.oh_radical()), uhf(Fixtures.h_atom())
    @test iszero(beta_density(h))
    for T in precisions, (name, mol, r, methods) in (("OH", Fixtures.oh_radical(), oh, (:pbe,)), ("H", Fixtures.h_atom(), h, (:pbe, :tpss))), method in methods
        e, v = errors(T, backend, method, mol, alpha_density(r), beta_density(r))
        println("xc errors, ", name, " ", method, ", ", T, ": ", e, " ", v)
        @test e <= energy_bound(T) && v <= potential_bound(T)
    end
    # Two equal spin densities are the closed shell.
    mol = Fixtures.water()
    P = total_density(rhf(mol))
    for T in precisions, method in (:pbe, :tpss)
        bs = build_basis(mol, "6-31g", T)
        grid = build_grid(mol, bs, grid_level_spec(1), T)
        E, V = evaluate(T, method, grid, bs, Matrix{T}(P); backend)
        Eu, Vα, Vβ = evaluate(T, method, grid, bs, Matrix{T}(P) ./ 2, Matrix{T}(P) ./ 2; backend)
        @test abs(E - Eu) <= energy_bound(T)
        println("xc spin against closed shell, ", method, ", ", T, ": ", abs(E - Eu), " ", max(maximum(abs, Vα .- V), maximum(abs, Vβ .- V)))
        @test max(maximum(abs, Vα .- V), maximum(abs, Vβ .- V)) <= potential_bound(T)
    end
end

@testitem "gpu: xc is the energy derivative" tags = [:gpu] setup = [GPUBackend, DeviceXCCheck, XCCheck, Fixtures] begin
    using QuantumEngine: build_basis
    using QuantumEngine.DFT: build_grid, grid_level_spec
    using .DeviceXCCheck: total_density, rhf, evaluate, workspace
    if Float64 in precisions
        mol = Fixtures.water()
        r = rhf(mol)
        P, D = total_density(r), XCCheck.perturbation(r)
        bs = build_basis(mol, "6-31g")
        ws = workspace(Float64, :pbe, build_grid(mol, bs, grid_level_spec(1)), bs; backend)
        # tr(V D) against the central difference, whose error is O(h²): the step and the bound of the CPU item
        # "xc: potential is the energy derivative", which measured 1.8e-9 for PBE.
        h = 1.0e-4
        _, V = evaluate(ws, P)
        Ep, Em = evaluate(ws, P .+ h .* D)[1], evaluate(ws, P .- h .* D)[1]
        close(ws)
        println("xc derivative: ", abs((Ep - Em) / 2h - sum(V .* D)))
        @test abs((Ep - Em) / 2h - sum(V .* D)) <= 3.0e-9
    end
end

@testitem "gpu: xc arguments" tags = [:gpu] setup = [GPUBackend, DeviceXCCheck, Fixtures] begin
    using OffsetArrays: OffsetArray
    using QuantumEngine: build_basis
    using QuantumEngine.DFT: XCWorkspace, build_grid, grid_level_spec, resolve_functional, xc_device, xc_energy_potential!
    using QuantumEngine.Errors: NumericalError
    using QuantumEngine.Integrals: Integrals, park!, unpark!
    using .DeviceXCCheck: total_density, rhf, evaluate, workspace
    mol = Fixtures.water()
    P0 = total_density(rhf(mol))
    held = Integrals._HELD_THREADS[]
    for T in precisions
        bs = build_basis(mol, "6-31g", T)
        grid = build_grid(mol, bs, grid_level_spec(0), T)
        P = Matrix{T}(P0)
        n = bs.nao
        ws = workspace(T, :pbe, grid, bs; backend)
        E, V = evaluate(ws, P)
        same(a, b) = all(isapprox.(a, b; rtol = 8 * eps(T)))
        # A repeat, a view and offset arrays: the same numbers in the same order.
        @test same(evaluate(ws, P)[1], E) && same(evaluate(ws, P)[2], V)
        Vv = zeros(T, n, n)
        @test same(xc_energy_potential!(view(Vv, :, :), ws, view(P, :, :)), E) && same(Vv, V)
        Vo = OffsetArray(zeros(T, n, n), 0:(n - 1), 5:(n + 4))
        @test same(xc_energy_potential!(Vo, ws, OffsetArray(P, 3:(n + 2), 0:(n - 1))), E) && same(collect(Vo), V)
        # A negative density throws the error of the CPU path, and the next call works.
        N = zeros(T, n, n)
        N[1, 1] = -1
        cpu = workspace(T, :pbe, grid, bs)
        message = try
            evaluate(cpu, N); ""
        catch err
            sprint(showerror, err)
        end
        close(cpu)
        @test occursin("at grid point", message)
        @test_throws message evaluate(ws, N)
        @test_throws NumericalError evaluate(ws, N)
        @test same(evaluate(ws, P)[2], V)
        park!(ws)
        @test_throws "parked" evaluate(ws, P)
        unpark!(ws)
        @test same(evaluate(ws, P)[2], V)
        close(ws)
        @test_throws "closed" evaluate(ws, P)
        # The limit is checked before anything is made on the device; no thread stays taken.
        @test_throws "gpu: the exchange-correlation term needs" workspace(T, :pbe, grid, bs; backend, device_memory_limit_bytes = 1000)
        @test_throws "above device_memory_limit_bytes = 1000" workspace(T, :pbe, grid, bs; backend, device_memory_limit_bytes = 1000)
    end
    @test Integrals._HELD_THREADS[] == held
    if Float64 in precisions
        grid = build_grid(mol, build_basis(mol, "6-31g"), grid_level_spec(0), Float32)
        @test_throws "gpu: the grid is in Float32 but the basis set in Float64" xc_device(backend, grid, build_basis(mol, "6-31g"), Matrix{Float32}[])
    end
end

@testitem "gpu: host bytes per call" tags = [:gpu] setup = [GPUBackend, DeviceXCCheck, Fixtures] begin
    using QuantumEngine: build_basis
    using QuantumEngine.DFT: build_grid, grid_level_spec, xc_energy_potential!
    using .DeviceXCCheck: total_density, rhf, workspace, bytes_per_call, device_bytes
    mol = Fixtures.water()
    P0 = total_density(rhf(mol))
    for T in precisions
        bs = build_basis(mol, "6-31g", T)
        ws = workspace(T, :tpss, build_grid(mol, bs, grid_level_spec(0), T), bs; backend)
        V, P = zeros(T, bs.nao, bs.nao), Matrix{T}(P0)
        xc_energy_potential!(V, ws, P)
        bytes = bytes_per_call(V, ws, P)
        of_device = device_bytes(only(ws.job.device))
        println("host bytes per evaluation, ", T, ": ", bytes, ", of the device task: ", of_device)
        if GPUBackend.NAME == "CPU"
            # The calling path and the functional allocate nothing; the device task allocates in KernelAbstractions.
            @test bytes == of_device
            @test of_device <= DeviceXCCheck.BYTES
        end
        # What an array or a product leaves to the garbage collector counts as used until a finalizer has run, so the memory held is the
        # lowest of several readings.
        held_bytes() = minimum(_ -> (GC.gc(); sleep(0.05); GPUBackend.device_bytes()), 1:5)
        used = Int[]
        ws2 = workspace(T, :tpss, ws.job.grid, bs; backend)
        for n in (10, 90)
            foreach(_ -> xc_energy_potential!(V, ws2, P), 1:n)
            push!(used, held_bytes())
        end
        close(ws2)
        # The CPU backend has no query. A closed workspace, still reachable here, holds nothing on the device.
        if GPUBackend.NAME != "CPU"
            @test used[1] == used[2]
            @test held_bytes() < used[2]
        end
        @test !isempty(ws2.job.device)
        close(ws)
    end
end

@testitem "gpu: xc stored orbitals" tags = [:gpu] setup = [GPUBackend, DeviceXCCheck, Fixtures] begin
    using QuantumEngine: build_basis
    using QuantumEngine.DFT: DFT, build_grid, grid_level_spec, xc_device
    using .DeviceXCCheck: ext, total_density, rhf, evaluate, workspace, energy_bound, potential_bound
    mol = Fixtures.water()
    P = total_density(rhf(mol))
    for T in precisions, method in (:pbe, :tpss)
        bs = build_basis(mol, "6-31g", T)
        grid = build_grid(mol, bs, grid_level_spec(0), T)
        tau = method === :tpss
        blocks = ext._host_blocks(grid, bs, 1000)
        orbitals = [4 * ext._rows(b.nφ) * b.n * sizeof(T) for b in blocks.blocks]
        needed = ext._xc_bytes(T, size(grid.points, 2), bs.nao, ext._host_basis(bs), blocks, tau)
        @test length(orbitals) >= 3
        # Blocks are stored from the first on, as many as the limit holds.
        room(k) = sum(orbitals[1:k])
        stored(bytes) = ext._stored_blocks(T, blocks, bytes)
        @test stored.([0, room(1) - 1, room(1), room(2) + 1, sum(orbitals), typemax(Int)]) == [0, 0, 1, 2, length(orbitals), length(orbitals)]
        E, V = evaluate(T, method, grid, bs, Matrix{T}(P))
        ws = workspace(T, method, grid, bs)
        job = ws.job
        host = DFT._device_host(DFT.XCPoints(grid), job.P, job.Pβ, job.workers[1].V, job.workers[1].Vβ)
        device(limit) = only(xc_device(backend, grid, bs, host; tau, max_points = 1000, device_memory_limit_bytes = limit))
        @test_throws "gpu: the exchange-correlation term needs $needed bytes of device memory, above device_memory_limit_bytes = $(needed - 1)" device(needed - 1)
        # No block stored, some and all: the numbers of the CPU, also in a second evaluation, which reads the same orbitals.
        for limit in (needed, needed + room(2), needed + sum(orbitals))
            push!(job.device, device(limit))
            for _ in 1:2
                Ed, Vd = evaluate(ws, Matrix{T}(P))
                @test abs(Ed - E) <= energy_bound(T) && maximum(abs, Vd .- V) <= potential_bound(T)
            end
            close(pop!(job.device))
        end
        close(ws)
    end
end

@testitem "gpu: density at the points of a block" tags = [:gpu] setup = [GPUBackend, DeviceXCCheck] begin
    using KernelAbstractions: synchronize
    using Random: Xoshiro
    (; Launch, _rows, DENSITY_SLICE) = DeviceXCCheck.ext
    # Fewer rows than a slice, a whole number of slices and a rest; one spin and the second of two, with the points at the end of the grid.
    for T in precisions, nφ in (1, DENSITY_SLICE, 3 * DENSITY_SLICE, 65), n in (1, 130), tau in (false, true), o in (0, 5)
        rng = Xoshiro(nφ + 1000n)
        m, layers = _rows(nφ), tau ? 4 : 1
        Φ, X = zeros(T, m, n, 4), zeros(T, m, n, layers)
        Φ[1:nφ, :, :] = randn(rng, T, nφ, n, 4)
        X[1:nφ, :, :] = randn(rng, T, nφ, n, layers)
        D = Launch.upload(backend, fill(T(7), o + 5, n + 3))
        S = Launch.buffer(backend, T, 5 * cld(m, DENSITY_SLICE) * n)
        Launch.point_density(backend, D, S, o, 3, m, n, tau, Launch.upload(backend, Φ), Launch.upload(backend, X))
        synchronize(backend)
        A = Array(D)
        # Only the rows of the spin and the columns of the block are written.
        @test all(==(T(7)), A[:, 1:3]) && all(==(T(7)), A[1:o, :])
        # The bound of a sum of `terms` products: `terms` eps times the sum of the absolute products. BigFloat is exact to that.
        for p in 1:n
            x = BigFloat.(X[:, p, :])
            products = [BigFloat.(Φ[:, p, 1]) .* x[:, 1], (2 .* BigFloat.(Φ[:, p, k]) .* x[:, 1] for k in 2:4)..., tau ? vec(BigFloat.(Φ[:, p, 2:4]) .* x[:, 2:4]) ./ 2 : zeros(BigFloat, 1)]
            @test all(k -> abs(A[o + k, 3 + p] - sum(products[k])) <= length(products[k]) * eps(T) * sum(abs, products[k]), 1:5)
        end
    end
end

@testitem "gpu: tile product" tags = [:gpu] setup = [GPUBackend, DeviceXCCheck] begin
    using KernelAbstractions: synchronize
    using Random: Xoshiro
    ext = DeviceXCCheck.ext
    for T in precisions, nφ in (1, 2, 3, 65, 66), n in (1, 63, 64, 65, 5000)
        rng = Xoshiro(nφ + 1000n)
        m = ext._rows(nφ)
        # The rows after `nφ` are zero, as in a block.
        Φ, B = zeros(T, m, n), zeros(T, m, n)
        Φ[1:nφ, :] = randn(rng, T, nφ, n)
        B[1:nφ, :] = randn(rng, T, nφ, n)
        M = ext.Launch.buffer(backend, T, m^2)
        S = ext.Launch.buffer(backend, T, m^2 * ext.SLICES)
        ext.Launch.tile_product(backend, ext.Launch.front(M, (m, m)), S, ext.Launch.upload(backend, Φ), ext.Launch.upload(backend, B))
        synchronize(backend)
        # The bound of a sum of n products, (b): n eps times the sum of the absolute products. The reference in BigFloat
        # is exact to that.
        exact = Float64.(BigFloat.(Φ) * BigFloat.(B)')
        @test all(abs.(Array(ext.Launch.front(M, (m, m))) .- exact) .<= n * eps(T) .* (abs.(Φ) * abs.(B)'))
    end
end

@testitem "gpu: xc blocks" tags = [:gpu] setup = [GPUBackend, DeviceXCCheck, Fixtures] begin
    using QuantumEngine: build_basis
    using QuantumEngine.DFT: DFT, MolecularGrid, build_grid, grid_level_spec, xc_device
    using .DeviceXCCheck: total_density, rhf, evaluate, workspace, energy_bound, potential_bound
    # Three blocks: 100 points with two shells, 100 that no shell reaches, and a single one with all shells.
    mol = Fixtures.water()
    P = total_density(rhf(mol))
    for T in precisions, method in (:pbe, :tpss)
        bs = build_basis(mol, "6-31g", T)
        g = build_grid(mol, bs, grid_level_spec(0), T)
        lists = [[1, 3], Int[], collect(eachindex(bs.shells))]
        grid = MolecularGrid{T}(g.points[:, 1:201], g.weights[1:201], ones(Int, 201), [1:100, 101:200, 201:201], lists, 100)
        E, V = evaluate(T, method, grid, bs, Matrix{T}(P))
        ws = workspace(T, method, grid, bs)
        job = ws.job
        host = DFT._device_host(DFT.XCPoints(grid), job.P, job.Pβ, job.workers[1].V, job.workers[1].Vβ)
        append!(job.device, xc_device(backend, grid, bs, host; tau = method === :tpss, max_points = 100))
        Ed, Vd = evaluate(ws, Matrix{T}(P))
        close(ws)
        @test all(iszero, view(host[3], :, 101:200))
        @test abs(Ed - E) <= energy_bound(T) && maximum(abs, Vd .- V) <= potential_bound(T)
    end
end
