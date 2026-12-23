# One kernel, one matrix product and the two copies, run by a device task. The module is built like `Launch` of the
# extension: it declares `:typestable` alone, and its work per item is a function of its own.
@testmodule LaunchProbe begin
    using KernelAbstractions: KernelAbstractions, @Const, @index, @kernel, CPU
    using LinearAlgebra: mul!
    using QuantumEngine.Integrals: Integrals, DeviceTask, run_device!
    using StrictMode: @strict_function, @strict_policy

    struct Job{B, M}
        backend::B
        X::M
        Y::M
        C::M
    end
    Job(backend, ::Type{T}, n) where {T} = Job(backend, (KernelAbstractions.zeros(backend, T, n, n) for _ in 1:3)...)

    @inline function scale_item!(Y, X, a, i, j)
        Y[i, j] = a * X[i, j]
        return nothing
    end
    @kernel function scale_kernel!(Y, a, @Const(X))
        i, j = @index(Global, NTuple)
        scale_item!(Y, X, a, i, j)
    end

    const UP, KERNEL, PRODUCT, DOWN, ALL = 1, 2, 3, 4, 5
    function Integrals.device_work(job::Job{B, M}, host::Vector{Matrix{T}}, phase::Int) where {B, M, T}
        phase in (UP, ALL) && copyto!(job.X, host[1])
        phase in (KERNEL, ALL) && scale_kernel!(job.backend)(job.Y, T(2), job.X; ndrange = size(job.X))
        phase in (PRODUCT, ALL) && mul!(job.C, job.Y, job.X)
        phase in (DOWN, ALL) && copyto!(host[2], job.C)
        KernelAbstractions.synchronize(job.backend)
        return nothing
    end

    # The bytes allocated by any thread during one call, the fewest of `n`.
    posted_bytes(d, phase, n) = minimum(_ -> (@allocated run_device!(d, phase)), 1:n)

    const HostJob{T} = Job{CPU, Matrix{T}}
    @strict_function guarantees = (:typestable,) signatures = [
        (HostJob{Float64}, Vector{Matrix{Float64}}, Int), (HostJob{Float32}, Vector{Matrix{Float32}}, Int),
    ] Integrals.device_work
    @strict_policy (:typestable,)
end

@testitem "gpu: launch in a device task" tags = [:gpu] setup = [GPUBackend, LaunchProbe] begin
    using LinearAlgebra: norm
    using QuantumEngine.Integrals: DeviceTask, run_device!
    using .LaunchProbe: Job, posted_bytes, UP, KERNEL, PRODUCT, DOWN, ALL
    for T in precisions
        n = 32
        X = T[sin(3i + 5j) for i in 1:n, j in 1:n]
        host = [X, zeros(T, n, n)]
        d = DeviceTask{T}(Job(backend, T, n), host)
        run_device!(d, ALL)
        @test norm(host[2] - 2 * X * X) <= 8 * n * eps(T) * norm(X)^2
        # Seen in the log, not gated: the bytes belong to KernelAbstractions and to the package of the backend.
        for (name, phase) in (("copy up", UP), ("kernel", KERNEL), ("product", PRODUCT), ("copy down", DOWN), ("all", ALL))
            println("host bytes per call, ", T, ", ", name, ": ", posted_bytes(d, phase, 5))
        end
        close(d)
    end
end

@testitem "gpu: strict scan" tags = [:gpu] setup = [GPUBackend, LaunchProbe, Fixtures, FittedDevice] begin
    using KernelAbstractions: synchronize
    using QuantumEngine: build_basis
    using QuantumEngine.Basis: BasisSet
    using QuantumEngine.DFT: MolecularGrid, build_grid, grid_level_spec, xc_device
    using QuantumEngine.Errors: NotImplemented
    using QuantumEngine.Integrals: DeviceTask, ri_device, run_device!
    using .LaunchProbe: LaunchProbe, Job, scale_item!, ALL
    using StrictMode, StrictModeTest
    ext = Base.get_extension(QuantumEngine, :QuantumEngineGPUExt)
    T = first(precisions)
    d = DeviceTask{T}(Job(backend, T, 4), [ones(T, 4, 4), zeros(T, 4, 4)])
    run_device!(d, ALL)
    close(d)
    mol = Fixtures.h2()
    bs = build_basis(mol, "sto-3g", Float32)
    grid = build_grid(mol, bs, grid_level_spec(0), Float32)
    @test_throws NotImplemented xc_device(backend, grid, bs)
    db = ext.DeviceBasis(backend, bs)
    blocks = ext.DeviceBlocks(backend, grid, bs; max_points = 1000)
    Φ = ext.Launch.buffer(backend, Float32, blocks.max_nφ * blocks.max_n)
    points = ext.Launch.upload(backend, grid.points)
    GC.@preserve db Φ blocks points begin
        ext.Launch.device_aos(db, Φ, blocks, 1, points, 0)
        synchronize(backend)
    end
    for S in precisions
        fitted = only(ri_device(backend, context(hydrogen(), S; max_occupied = 1)))
        coulomb(fitted, ones(S, 2, 2))
        exchange(fitted, ones(S, 2, 1))
        close(fitted)
    end
    # Nothing fails, and each of the named functions was judged and passed.
    passes(fs, names) = all(f -> f.status !== :fail, fs) && names ⊆ [Symbol(f.func) for f in fs if f.status === :pass]
    # What touches a device is judged for `:typestable` in its own module, the rest of the extension for both guarantees.
    @test passes(audit(ext.Launch; sweep = true, guarantees = (:typestable,), dispatch_suggest = false), [:has_float64, :upload, :buffer, :front, :launch, :device_aos, :ri_task, :upload_tensor, :device_work, :device_coulomb, :device_exchange])
    @test passes(audit(LaunchProbe; sweep = true, guarantees = (:typestable,), dispatch_suggest = false), [:device_work])
    host_side = audit(ext; sweep = true, guarantees = (:typestable, :noboxing), dispatch_suggest = false)
    @test passes(host_side, [:_has_float64, :_check_precision, :_host_basis, :_host_blocks, :_shell_point!, :ri_device, :_ri_device_bytes, :_start_device])
    # The work per item is proven with host arrays.
    sigs = Any[(scale_item!, (Matrix{S}, Matrix{S}, S, Int, Int)) for S in (Float32, Float64)]
    append!(sigs, [(ext._shell_point!, Tuple(ext._ShellPoint{S}.parameters)) for S in (Float32, Float64)])
    append!(sigs, [(ext._reorder_item!, (Array{S, 3}, Array{S, 3}, Int, Int, Int)) for S in (Float32, Float64)])
    @test iszero(StrictMode.nfailures(test_signatures(sigs; guarantees = (:typestable, :noboxing, :noalloc))))
    # The host arrays are built once per device, so they may allocate.
    host = Any[]
    for S in (Float32, Float64)
        push!(host, (ext._host_basis, (BasisSet{S},)), (ext._host_blocks, (MolecularGrid{S}, BasisSet{S}, Int)), (ext._powers, (S, Int32)))
        push!(host, (ext._ri_device_bytes, (Type{S}, Int, Int, Int)))
    end
    @test iszero(StrictMode.nfailures(test_signatures(host; guarantees = (:typestable, :noboxing))))
    @test isempty(StrictMode.conversion_report(ext; from = Float32, to = Float64))
    @test isempty(StrictMode.conversion_report(ext.Launch; from = Float32, to = Float64))
end
