# Devices whose work runs on the host, in place of those of `QuantumEngineGPUExt`, and the backend that makes them. With them the core
# suite, which has no KernelAbstractions, runs every branch for a device.
@testmodule HostDevices begin
    using QuantumEngine.Integrals: Integrals, DeviceTask, RIContext, ri_coulomb!, ri_exchange!
    using QuantumEngine.DFT: DFT, AOBatch, MolecularGrid, XCPoints, XCWorkspace, _device_host, ao_gradient, ao_values, device_batches, evaluate_aos!, resolve_functional, xc_energy_potential!

    export HostBackend, FittedHostDevice, XCHostDevice, fitted_host_device, add_device!, evaluate_on_device

    # The work of a device with the context itself in place of the products on a device. It reads the upper triangle of the
    # density, since the device needs both.
    struct FittedHostDevice{C}
        ctx::C
    end
    function Integrals.device_work(job::FittedHostDevice, host::Vector{<:Matrix}, phase::Int)
        P, M, C = host
        if phase == Integrals._RI_COULOMB
            ri_coulomb!(M, job.ctx, transpose(P))
        else
            ri_exchange!(M, job.ctx, view(C, :, 1:Integrals._ri_orbitals(phase)))
        end
        return nothing
    end
    fitted_host_device(ctx) = Integrals.DeviceTask{Float64}(FittedHostDevice(ctx), Integrals._ri_device_host(Float64, ctx.eng.basis.nao, ctx.max_occupied))

    # The work of a device on the host, in dense products. The numbers at the points `bad` are
    # replaced: ρ by -1 (`:density`), of β alone (`:beta`), τ by -1 (`:tau`), or all of them by NaN (`:nan`). With the point 0 the potential throws, and with -1 `xc_device` refuses.
    struct XCHostDevice{G, B}
        grid::G
        bs::B
        bad::Vector{Int}
        kind::Symbol
    end
    function Integrals.device_work(job::XCHostDevice, host::Vector{Matrix{T}}, phase::Int) where {T}
        0 in job.bad && phase > 2 && throw(DomainError(0, "the device fails"))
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

    # Give `ws` an `XCHostDevice` on `grid`.
    function add_device!(ws, grid::MolecularGrid{T}, bs; bad = Int[], kind = :density) where {T}
        job, w = ws.job, ws.job.workers[1]
        push!(job.device, DeviceTask{T}(XCHostDevice(grid, bs, bad, kind), _device_host(XCPoints(grid), job.P, job.Pβ, w.V, w.Vβ)))
        return ws
    end

    # E_xc, the potentials for one or two density matrices and the number of batches evaluated on the host, with an `XCHostDevice`.
    function evaluate_on_device(method, grid::MolecularGrid{T}, bs, Ps...; nworkers = 1, bad = Int[], kind = :density) where {T}
        ws = XCWorkspace{T}(resolve_functional(Val(method), T), grid, bs; nworkers)
        try
            add_device!(ws, grid, bs; bad, kind)
            Vs = map(P -> fill(T(NaN), size(P)), Ps)
            E = xc_energy_potential!(Vs..., ws, Ps...)
            return E, Vs, first(device_batches(ws))
        finally
            close(ws)
        end
    end

    # A backend whose devices are the two above; the memory limit 1 is refused. The numbers at the grid points `bad` are replaced as above.
    struct HostBackend
        bad::Vector{Int}
    end
    HostBackend() = HostBackend(Int[])
    refuse(limit) = limit == 1 && throw(ArgumentError("no room on the device"))
    Integrals.check_device(::HostBackend, ::Type{<:AbstractFloat}) = nothing
    function Integrals.ri_device(::HostBackend, ctx::RIContext{Float64}; device_memory_limit_bytes::Int = 2)
        refuse(device_memory_limit_bytes)
        return [fitted_host_device(ctx)]
    end
    function DFT.xc_device(b::HostBackend, grid::MolecularGrid{T}, bs::DFT.BasisSet, host::Vector{Matrix{T}}; tau::Bool = false, device_memory_limit_bytes::Int = 2) where {T <: AbstractFloat}
        refuse(device_memory_limit_bytes)
        -1 in b.bad && throw(ArgumentError("no second device"))
        return [DeviceTask{T}(XCHostDevice(grid, bs, b.bad, :density), host)]
    end
end
