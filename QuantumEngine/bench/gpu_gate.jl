# The exchange-correlation energy and potential on a device against the CPU path at 4 threads.
#
#   GPU_BACKEND=AMDGPU julia -t 14 --project=QuantumEngine/bench/gpu/amdgpu QuantumEngine/bench/gpu_gate.jl \
#       [--cells benzene:2048+4096+8192+16384,tetraglycine:4096+8192+16384] [--method pbe] [--grid-level 1] [--rounds 7]
#       [--reps 3] [--parts-rounds 7] [--precision Float64] [--name gpu_gate_amdgpu]
#
# GPU_BACKEND is Metal, CUDA or AMDGPU. A cell is a case of `bench/oracle_cases` in 6-31G and the block sizes, in points, that
# the device is timed with. Input: the density of the converged Kohn-Sham SCF of the same method and grid on the CPU, untimed.
#
# One process holds every arm of a cell: the CPU path and one device per block size, all with the same 4 workers, one BLAS
# thread. The order of the arms rotates from round to round. Each device keeps a waiting thread besides the workers, so Julia
# needs 4 threads and one per block size and more for the parts; at most 4 compute at a time.
#
# A row gives the median of the per-call times (Chairmarks), every sample, the speed-up of the device over the CPU path and the
# differences of the energy and the potential. The parts of a device evaluation are timed by themselves, each over all blocks
# and synchronized once at its end, with one hand-off to the device task, so their sum is not exactly the whole. The row holds the device
# memory in use after the runs of its cell, with a device of every block size alive, and the peak resident memory of the process so far.
include(joinpath(@__DIR__, "common.jl"))

using QuantumEngine.SCF: run_scf, RestrictedReference, KohnSham, PackedJK, SCFOptions
using QuantumEngine.DFT: DFT, XCWorkspace, build_grid, grid_level_spec, resolve_functional, xc_device, xc_energy_potential!
using QuantumEngine.Integrals: Integrals, DeviceTask, run_chunks!, run_device!
using KernelAbstractions: KernelAbstractions

const BACKEND_NAME = get(ENV, "GPU_BACKEND", "")
BACKEND_NAME in ("Metal", "CUDA", "AMDGPU") || error("bench: GPU_BACKEND must be Metal, CUDA or AMDGPU, got \"$BACKEND_NAME\"")
@eval using $(Symbol(BACKEND_NAME))
const VENDOR = getfield(@__MODULE__, Symbol(BACKEND_NAME))
VENDOR.functional() || error("bench: $BACKEND_NAME is not functional on this machine")
const BACKEND = BACKEND_NAME == "Metal" ? VENDOR.MetalBackend() : BACKEND_NAME == "CUDA" ? VENDOR.CUDABackend() : VENDOR.ROCBackend()
device_bytes() = Int(BACKEND_NAME == "Metal" ? VENDOR.device().currentAllocatedSize : VENDOR.used_memory())
const EXT = Base.get_extension(QuantumEngine, :QuantumEngineGPUExt)
const WORKERS = 4

# The parts of one evaluation with a closed-shell density and without τ, one phase each. The module is built like `Launch` of the
# extension: it launches kernels, so it declares `:typestable` alone.
module DeviceParts
    using KernelAbstractions: synchronize
    using LinearAlgebra: mul!
    using QuantumEngine: QuantumEngine
    using QuantumEngine.Integrals: Integrals
    using StrictMode: @strict_policy
    const EXT = Base.get_extension(QuantumEngine, :QuantumEngineGPUExt)
    using .EXT: DeviceXC, Launch, _rows

    const PARTS = ("hand-off", "orbitals, one of two passes", "gather", "first product", "densities", "B", "second product", "scatter", "clear and copies")

    struct Parts{D <: DeviceXC}
        dev::D
    end

    function Integrals.device_work(parts::Parts, host::Vector{Matrix{T}}, phase::Int) where {T}
        phase == 1 && return nothing
        dev = parts.dev
        npts = size(dev.points, 2)
        D, C = Launch.front(dev.D, (5, npts)), Launch.front(dev.C, (5, npts))
        if phase == 9
            copyto!(dev.P, host[1])
            copyto!(host[3], D)
            copyto!(C, host[5])
            fill!(dev.V, zero(T))
            copyto!(host[7], dev.V)
        else
            for (ib, b) in enumerate(dev.blocks.blocks)
                m = _rows(b.nφ)
                Φ, X, B = Launch.front(dev.Φ, (m, b.n, 4)), Launch.front(dev.X, (m, b.n, 1)), Launch.front(dev.B, (m, b.n, 1))
                Pb, M = Launch.front(dev.Pb, (m, m)), Launch.front(dev.M, (m, m))
                if phase == 2
                    Launch.device_aos(dev.basis, dev.Φ, dev.blocks, ib, dev.points, 1, m)
                elseif phase == 3
                    Launch.launch(Launch.gather_kernel!, dev.backend, (m, m), Pb, b.i0, b.nφ, dev.P, dev.blocks.idx)
                elseif phase == 4
                    mul!(Launch.front(dev.X, (m, b.n)), Pb, Launch.front(dev.Φ, (m, b.n)))
                elseif phase == 5
                    Launch.launch(Launch.density_kernel!, dev.backend, (b.n,), D, 0, b.p0, m, false, Φ, X)
                elseif phase == 6
                    Launch.launch(Launch.b_kernel!, dev.backend, (m, b.n), B, 0, b.p0, false, Φ, C)
                elseif phase == 7
                    Launch.tile_product(dev.backend, M, dev.S, Launch.front(dev.Φ, (m, b.n)), Launch.front(dev.B, (m, b.n)))
                else
                    Launch.launch(Launch.scatter_kernel!, dev.backend, (b.nφ, b.nφ), dev.V, b.i0, M, dev.blocks.idx)
                end
            end
        end
        synchronize(dev.backend)
        return nothing
    end

    @strict_policy (:typestable,)
end
using .DeviceParts: Parts, PARTS

# A device for the parts, over the host matrices of the workspace.
function parts_device(::Type{T}, grid, bs, host, max_points) where {T}
    h, b = EXT._host_basis(bs), EXT._host_blocks(grid, bs, max_points)
    made = Ref{Any}()
    wait(Threads.@spawn made[] = EXT.Launch.device_xc(BACKEND, h, b, grid.points, bs.nao, false))
    return DeviceTask{T}(Parts(made[]), host)
end

function run_cell(case, sizes, args)
    T = getopt(args, "precision", "Float64") == "Float32" ? Float32 : Float64
    method, level = getopt(args, "method", "pbe"), parse(Int, getopt(args, "grid-level", "1"))
    rounds, reps = parse(Int, getopt(args, "rounds", "7")), parse(Int, getopt(args, "reps", "3"))
    parts_rounds = parse(Int, getopt(args, "parts-rounds", "7"))
    mol = case_molecule(case)
    t = time()
    ks = run_scf(
        RestrictedReference(), mol, build_basis(mol, "6-31g"),
        KohnSham(resolve_functional(Val(Symbol(method)), Float64), PackedJK(); grid = grid_level_spec(level)); options = SCFOptions(energy_tol = 1.0e-8, max_iterations = 300, memory_limit_bytes = 2 * 10^9, nworkers = WORKERS),
    )
    println(stderr, case, ": the SCF took ", round(time() - t; digits = 1), " s")
    bs = build_basis(mol, "6-31g", T)
    grid = build_grid(mol, bs, grid_level_spec(level), T; nworkers = WORKERS)
    P = Matrix{T}(only(ks.density))
    ws = XCWorkspace{T}(resolve_functional(Val(Symbol(method)), T), grid, bs; nworkers = WORKERS)
    job = ws.job
    host = DFT._device_host(DFT.XCPoints(grid), job.P, job.Pβ, job.workers[1].V, job.workers[1].Vβ)
    # The arms: the CPU path is the workspace without a device.
    arms = Any[(0, DeviceTask{T}[])]
    for s in sizes
        push!(arms, (s, xc_device(BACKEND, grid, bs, host; max_points = s)))
    end
    V, V0 = zeros(T, bs.nao, bs.nao), zeros(T, bs.nao, bs.nao)
    E0 = xc_energy_potential!(V0, ws, P)
    function use(device)
        empty!(job.device)
        append!(job.device, device)
        return ws
    end
    samples = Dict(s => Int[] for (s, _) in arms)
    errors = Dict{Int, NTuple{2, Float64}}()
    for r in 1:rounds, (s, device) in circshift(arms, r - 1)
        use(device)
        errors[s] = (Float64(abs(xc_energy_potential!(V, ws, P) - E0)), Float64(maximum(abs, V .- V0)))
        time_calls(() -> xc_energy_potential!(V, ws, P), reps)
        append!(samples[s], LAST_SAMPLES)
    end
    med(x) = sorted_median(sort(x))
    cpu = med(samples[0])
    rows = map(sizes) do s
        d = only(last(arms[findfirst(a -> first(a) == s, arms)]))
        use((d,))
        phases = [Int[] for _ in 1:(length(PARTS) + 3)]
        p = parts_device(T, grid, bs, host, s)
        # The parts work on what the evaluation left in the buffers of `p`, so each runs once in order before it is timed.
        foreach(k -> run_device!(p, k), (9, 2, 3, 4, 5, 6, 7, 8))
        calls = Any[() -> run_device!(p, k) for k in eachindex(PARTS)]
        push!(calls, () -> run_chunks!(ws.pool, job, 1, WORKERS), () -> run_device!(d, DFT.XC_DENSITY), () -> run_device!(d, DFT.XC_POTENTIAL))
        xc_energy_potential!(V, ws, P)
        for _ in 1:parts_rounds, k in eachindex(calls)
            # The device densities of the workspace, which the parts overwrite, for the functional.
            k > length(PARTS) && xc_energy_potential!(V, ws, P)
            time_calls(calls[k], 1)
            append!(phases[k], LAST_SAMPLES)
        end
        close(p)
        names = (PARTS..., "functional", "density pass", "potential pass")
        (
            case, method, grid_level = level, precision = string(T), nao = bs.nao, points = size(grid.points, 2), block_points = s,
            blocks = length(EXT._host_blocks(grid, bs, s).blocks), median_ns = med(samples[s]), cpu_median_ns = cpu, speedup = cpu / med(samples[s]),
            energy_difference = errors[s][1], potential_difference = errors[s][2],
            host_batches = Int(sum(w -> w.energy[2], job.workers)), batches = length(grid.batches),
            parts = [(part = n, median_ns = med(x), samples_ns = x) for (n, x) in zip(names, phases)],
            device_bytes_all_sizes = device_bytes(), peak_rss_bytes = Int(Sys.maxrss()),
            samples_ns = samples[s], cpu_samples_ns = samples[0],
        )
    end
    use(())
    foreach(a -> foreach(close, last(a)), arms)
    close(ws)
    return rows
end

function main(args)
    BLAS.set_num_threads(1)
    rows = Any[]
    for cell in split(getopt(args, "cells", "benzene:2048+4096+8192+16384,tetraglycine:4096+8192+16384"), ',')
        case, sizes = split(cell, ':')
        append!(rows, run_cell(String(case), parse.(Int, split(sizes, '+')), args))
        for r in rows
            r.case == case || continue
            println(case, ", ", r.block_points, " points: ", r.median_ns / 1.0e6, " ms, CPU ", r.cpu_median_ns / 1.0e6, " ms, speed-up ", r.speedup, ", errors ", r.energy_difference, " ", r.potential_difference)
            foreach(p -> println("    ", rpad(p.part, 30), p.median_ns / 1.0e6), r.parts)
        end
    end
    device = BACKEND_NAME == "AMDGPU" ? VENDOR.HIP.name(VENDOR.device()) : BACKEND_NAME == "CUDA" ? VENDOR.name(VENDOR.device()) : String(VENDOR.device().name)
    path = write_results(
        getopt(args, "name", "gpu_gate_$(lowercase(BACKEND_NAME))"),
        (; run_meta()..., device, basis = "6-31g", workers = WORKERS, statistic = "median_ns: median of the per-call times pooled over rounds (Chairmarks)", rows),
    )
    return println("wrote ", basename(path))
end

main(ARGS)
