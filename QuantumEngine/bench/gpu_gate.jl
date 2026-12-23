# The kernels and whole SCF runs of a device against the CPU path of the same host.
#
#   julia -t 4 --project=QuantumEngine/bench QuantumEngine/bench/gpu_gate.jl prepare --densities DIR [--cells LIST]
#   julia -t 8 --project=QuantumEngine/bench QuantumEngine/bench/gpu_gate.jl cpu --densities DIR --workers 8 [--cells LIST]
#   GPU_BACKEND=AMDGPU julia -t 14 --project=QuantumEngine/bench/gpu/amdgpu QuantumEngine/bench/gpu_gate.jl device --densities DIR
#       [--cells LIST]
#
# `prepare` converges the density of every cell on the CPU and writes it to DIR as a checkpoint, unless a checkpoint of the same
# molecule and basis is there. `cpu` times the CPU path alone. `device` times the CPU path at 4 workers and the device in one warm
# process; the order of the arms rotates from round to round. BLAS has as many threads as workers for `ri_j` and `ri_k` and one for
# `vxc_rks` and `density_grid`. GPU_BACKEND is Metal, CUDA or AMDGPU.
#
# Further options: [--rounds 7] [--reps 3] [--precision Float64] [--device-limit 8000000000]
# [--blas 1+WORKERS] [--device-blas default] [--name NAME]. The result goes to `bench/results/<NAME>_<date>.json`, so two jobs of one day
# need two names. LIST has cells separated by commas:
#
#   vxc_rks/CASE/LEVEL[/POINTS+POINTS]   energy and potential of PBE on the grid of that level, 6-31G, with those block sizes
#   ri_j/CASE, ri_k/CASE                 fitted J and K of the density and the occupied orbitals, 6-31G with def2-universal-jkfit
#   density_grid/CASE/BASIS/BOHR         the density on the cube grid of that spacing
#   scf_dft/CASE/hybrid                  PBE with packed J and K, the exchange-correlation term on the device
#   scf_dft/CASE/gpu                     PBE with a fitted J, on the device like the exchange-correlation term (PBE forms no K)
#   scf_dft/CASE/jsplit                  B3LYP with fitted J and K on the device, and with J on the CPU and K on the device
#
# CASE is a geometry of `bench/oracle_cases` or the alkane `C<n>H<2n+2>` (`alkane`). The density of a kernel cell is that of PBE on the
# grid of level 1 with a fitted J, whatever the level of the cell. The `scf_dft` cells read no density and need `SCF.OnDevice`.
# `--blas` has the BLAS threads of their CPU arms, of which the faster one is the reference, and `--device-blas` those of their device
# arms, by default the number that Julia starts with.
#
# A row holds the median of the per-call times (Chairmarks), every sample, the speed-up of the device over the CPU path, the mean number
# of CPUs that each arm kept busy, the largest difference of the result, the device memory in use and the peak resident memory of the
# process so far. Every device keeps a waiting thread besides the workers, so Julia needs 4 threads and one per block size; at most 4
# compute at a time.
include(joinpath(@__DIR__, "common.jl"))

using QuantumEngine.SCF: SCF, run_scf, RestrictedReference, KohnSham, PackedJK, RIJ, RIJK, SADGuess, SCFOptions, compatible, read_checkpoint, write_checkpoint
using QuantumEngine.DFT: DFT, XCWorkspace, build_grid, grid_level_spec, resolve_functional, xc_device, xc_energy_potential!
using QuantumEngine.Integrals: Integrals, RIContext, ri_coulomb!, ri_device, ri_exchange!
using QuantumEngine.Analysis: cube_grid, evaluate_density
using QuantumEngine.IO: Logger, Normal

const MODE = isempty(ARGS) ? "" : first(ARGS)
MODE in ("prepare", "cpu", "device") || error("bench: the first argument is prepare, cpu or device, got \"$MODE\"")
const WORKERS = MODE == "device" ? 4 : parse(Int, getopt(ARGS, "workers", "4"))
const PRECISION = getopt(ARGS, "precision", "Float64") == "Float32" ? Float32 : Float64
const ROUNDS, REPS = parse(Int, getopt(ARGS, "rounds", "7")), parse(Int, getopt(ARGS, "reps", "3"))
const DEVICE_LIMIT = parse(Int, getopt(ARGS, "device-limit", "8000000000"))
const HOST_LIMIT = 8 * 10^9
# The BLAS threads of the arms of a whole SCF. A user who sets nothing gets the number that Julia starts with.
blas_list(s) = [n == "default" ? BLAS.get_num_threads() : parse(Int, n) for n in split(s, '+')]
const SCF_BLAS = blas_list(getopt(ARGS, "blas", "1+$WORKERS"))
const DEVICE_BLAS = blas_list(getopt(ARGS, "device-blas", "default"))
const DENSITIES = getopt(ARGS, "densities", nothing)
const CELLS = join(
    (
        "vxc_rks/water/1", "vxc_rks/benzene/1", "vxc_rks/benzene/3", "vxc_rks/tetraglycine/1", "vxc_rks/C32H66/1", "ri_j/water", "ri_k/water",
        "ri_j/benzene", "ri_k/benzene", "ri_j/tetraglycine", "ri_k/tetraglycine", "density_grid/water/6-31g/0.15",
        "density_grid/benzene/sto-3g/0.3", "density_grid/tetraglycine/6-31g/0.15",
    ), ',',
)

@static if MODE == "device"
    using KernelAbstractions: KernelAbstractions
    const BACKEND_NAME = get(ENV, "GPU_BACKEND", "")
    BACKEND_NAME in ("Metal", "CUDA", "AMDGPU") || error("bench: GPU_BACKEND must be Metal, CUDA or AMDGPU, got \"$BACKEND_NAME\"")
    @eval using $(Symbol(BACKEND_NAME))
    const VENDOR = getfield(@__MODULE__, Symbol(BACKEND_NAME))
    VENDOR.functional() || error("bench: $BACKEND_NAME is not functional on this machine")
    const BACKEND = BACKEND_NAME == "Metal" ? VENDOR.MetalBackend() : BACKEND_NAME == "CUDA" ? VENDOR.CUDABackend() : VENDOR.ROCBackend()
    const EXT = Base.get_extension(QuantumEngine, :QuantumEngineGPUExt)
    device_bytes() = Int(BACKEND_NAME == "Metal" ? VENDOR.device().currentAllocatedSize : VENDOR.used_memory())
    device_name() = BACKEND_NAME == "AMDGPU" ? VENDOR.HIP.name(VENDOR.device()) : BACKEND_NAME == "CUDA" ? VENDOR.name(VENDOR.device()) : String(VENDOR.device().name)
else
    device_bytes() = 0
    device_name() = nothing
end

function gate_molecule(case)
    m = match(r"^C(\d+)H(\d+)$", case)
    isnothing(m) && return case_molecule(case)
    n = parse(Int, m[1])
    parse(Int, m[2]) == 2n + 2 || throw(ArgumentError("bench: $case is no alkane"))
    return alkane(n)
end

density_file(case, basis) = joinpath(DENSITIES, "$(case)_$(basis)_pbe_level1.qchk")
pbe(T) = resolve_functional(Val(:pbe), T)
gate_options() = SCFOptions(energy_tol = 1.0e-8, max_iterations = 300, memory_limit_bytes = HOST_LIMIT, nworkers = WORKERS)

# The checkpoint of a case, converged first where it is missing. One of another molecule or basis is an error. The run starts from atomic
# densities: from the default guess the SCF of C32H66 diverges.
function prepare(case, basis)
    mol = gate_molecule(case)
    bs = build_basis(mol, basis)
    path = density_file(case, basis)
    if isfile(path)
        compatible(read_checkpoint(path, RestrictedReference(), Float64), mol, bs, RestrictedReference())
        return println(basename(path), " is there")
    end
    mkpath(DENSITIES)
    method = KohnSham(pbe(Float64), RIJ(build_basis(mol, "def2-universal-jkfit")); grid = grid_level_spec(1))
    BLAS.set_num_threads(WORKERS)
    t = @elapsed r = run_scf(RestrictedReference(), mol, bs, method; options = gate_options(), guess = SADGuess(), logger = Logger(stdout, devnull; verbosity = Normal))
    write_checkpoint(path, r, mol, bs)
    println(basename(path), ": ", bs.nao, " functions, ", r.iterations, " iterations, energy ", r.energy, ", ", round(t; digits = 1), " s, peak RSS ", Sys.maxrss() >> 20, " MiB")
    return flush(stdout)
end

# The molecule, the basis, the density and the occupied orbitals of a cell in the precision of the run.
function converged(case, basis)
    path = density_file(case, basis)
    isfile(path) || error("bench: $path is missing; run the mode prepare first")
    mol = gate_molecule(case)
    stored = read_checkpoint(path, RestrictedReference(), Float64)
    compatible(stored, mol, build_basis(mol, basis), RestrictedReference())
    guess = first(stored)
    C = only(guess.C)[:, only(guess.occ) .> 0]
    return (; mol, bs = build_basis(mol, basis, PRECISION), P = Matrix{PRECISION}(only(guess.P)), C = Matrix{PRECISION}(C))
end

med(x) = sorted_median(sort(x))
largest(a, b) = Float64(maximum(abs, a .- b))

# The samples of every arm, a pair of a name and a call, and the CPUs that it kept busy: `reps` calls per round, the order rotated from
# round to round. With `reps = 0` a call is timed once in a round, for calls of seconds that have run before.
function time_arms(arms; reps = REPS)
    ns = Dict(first(a) => Int[] for a in arms)
    busy, wall = Dict(first(a) => 0.0 for a in arms), Dict(first(a) => 0.0 for a in arms)
    for r in 1:ROUNDS, (name, call) in circshift(arms, r - 1)
        c = ccall(:clock, Clong, ())
        wall[name] += @elapsed iszero(reps) ? single_sample(round(Int, 1.0e9 * @elapsed call())) : time_calls(call, reps)
        # `clock` counts the microseconds of every thread of the process.
        busy[name] += (ccall(:clock, Clong, ()) - c) / 1.0e6
        append!(ns[name], LAST_SAMPLES)
    end
    return (; ns, cpus = Dict(name => busy[name] / wall[name] for name in keys(ns)))
end

# The row of the arm `name` against the arm `reference` of the CPU, with the facts and differences of its cell.
function result_row(cell, samples, name, reference = "cpu"; kw...)
    cpu, own = samples.ns[reference], samples.ns[name]
    return (;
        cell, arm = name, workers = WORKERS, precision = string(PRECISION), median_ns = med(own), cpu_median_ns = med(cpu), speedup = med(cpu) / med(own),
        cpus_busy = samples.cpus[name], cpu_path_cpus_busy = samples.cpus[reference], kw..., device_bytes = device_bytes(), peak_rss_bytes = Int(Sys.maxrss()), samples_ns = own, cpu_samples_ns = cpu,
    )
end

function time_vxc(cell, case, level, sizes = "4096")
    (; mol, bs, P) = converged(case, "6-31g")
    T = PRECISION
    BLAS.set_num_threads(1)
    grid = build_grid(mol, bs, grid_level_spec(parse(Int, level)), T; nworkers = WORKERS)
    ws = XCWorkspace{T}(pbe(T), grid, bs; nworkers = WORKERS)
    V, V0 = zeros(T, bs.nao, bs.nao), zeros(T, bs.nao, bs.nao)
    E0 = xc_energy_potential!(V0, ws, P)
    facts = (; nao = bs.nao, points = size(grid.points, 2), batches = length(grid.batches), blas_threads = 1)
    if MODE == "cpu"
        rows = [result_row(cell, time_arms(["cpu" => () -> xc_energy_potential!(V, ws, P)]), "cpu"; facts...)]
        close(ws)
        return rows
    end
    job = ws.job
    host = DFT._device_host(DFT.XCPoints(grid), job.P, job.Pβ, job.workers[1].V, job.workers[1].Vβ)
    points = parse.(Int, split(sizes, '+'))
    devices = [only(xc_device(BACKEND, grid, bs, host; max_points = s, device_memory_limit_bytes = DEVICE_LIMIT)) for s in points]
    # The CPU path is the workspace without a device.
    function evaluate(device...)
        empty!(job.device)
        append!(job.device, device)
        return xc_energy_potential!(V, ws, P)
    end
    samples = time_arms(Any["cpu" => () -> evaluate(); ["$s points" => () -> evaluate(d) for (s, d) in zip(points, devices)]])
    rows = map(points, devices) do s, d
        fill!(V, T(NaN))
        E = evaluate(d)
        differences = (;
            energy = Float64(E), cpu_energy = Float64(E0), energy_difference = Float64(abs(E - E0)), largest_difference = largest(V, V0), host_batches = Int(sum(w -> w.energy[2], job.workers)),
        )
        result_row(cell, samples, "$s points"; facts..., block_points = s, blocks = length(EXT._host_blocks(grid, bs, s).blocks), differences...)
    end
    empty!(job.device)
    foreach(close, devices)
    close(ws)
    return rows
end

function time_fitted(cell, case, exchange::Bool)
    (; mol, bs, P, C) = converged(case, "6-31g")
    BLAS.set_num_threads(WORKERS)
    aux = build_basis(mol, "def2-universal-jkfit", PRECISION)
    ctx = RIContext(bs, aux; max_occupied = size(C, 2), memory_limit_bytes = HOST_LIMIT)
    M, M0 = similar(P), similar(P)
    fitted!(M, x) = exchange ? ri_exchange!(M, x, C) : ri_coulomb!(M, x, P)
    fitted!(M0, ctx)
    facts = (; nao = bs.nao, naux = aux.nao, occupied = size(C, 2), blas_threads = WORKERS)
    arms = Any["cpu" => () -> fitted!(M, ctx)]
    MODE == "cpu" && return [result_row(cell, time_arms(arms), "cpu"; facts...)]
    device = only(ri_device(BACKEND, ctx; device_memory_limit_bytes = DEVICE_LIMIT))
    samples = time_arms(push!(arms, "device" => () -> fitted!(M, device)))
    fitted!(M, device)
    row = result_row(cell, samples, "device"; facts..., largest_difference = largest(M, M0), largest_entry = Float64(maximum(abs, M0)))
    close(device)
    return [row]
end

function time_density(cell, case, basis, spacing)
    (; mol, bs, P) = converged(case, basis)
    BLAS.set_num_threads(1)
    grid = cube_grid(mol; resolution = parse(Float64, spacing))
    density(; kw...) = only(evaluate_density((P,), bs, grid; nworkers = WORKERS, memory_limit_bytes = HOST_LIMIT, kw...).rho)
    facts = (; nao = bs.nao, points = length(grid), blas_threads = 1)
    arms = Any["cpu" => () -> density()]
    MODE == "cpu" && return [result_row(cell, time_arms(arms), "cpu"; facts...)]
    on_device() = density(; backend = BACKEND, device_memory_limit_bytes = DEVICE_LIMIT)
    samples = time_arms(push!(arms, "device" => on_device))
    return [result_row(cell, samples, "device"; facts..., largest_difference = largest(on_device(), density()))]
end

# Whole SCF runs with the builder and the guess, one per arm and round. The reference is the fastest arm of the CPU.
function time_scf(cell, case, offload)
    offload in ("hybrid", "gpu", "jsplit") || throw(ArgumentError("bench: a cell scf_dft ends in hybrid, gpu or jsplit, got $offload"))
    placement = Dict("hybrid" => "exchange-correlation; on the CPU: J", "gpu" => "exchange-correlation, J", "jsplit" => "exchange-correlation, J, K")
    results = Dict{String, Any}()
    # The arms for one molecule. Every arm sets its number of BLAS threads, and J goes to the device for auxiliary bases of at least
    # `DEVICE_J_MIN_AUX` functions.
    function arms_of(mol)
        bs = build_basis(mol, "6-31g")
        path = offload == "hybrid" ? PackedJK() : RIJK(build_basis(mol, "def2-universal-jkfit"))
        method = KohnSham(resolve_functional(Val(offload == "jsplit" ? :b3lyp : :pbe), Float64), path; grid = grid_level_spec(1))
        # The log of a run tells what the device computed, so an arm cannot time another setting than its own.
        function run(name, m, blas, on_device = nothing, min_aux = 0)
            log = IOBuffer()
            BLAS.set_num_threads(blas)
            SCF.DEVICE_J_MIN_AUX[] = min_aux
            r = try
                run_scf(RestrictedReference(), mol, bs, m; options = gate_options(), logger = Logger(devnull, log; verbosity = Normal))
            finally
                SCF.DEVICE_J_MIN_AUX[] = 0
            end
            lines = split(String(take!(log)), '\n')
            placed = filter(startswith("scf: on the device: "), lines)
            placed == (isnothing(on_device) ? [] : ["scf: on the device: $on_device"]) ||
                error("bench: the arm $name should have $on_device on the device, its log has $placed")
            return results[name] = (; r.energy, r.iterations, bs.nao, blas_threads = blas, host_batches = join(filter(contains("grid batches again"), lines)))
        end
        arms = Any["cpu, BLAS $n" => () -> run("cpu, BLAS $n", method, n) for n in SCF_BLAS]
        MODE == "cpu" && return arms
        on = SCF.OnDevice(method, BACKEND; offload_jk = offload != "hybrid", device_memory_limit_bytes = DEVICE_LIMIT)
        for n in DEVICE_BLAS
            push!(arms, "device, BLAS $n" => () -> run("device, BLAS $n", on, n, placement[offload]))
            offload == "jsplit" &&
                push!(arms, "J on the CPU, BLAS $n" => () -> run("J on the CPU, BLAS $n", on, n, "exchange-correlation, K; on the CPU: J", typemax(Int)))
        end
        return arms
    end
    # Runs of water compile every arm.
    foreach(a -> last(a)(), arms_of(gate_molecule("water")))
    arms = arms_of(gate_molecule(case))
    samples = time_arms(arms; reps = 0)
    reference = argmin(name -> med(samples.ns[name]), ["cpu, BLAS $n" for n in SCF_BLAS])
    return map(first.(arms)) do name
        r, r0 = results[name], results[reference]
        result_row(cell, samples, name, reference; r..., reference, cpu_iterations = r0.iterations, energy_difference = Float64(abs(r.energy - r0.energy)))
    end
end

function time_cell(cell)
    kernel, rest... = String.(split(cell, '/'))
    kernel == "vxc_rks" && return time_vxc(cell, rest...)
    kernel in ("ri_j", "ri_k") && return time_fitted(cell, rest..., kernel == "ri_k")
    kernel == "density_grid" && return time_density(cell, rest...)
    kernel == "scf_dft" && return time_scf(cell, rest...)
    throw(ArgumentError("bench: no kernel $kernel; the cells are vxc_rks, ri_j, ri_k, density_grid and scf_dft"))
end

function main()
    cells = String.(split(getopt(ARGS, "cells", CELLS), ','))
    if MODE == "prepare"
        needed = [(c[2], c[1] == "density_grid" ? c[3] : "6-31g") for c in split.(cells, '/') if c[1] != "scf_dft"]
        foreach(x -> prepare(x...), unique(needed))
        return println("bench: done")
    end
    rows = Any[]
    for cell in cells
        for r in time_cell(cell)
            push!(rows, r)
            println(cell, ", ", r.arm, ": ", r.median_ns / 1.0e6, " ms, CPU ", r.cpu_median_ns / 1.0e6, " ms, speed-up ", r.speedup)
            foreach(k -> haskey(r, k) && println("    ", k, " ", r[k]), (:reference, :cpus_busy, :cpu_path_cpus_busy, :energy, :cpu_energy, :energy_difference, :largest_difference, :host_batches, :iterations))
        end
        flush(stdout)
        # The arrays of a finished cell, on the device too, go before the next one is measured.
        GC.gc()
    end
    name = getopt(ARGS, "name", MODE == "cpu" ? "gpu_gate_cpu$WORKERS" : "gpu_gate_$(lowercase(BACKEND_NAME))")
    statistic = "median_ns: median of the per-call times pooled over rounds (Chairmarks)"
    path = write_results(name, (; run_meta()..., device = device_name(), workers = WORKERS, statistic, rows))
    println("wrote ", basename(path))
    return println("bench: done")
end

main()
