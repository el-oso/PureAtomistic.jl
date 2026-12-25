# The time of each part of one Kohn-Sham run (PBE, 6-31G, fitted J, grid of level 1, 4 workers) on the CPU and with a device. It needs six
# threads, GPU_BACKEND (CPU, Metal, CUDA or AMDGPU), the environment `bench/gpu/<backend>` with JSON added, and the arguments: the
# file of the result, the cases of `bench/oracle_cases` separated by commas, and `cpu` to leave the device out.

# Before the module, which uses the extension that KernelAbstractions loads.
const NAME = ENV["GPU_BACKEND"]
@eval using $(Symbol(NAME == "CPU" ? "KernelAbstractions" : NAME))
const BACKEND = NAME == "CPU" ? KernelAbstractions.CPU() : NAME == "Metal" ? Metal.MetalBackend() : NAME == "CUDA" ? CUDA.CUDABackend() : AMDGPU.ROCBackend()

module GPUParts

    using JSON: JSON
    using LinearAlgebra: BLAS
    using PureXC: PureXC
    using QuantumEngine: Molecule, QuantumEngine, build_basis
    using QuantumEngine.DFT: build_grid, grid_level_spec, resolve_functional, xc_energy_potential!
    using QuantumEngine.Integrals: Integrals, RIContext
    using QuantumEngine.IO: read_xyz
    using QuantumEngine.SCF: SCF, KohnSham, OnDevice, RIJK, RestrictedReference, SCFOptions, SCFState, fock!, scf_step!
    using StrictMode: @strict_policy

    const LAUNCH = Base.get_extension(QuantumEngine, :QuantumEngineGPUExt).Launch
    const LOG = Dict{String, Vector{Float64}}()
    const PACKAGE_WORLD = Base.get_world_counter()

    case_molecule(case) = (path = joinpath(@__DIR__, "oracle_cases", "$case.xyz"); Molecule(only(open(io -> read_xyz(io; source = path), path)).atoms))
    middle(x) = sort(x)[cld(length(x), 2)]
    note(key, t) = (push!(get!(LOG, key, Float64[]), t); nothing)

    # The work on the device, timed around the method of the package.
    package_work(dev, host, phase) = @elapsed Base.invoke_in_world(PACKAGE_WORLD, Integrals.device_work, dev, host, phase)
    Integrals.device_work(dev::LAUNCH.DeviceXC{T}, host::Vector{Matrix{T}}, phase::Int) where {T} =
        note(phase <= 2 ? "xc: density at the points, device" : "xc: potential matrix, device", package_work(dev, host, phase))
    Integrals.device_work(dev::LAUNCH.DeviceRI{T}, host::Vector{Matrix{T}}, phase::Int) where {T} =
        note("J, device", package_work(dev, host, phase))

    function repeated(f, n = 9)
        f()
        return middle([(@elapsed f()) for _ in 1:n])
    end

    evaluate_parts(outs, f, xs) = (
        Threads.@sync for i in eachindex(outs, xs)
            Threads.@spawn PureXC.xc_evaluate!(outs[i], f, Val(1), xs[i]...)
        end
    )
    # PBE with its potential at `n` points in four tasks on the CPU.
    function functional_time(n)
        f = PureXC.pbe(Float64)
        ρ = [0.01 + 2 * mod(0.618 * i, 1) for i in 1:n]
        xs = [(ρ[p], 0.3 .* ρ[p] .^ 2) for p in Iterators.partition(1:n, cld(n, 4))]
        outs = [PureXC.xc_outputs(f, Val(1), x...) for x in xs]
        return repeated(() -> evaluate_parts(outs, f, xs))
    end

    function iterations(st)
        steps, dE = Float64[], Inf
        while length(steps) < 100 && abs(dE) >= 1.0e-8
            t = @elapsed record = scf_step!(st)
            push!(steps, t)
            length(steps) > 1 && (dE = record.dE)
        end
        return steps
    end

    function run_parts(case, backend)
        BLAS.set_num_threads(1)
        SCF.DEVICE_J_MIN_AUX[] = 0
        row = Dict{String, Any}("case" => case, "arm" => isnothing(backend) ? "CPU" : "device")
        mol = case_molecule(case)
        row["setup: basis sets"] = @elapsed (bs = build_basis(mol, "6-31g"); aux = build_basis(mol, "def2-universal-jkfit"))
        ks = KohnSham(resolve_functional(Val(:pbe), Float64), RIJK(aux); grid = grid_level_spec(1))
        method = isnothing(backend) ? ks : OnDevice(ks, backend; device_memory_limit_bytes = 8 * 10^9)
        options = SCFOptions(energy_tol = 1.0e-8, max_iterations = 300, memory_limit_bytes = 8 * 10^9, nworkers = 4)
        row["setup: grid"] = @elapsed grid = build_grid(mol, bs, grid_level_spec(1), Float64; nworkers = 4)
        row["setup: three-center integrals and metric"] = @elapsed RIContext(bs, aux; max_occupied = QuantumEngine.nalpha(mol), memory_limit_bytes = 8 * 10^9, nworkers = 4)
        row["setup: one-electron integrals"] = @elapsed SCF._one_electron(bs, mol, nothing, nothing, Integrals.boys!, options)
        row["setup: everything but the basis sets"] = @elapsed st = SCFState(RestrictedReference(), mol, bs, method; options)
        try
            empty!(LOG)
            steps = iterations(st)
            row["iterations"], row["all iterations"], row["one iteration"], row["energy"] = length(steps), sum(steps), middle(steps), st.energy_old
            foreach(((key, t),) -> (row["iteration: $key"] = middle(t)), collect(LOG))
            b = st.builder
            row["iteration: Fock build"] = repeated(() -> fock!(st.F, b, st.P, st.C, st.occ))
            row["iteration: xc"] = repeated(() -> xc_energy_potential!(b.xc.V[1], b.xc.ws, st.P[1]))
            row["iteration: J"] = repeated(() -> SCF._two_electron!(b.hf, Val(1), st.C, st.occ, false))
            C, ε, F = copy(st.C[1]), copy(st.ε[1]), copy(st.F[1])
            row["iteration: diagonalization"] = repeated(() -> SCF.roothaan!(C, ε, F, st.X, st.ws))
            row["points"], row["nao"], row["naux"] = size(grid.points, 2), bs.nao, aux.nao
            row["iteration: functional alone, 4 tasks on the CPU"] = functional_time(size(grid.points, 2))
        finally
            close(st)
        end
        return row
    end

    function main(backends, path, cases)
        rows = Any[]
        # Runs of water compile both arms.
        foreach(b -> run_parts("water", b), backends)
        for case in cases, b in backends
            push!(rows, run_parts(case, b))
            foreach(println, sort!(collect(rows[end]); by = first))
            println()
            flush(stdout)
            open(io -> JSON.json(io, rows), path, "w")
        end
        return nothing
    end

    @strict_policy (:typestable, :noboxing)

end

GPUParts.main(get(ARGS, 3, "") == "cpu" ? (nothing,) : (nothing, BACKEND), ARGS[1], split(ARGS[2], ','))
