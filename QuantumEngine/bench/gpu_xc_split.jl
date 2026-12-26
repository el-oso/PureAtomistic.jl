# The exchange-correlation term of one closed-shell PBE step on a device, split into its parts: 6-31G, Float64, grid of level 1, at the
# density of a converged run. A part runs over all blocks of the grid and is waited for at its end; `launch` is the time before the wait.
#
#   GPU_BACKEND=CUDA julia -t 6 --project=QuantumEngine/bench/gpu/cuda QuantumEngine/bench/gpu_xc_split.jl FILE CASES
#
# FILE receives one line per case, part and call (tab-separated, times in seconds), CASES are names of `bench/oracle_cases` separated by commas.
# GPU_BACKEND is CPU, Metal, CUDA or AMDGPU.

const NAME = ENV["GPU_BACKEND"]
@eval using $(Symbol(NAME == "CPU" ? "KernelAbstractions" : NAME))
const BACKEND = NAME == "CPU" ? KernelAbstractions.CPU() : NAME == "Metal" ? Metal.MetalBackend() : NAME == "CUDA" ? CUDA.CUDABackend() : AMDGPU.ROCBackend()

module XCSplit

    using KernelAbstractions: synchronize
    using LinearAlgebra: BLAS, mul!
    using QuantumEngine: Molecule, QuantumEngine, build_basis
    using QuantumEngine.DFT: DFT, XCPoints, build_grid, grid_level_spec, resolve_functional, xc_energy_potential!
    using QuantumEngine.IO: read_xyz
    using QuantumEngine.SCF: SCF, KohnSham, OnDevice, RIJK, RestrictedReference, SCFOptions, SCFState, scf_step!
    using StrictMode: @strict_policy

    const EXT = Base.get_extension(QuantumEngine, :QuantumEngineGPUExt)
    const LAUNCH = EXT.Launch
    using .LAUNCH: device_aos, front, launch, point_density, tile_product

    case_molecule(case) = (path = joinpath(@__DIR__, "oracle_cases", "$case.xyz"); Molecule(only(open(io -> read_xyz(io; source = path), path)).atoms))
    middle(x) = sort(x)[cld(length(x), 2)]

    # Every part launches its kernels for each block, in the arguments of `device_density` and `device_potential`.
    each_block(f::F, dev) where {F} = (foreach(((ib, b),) -> f(ib, b, EXT._rows(b.nφ)), enumerate(dev.blocks.blocks)); nothing)
    orbitals(dev) = each_block((ib, b, m) -> device_aos(dev.basis, dev.Φ, dev.blocks, ib, dev.points, 1, m), dev)
    gather(dev) = each_block((ib, b, m) -> launch(LAUNCH.gather_kernel!, dev.backend, (m, m), front(dev.Pb, (m, m)), b.i0, b.nφ, dev.P, dev.blocks.idx), dev)
    product(dev) = each_block((ib, b, m) -> mul!(front(dev.X, (m, b.n)), front(dev.Pb, (m, m)), front(dev.Φ, (m, b.n))), dev)
    density(dev) = each_block(
        (ib, b, m) -> point_density(
            dev.backend, front(dev.D, (5, size(dev.points, 2))), dev.S, 0, b.p0, m, b.n, false, front(dev.Φ, (m, b.n, 4)), front(dev.X, (m, b.n, 1)),
        ), dev,
    )
    derivative(dev) = each_block(
        (ib, b, m) -> launch(LAUNCH.b_kernel!, dev.backend, (m, b.n), front(dev.B, (m, b.n, 1)), 0, b.p0, false, front(dev.Φ, (m, b.n, 4)), front(dev.C, (5, size(dev.points, 2)))), dev,
    )
    tiles(dev) = each_block((ib, b, m) -> tile_product(dev.backend, front(dev.M, (m, m)), dev.S, front(dev.Φ, (m, b.n)), front(dev.B, (m, b.n))), dev)
    library_tiles(dev) = each_block((ib, b, m) -> mul!(front(dev.M, (m, m)), front(dev.Φ, (m, b.n)), transpose(front(dev.B, (m, b.n)))), dev)
    scatter(dev) = each_block((ib, b, m) -> launch(LAUNCH.scatter_kernel!, dev.backend, (b.nφ, b.nφ), dev.V, b.i0, front(dev.M, (m, m)), dev.blocks.idx), dev)

    # The times of `n` calls after two that are not counted: until `f` returns, and until the device has finished.
    function sample(f::F, dev, n) where {F}
        launched, waited = Float64[], Float64[]
        for i in 1:(n + 2)
            synchronize(dev.backend)
            t0 = time_ns()
            f(dev)
            t1 = time_ns()
            synchronize(dev.backend)
            t2 = time_ns()
            i > 2 || continue
            push!(launched, (t1 - t0) / 1.0e9)
            push!(waited, (t2 - t0) / 1.0e9)
        end
        return launched, waited
    end

    # The multiply-adds of one matrix product over all blocks, `Σ m² n`, and `Σ m n`, for blocks of at most `s` points.
    function counts(grid, bs, s)
        blocks = EXT._host_blocks(grid, bs, s).blocks
        return length(blocks), sum(b -> b.nφ^2 * b.n, blocks), sum(b -> b.nφ * b.n, blocks), maximum(b -> b.nφ, blocks)
    end

    function run_case(io, case, backend, clock, n)
        BLAS.set_num_threads(1)
        SCF.DEVICE_J_MIN_AUX[] = 0
        mol = case_molecule(case)
        bs, aux = build_basis(mol, "6-31g"), build_basis(mol, "def2-universal-jkfit")
        method = OnDevice(KohnSham(resolve_functional(Val(:pbe), Float64), RIJK(aux); grid = grid_level_spec(1)), backend; device_memory_limit_bytes = 8 * 10^9)
        st = SCFState(RestrictedReference(), mol, bs, method; options = SCFOptions(energy_tol = 1.0e-8, max_iterations = 300, memory_limit_bytes = 8 * 10^9, nworkers = 4))
        try
            dE = Inf
            for i in 1:100
                record = scf_step!(st)
                i > 1 && abs(record.dE) < 1.0e-8 && break
            end
            ws = st.builder.xc.ws
            job, P, V = ws.job, Matrix(st.P[1]), zeros(bs.nao, bs.nao)
            grid = job.grid
            npts = size(grid.points, 2)
            for s in unique((grid.max_batch, 512, 1024, 2048, 4096, 8192))
                s >= grid.max_batch && println(case, ": blocks of at most ", s, " points: number, Σ m² n, Σ m n, largest m = ", counts(grid, bs, s))
            end
            println(case, ": points ", npts, ", functions ", bs.nao, ", batches ", length(grid.batches), ", shells ", length(bs.shells), ", primitives ", sum(s -> length(s.exponents), bs.shells))
            b = EXT._host_blocks(grid, bs, EXT.XC_BLOCK)
            println(case, ": primitives at points: ", sum(x -> x.n * sum(k -> length(bs.shells[b.shell[k]].exponents), (x.s0 + 1):(x.s0 + x.ns)), b.blocks))
            dev = LAUNCH.device_xc(backend, EXT._host_basis(bs), b, grid.points, bs.nao, false, 0)
            points = XCPoints(job.device[1])
            D, C = front(dev.D, (5, npts)), front(dev.C, (5, npts))
            xc_energy_potential!(V, ws, P)
            parts = Any[
                "copy P up" => d -> copyto!(d.P, P),
                "orbitals" => orbitals,
                "gathering of P" => gather,
                "product P Φ" => product,
                "density at the points" => density,
                "copy down" => d -> copyto!(points.density, D),
                "whole density pass and copy down" => d -> (DFT.device_density(d, P, 0, false); copyto!(points.density, D)),
                "functional, 4 workers" => d -> DFT._run_workers!(ws.pool, job, ws.nworkers),
                "copy up" => d -> copyto!(C, points.coefficients),
                "B" => derivative,
                "tile product" => tiles,
                "tile product by the library" => library_tiles,
                "scatter" => scatter,
                "copy V" => d -> copyto!(V, d.V),
                "whole density pass" => d -> DFT.device_density(d, P, 0, false),
                "whole potential pass" => d -> DFT.device_potential(d, V, 0, false),
                "whole step" => d -> xc_energy_potential!(V, ws, P),
            ]
            for (name, f) in parts
                launched, waited = sample(f, dev, n)
                foreach((a, w) -> println(io, join((case, name, a, w), '\t')), launched, waited)
                println(rpad("$case: $name", 48), " launch ", round(1.0e3 * middle(launched); digits = 3), " ms, finished ", round(1.0e3 * middle(waited); digits = 3), " ms")
                flush(io)
                flush(stdout)
            end
            # The clock while the device works off a queue of products.
            foreach(_ -> tiles(dev), 1:10)
            println(case, ": clock under load ", clock())
            synchronize(backend)
        finally
            close(st)
        end
        return nothing
    end

    function main(backend, clock, path, cases, n = 11)
        # Water compiles every part.
        run_case(devnull, "water", backend, clock, 1)
        open(io -> foreach(c -> run_case(io, c, backend, clock, n), cases), path, "w")
        return nothing
    end

    @strict_policy (:typestable, :noboxing)

end

const CLOCK = NAME == "CUDA" ? (() -> readchomp(`nvidia-smi --query-gpu=clocks.sm,clocks.mem,power.draw --format=csv,noheader`)) : (() -> "not read")
isempty(ARGS) || XCSplit.main(BACKEND, CLOCK, ARGS[1], split(ARGS[2], ','))
