# Oracle: the serial evaluation with the same receiver chunks, which sums every quantity in the
# same order as the tasks of `ThreadedChunks()`, so the two must agree bit for bit; the one-chunk
# evaluation, within a rounding bound; the LAMMPS-MACE references; and finite differences of the
# threaded energy. The test process runs one thread, so a child process under `julia -t 4,0`
# evaluates the cases of `threads/threaded_child.jl`, and `threads/threaded_parent.jl` checks them.
@testitem "forces: threaded chunks give the serial chunk result" setup = [Checkpoints, LammpsReference] begin
    using LinearAlgebra
    include(pkgdir(PureMLIP, "test", "threads", "threaded_child.jl"))
    include(pkgdir(PureMLIP, "test", "threads", "threaded_parent.jl"))
    checkpoint = Checkpoints.fetch(:mpa0)
    child = joinpath(pkgdir(PureMLIP), "test", "threads", "threaded_child.jl")
    cmd = `$(Base.julia_cmd()) -t 4,0 --gcthreads=1,0 --project=$(Base.active_project()) $child $checkpoint`
    include(pkgdir(PureMLIP, "test", "threads", "run_limited.jl"))
    ok, text = run_limited(setenv(cmd, merge(ENV, Dict("OPENBLAS_NUM_THREADS" => "1"))))
    ok || error("the threaded child failed:\n", text)
    lines = split(text, '\n')
    # The child runs one BLAS thread, and so do the serial evaluations here.
    blas_threads = BLAS.get_num_threads()
    BLAS.set_num_threads(1)
    check_threaded_child(lines, load_mace_checkpoint(checkpoint), LammpsReference.load(:mpa0_f64), LammpsReference.structure)
    BLAS.set_num_threads(blas_threads)
end

# Oracle: the serial evaluation. The test process runs one thread, where the calling task holds
# the only default thread: a `ThreadedChunks` of one chunk has no workers and runs that chunk on
# the calling task, and one of more chunks cannot get its workers threads.
@testitem "ThreadedChunks on one thread" setup = [Checkpoints] begin
    include(pkgdir(PureMLIP, "test", "reference", "structures.jl"))
    ck = load_mace_checkpoint(Checkpoints.fetch(:mpa0))
    cu = cu_bench(2)
    @test Threads.nthreads(:default) == 1
    for T in (Float64, Float32)
        m = MACEModel{T}(ck)
        P, C, Z = Matrix{T}(cu.positions'), Matrix{T}(cu.cell'), cu.atomic_numbers
        n = length(Z)
        nl = neighbor_list(P, C, m.r_max)
        ws = MACEWorkspace{T}(m, n, nl.n_edges; elements = Z)
        tc = ThreadedChunks(ws)
        r = mace_energy_forces!(MACEResult{T}(n), ws, m, P, C, Z, nl)
        rt = mace_energy_forces!(MACEResult{T}(n), ws, m, P, C, Z, nl, tc)
        @test rt.energy == r.energy && rt.node_energies == r.node_energies
        @test rt.forces == r.forces && rt.virial == r.virial && rt.stress == r.stress
        re = mace_energy!(MACEResult{T}(n), ws, m, P, C, Z, nl, tc)
        @test re.energy == r.energy && re.node_energies == r.node_energies
        @test_throws "model: no receiver-chunk phase 5" PureMLIP.Model._chunk_phase!(5, re, ws, m, Z, nl, 1)
        # A ThreadedChunks serves the workspace it was made for.
        other = MACEWorkspace{T}(m, n, nl.n_edges; elements = Z)
        @test_throws "model: these ThreadedChunks were made for another workspace" mace_energy!(
            MACEResult{T}(n), other, m, P, C, Z, nl, tc
        )
        # The workers take the job's neighbor-list type from the model, so a list of another
        # element type is refused before the evaluation writes the workspace.
        if T == Float32
            nl64 = neighbor_list(Matrix{Float64}(P), Matrix{Float64}(C), m.r_max)
            @test_throws "model: ThreadedChunks needs a NeighborList{Float32}, got NeighborList{Float64}" mace_energy!(
                MACEResult{T}(n), ws, m, P, C, Z, nl64, tc
            )
        end
        close(tc)
        @test_throws "model: these ThreadedChunks are closed; construct a new ThreadedChunks(ws)" mace_energy!(
            MACEResult{T}(n), ws, m, P, C, Z, nl, tc
        )
        # Two chunks need a worker thread besides the calling one.
        ws3 = MACEWorkspace{T}(m, n, nl.n_edges; nchunks = 3, elements = Z)
        e = try
            ThreadedChunks(ws3)
            nothing
        catch err
            err
        end
        @test e isa ArgumentError
        @test occursin(r"^model: 3 receiver chunks need 2 worker threads besides the calling one, and [01] are free: Julia runs 1 default threads", e.msg)
        # The workspace itself is usable serially with any chunk count.
        @test mace_energy_forces!(MACEResult{T}(n), ws3, m, P, C, Z, nl).energy ≈ r.energy
    end
end

# The chunk workers under four threads: reuse, `close`, the error of a failing chunk, the pool that
# a failed worker leaves dead, one loop at a time, the thread bound, and the finalizer.
@testitem "threaded chunks: chunk workers" begin
    child = joinpath(pkgdir(PureMLIP), "test", "threads", "chunk_workers_child.jl")
    cmd = `$(Base.julia_cmd()) -t 4,0 --gcthreads=1,0 --project=$(Base.active_project()) $child`
    include(pkgdir(PureMLIP, "test", "threads", "run_limited.jl"))
    ok, text = run_limited(addenv(cmd, "JULIA_LOAD_PATH" => join(LOAD_PATH, Sys.iswindows() ? ";" : ":")))
    ok || print(text)
    @test ok
end

# A pool with no workers (one chunk) that becomes unreachable is stopped by its finalizer, which
# hands the stop to a new task. `_stop_pool` ends by replacing the pool's job vector, so a changed
# vector shows that the stop ran, whichever other pools the process finalizes meanwhile.
@testitem "chunk workers: the finalizer of an unreachable pool stops it" begin
    W = PureMLIP.Model
    struct FinalizedJob end
    W._chunk!(::FinalizedJob, ::Int, ::Int) = nothing
    @noinline function start_and_drop()
        w = W.ChunkWorkers{FinalizedJob}(1)
        W._run_chunks!(w, FinalizedJob(), 1, 1)
        return w.pool
    end
    pool = start_and_drop()
    job = (@atomic pool.job.jobs)
    deadline = time() + 30
    while (@atomic pool.job.jobs) === job && time() < deadline
        GC.gc(true)
        sleep(0.05)
    end
    @test (@atomic pool.job.jobs) !== job
end
