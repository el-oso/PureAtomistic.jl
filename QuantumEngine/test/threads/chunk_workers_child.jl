# The checks of the item "integrals threads: chunk workers", run as a script under `julia -t 4,0`
# because every worker needs a thread of its own:
#
#   julia -t 4,0 --project=<test environment> chunk_workers_child.jl
#
# A test job for the chunk workers: chunk `c` of phase `p` records `p` in `seen[c]` after `delay`
# seconds, or throws when `c` is `failing`; `inside` is called by the last chunk, which runs on
# the calling task, before it records. A chunk waits by polling the clock, not with `sleep`: a
# chunk that yields to the task scheduler hung the pool in this script (Julia 1.13, Linux x86_64).
# The script exits with a failure when a check fails.
using Test, QuantumEngine

const W = QuantumEngine.Integrals

struct TestJob
    seen::Vector{Int}
    failing::Int
    delay::Float64
    inside::Function
end
TestJob(seen, failing, delay) = TestJob(seen, failing, delay, () -> nothing)
function W.chunk!(job::TestJob, phase::Int, c::Int)
    c == job.failing && error("chunk $c failed")
    c == length(job.seen) && job.inside()
    t = time() + job.delay
    while time() < t
    end
    job.seen[c] = phase
    return nothing
end
run!(w, job, phase, n) = W.run_chunks!(w, job, phase, n)
held() = W._HELD_THREADS[]
gates() = W._LIVE_GATES[]

# Polls until `f()` holds, collecting garbage, for at most 30 seconds.
function eventually(f)
    deadline = time() + 30
    while !f() && time() < deadline
        GC.gc(true)
        sleep(0.05)
    end
    return f()
end

@testset "chunk workers" begin
    @test Threads.nthreads(:default) == 4 && Threads.threadpool() === :default
    n = 4
    gates0 = gates()

    @testset "the workers are reused, and close stops them and destroys their OS objects" begin
        w = W.ChunkWorkers{TestJob}(n)
        @test held() == n - 1 && gates() == gates0 + n + 1
        tasks = copy(w.pool.tasks)
        for phase in 1:3
            job = TestJob(zeros(Int, n), 0, 0.0)
            run!(w, job, phase, n)
            @test job.seen == fill(phase, n)
        end
        @test w.pool.tasks == tasks && !any(istaskdone, tasks)
        close(w)
        @test all(istaskdone, tasks) && !any(istaskfailed, tasks)
        @test held() == 0 && gates() == gates0
        close(w)                                            # closing a closed pool does nothing
        @test_throws "integrals: these ChunkWorkers are closed; construct a new workspace or context" run!(w, TestJob(zeros(Int, n), 0, 0.0), 1, n)
    end

    @testset "a worker's chunk allocates nothing through a generic call" begin
        # `invokelatest` boxes every immutable argument, as a call does whose target was not compiled yet.
        generic(w) = @allocated Base.invokelatest(W._worker_chunk!, w.pool, 1)
        w = W.ChunkWorkers{TestJob}(n)
        job = TestJob(zeros(Int, n), 0, 0.0)
        run!(w, job, 1, n)
        generic(w)
        @test iszero(generic(w))
        close(w)
    end

    @testset "a failing worker chunk is rethrown after every chunk has finished, and the pool is dead" begin
        for failing in 1:(n - 1)
            w = W.ChunkWorkers{TestJob}(n)
            job = TestJob(zeros(Int, n), failing, 0.05)
            e = try
                run!(w, job, 1, n)
                nothing
            catch err
                err
            end
            @test e isa TaskFailedException && istaskfailed(e.task)
            @test occursin("chunk $failing failed", sprint(showerror, e))
            @test all(job.seen[c] == 1 for c in 1:n if c != failing)
            @test all(istaskdone, w.pool.tasks) && held() == 0 && gates() == gates0
            @test_throws "integrals: a worker of these ChunkWorkers failed and the workers stopped; construct a new workspace or context" run!(
                w, TestJob(zeros(Int, n), 0, 0.0), 2, n
            )
            close(w)
        end
    end

    @testset "a failing chunk of the calling task is rethrown as it is and keeps the workers" begin
        w = W.ChunkWorkers{TestJob}(n)
        job = TestJob(zeros(Int, n), n, 0.05)
        @test_throws "chunk $n failed" run!(w, job, 1, n)
        @test all(job.seen[c] == 1 for c in 1:(n - 1))
        ok = TestJob(zeros(Int, n), 0, 0.0)
        run!(w, ok, 2, n)
        @test ok.seen == fill(2, n)
        @test_throws "integrals: a chunk phase must be positive, got 0" run!(w, ok, 0, n)
        @test_throws "integrals: the chunk workers run 4 chunks, not 3" run!(w, ok, 1, 3)
        close(w)
    end

    @testset "one loop at a time" begin
        w = W.ChunkWorkers{TestJob}(3)
        busy = "integrals: the workspace is in use by another evaluation or close; a workspace serves one evaluation at a time"
        inner = TestJob(zeros(Int, 3), 0, 0.0)
        for inside in (() -> run!(w, inner, 1, 3), () -> close(w))
            job = TestJob(zeros(Int, 3), 0, 0.05, inside)
            @test_throws busy run!(w, job, 1, 3)
            @test all(job.seen[c] == 1 for c in 1:2)        # the workers' chunks finished
            @test !(@atomic w.busy) && !any(istaskdone, w.pool.tasks)
        end
        @test inner.seen == zeros(Int, 3)
        ok = TestJob(zeros(Int, 3), 0, 0.0)
        run!(w, ok, 2, 3)
        @test ok.seen == fill(2, 3)
        close(w)
    end

    @testset "each worker needs a thread of its own" begin
        # Four default threads, the calling one among them: three workers at most.
        @test_throws "integrals: 5 receiver chunks need 4 worker threads besides the calling one, and 3 are free: Julia runs 4 default threads, the calling task holds 1 and other ChunkWorkers hold 0. Use at most 4 chunks, or start Julia with more threads (-t)" W.ChunkWorkers{TestJob}(5)
        a = W.ChunkWorkers{TestJob}(3)
        @test_throws "integrals: 3 receiver chunks need 2 worker threads besides the calling one, and 1 are free: Julia runs 4 default threads, the calling task holds 1 and other ChunkWorkers hold 2. Use at most 2 chunks, or start Julia with more threads (-t)" W.ChunkWorkers{TestJob}(3)
        b = W.ChunkWorkers{TestJob}(2)
        @test held() == 3
        close(a)
        close(b)
        @test held() == 0 && gates() == gates0
        @test_throws "integrals: the chunk workers need at least one chunk, got 0" W.ChunkWorkers{TestJob}(0)
        # One chunk needs no worker.
        one = W.ChunkWorkers{TestJob}(1)
        job = TestJob(zeros(Int, 1), 0, 0.0)
        run!(one, job, 5, 1)
        @test job.seen == [5] && isempty(one.pool.tasks)
        close(one)
        @test gates() == gates0
    end

    @testset "the workers of an unreachable pool stop and destroy their OS objects" begin
        function start_and_drop()
            w = W.ChunkWorkers{TestJob}(n)
            run!(w, TestJob(zeros(Int, n), 0, 0.0), 1, n)
            return copy(w.pool.tasks)
        end
        dropped = start_and_drop()
        @test length(dropped) == n - 1
        @test eventually(() -> all(istaskdone, dropped) && held() == 0 && gates() == gates0)
        @test !any(istaskfailed, dropped)
    end

    @testset "parked workers sleep and keep their tasks; unpark! releases them" begin
        # The result of a pool that is never parked, which the unparked pool must equal.
        c = W.ChunkWorkers{TestJob}(n)
        ref = TestJob(zeros(Int, n), 0, 0.0)
        run!(c, ref, 3, n)
        close(c)
        a = W.ChunkWorkers{TestJob}(n)
        job = TestJob(zeros(Int, n), 0, 0.0)
        run!(a, job, 1, n)
        tasks = copy(a.pool.tasks)
        W.park!(a)
        W.park!(a)
        # The workers stay alive and hold their threads and OS objects.
        @test held() == n - 1 && gates() == gates0 + n + 1
        @test a.pool.tasks == tasks && !any(istaskdone, tasks)
        parked_job = TestJob(zeros(Int, n), 0, 0.0)
        @test_throws "these ChunkWorkers are parked" run!(a, parked_job, 2, n)
        sleep(0.2)
        @test parked_job.seen == zeros(Int, n)   # no chunk ran
        @test !(@atomic a.busy)
        W.unpark!(a)
        W.unpark!(a)
        fresh = TestJob(zeros(Int, n), 0, 0.0)
        run!(a, fresh, 3, n)
        @test fresh.seen == fill(3, n) && held() == n - 1
        @test a.pool.tasks == tasks && !any(istaskdone, tasks)
        @test fresh.seen == ref.seen
        # A parked pool is stopped by close, and parking a closed pool does nothing.
        W.park!(a)
        close(a)
        @test iszero(held()) && gates() == gates0
        @test all(istaskdone, tasks)
        W.park!(a)
        W.unpark!(a)
        @test_throws "these ChunkWorkers are closed" run!(a, job, 4, n)
    end

    @testset "parked workers use no CPU" begin
        cpu() = (@ccall clock()::Clong) / 1.0e6   # CPU seconds of the whole process, CLOCKS_PER_SEC = 10^6
        a = W.ChunkWorkers{TestJob}(n)
        run!(a, TestJob(zeros(Int, n), 0, 0.0), 1, n)
        W.park!(a)
        t0 = cpu()
        sleep(2)
        parked = cpu() - t0
        close(a)
        GC.gc(true)
        t0 = cpu()
        sleep(2)
        none = cpu() - t0
        println("idle 2 s: CPU parked = $parked s, no pool = $none s")
        @test parked <= none + 0.1
    end
end
