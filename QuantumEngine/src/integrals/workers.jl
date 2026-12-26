# Long-lived workers that run the chunks of a parallel loop, reused from one loop to the next.
#
# A job type `J` defines `chunk!(job::J, phase::Int, c::Int)`, which runs chunk `c` of phase
# `phase` (a positive integer) of `job`. `ChunkWorkers{J}(n)` starts the `n - 1` workers of an
# `n`-chunk loop; `run_chunks!(workers, job, phase, n)` runs chunks `1` to `n - 1` on them and
# chunk `n` on the calling task.
#
# Workers and the calling task hand off through mutexes and condition variables of the OS, waited
# on inside GC-safe calls, so that a loop goes through no part of Julia's task scheduler and
# allocates nothing. An idle worker sleeps in the OS and uses no CPU, but it keeps the thread it
# runs on: no other task can run there until the workers stop. Each worker therefore needs a
# thread of its own (`_check_threads`).
function chunk! end

# Bytes reserved for one `pthread_mutex_t` or `pthread_cond_t`: at least their size on Linux and
# macOS (64 and 48 bytes on macOS, 40 and 48 with glibc).
const _OS_SYNC_BYTES = 128

# A mutex, a condition variable and the counter they guard. `value` is read and written with the
# mutex held, except where a comment says otherwise.
mutable struct _OSGate
    const mutex::Vector{UInt64}
    const cond::Vector{UInt64}
    @atomic value::Int
    function _OSGate()
        g = new(zeros(UInt64, _OS_SYNC_BYTES ÷ 8), zeros(UInt64, _OS_SYNC_BYTES ÷ 8), 0)
        r = @ccall pthread_mutex_init(pointer(g.mutex)::Ptr{Cvoid}, C_NULL::Ptr{Cvoid})::Cint
        iszero(r) || error(@msg("integrals: pthread_mutex_init failed with $r"))
        r = @ccall pthread_cond_init(pointer(g.cond)::Ptr{Cvoid}, C_NULL::Ptr{Cvoid})::Cint
        iszero(r) || error(@msg("integrals: pthread_cond_init failed with $r"))
        Threads.atomic_add!(_LIVE_GATES, 1)
        return g
    end
end

_os_lock(g::_OSGate) = (@ccall gc_safe = true pthread_mutex_lock(pointer(g.mutex)::Ptr{Cvoid})::Cint; nothing)
_os_unlock(g::_OSGate) = (@ccall pthread_mutex_unlock(pointer(g.mutex)::Ptr{Cvoid})::Cint; nothing)
_os_signal(g::_OSGate) = (@ccall pthread_cond_signal(pointer(g.cond)::Ptr{Cvoid})::Cint; nothing)
_os_wait(g::_OSGate) = (@ccall gc_safe = true pthread_cond_wait(pointer(g.cond)::Ptr{Cvoid}, pointer(g.mutex)::Ptr{Cvoid})::Cint; nothing)

# Sets `g.value` to `v` and wakes its waiter.
function _os_post(g::_OSGate, v::Int)
    _os_lock(g)
    @atomic g.value = v
    _os_signal(g)
    _os_unlock(g)
    return nothing
end

# Adds 1 to `g.value` and wakes its waiter.
function _os_count(g::_OSGate)
    _os_lock(g)
    @atomic g.value += 1
    _os_signal(g)
    _os_unlock(g)
    return nothing
end

# Waits until `g.value` differs from `seen`, and returns it.
function _os_await_change(g::_OSGate, seen::Int)
    _os_lock(g)
    while (@atomic g.value) == seen
        _os_wait(g)
    end
    v = @atomic g.value
    _os_unlock(g)
    return v
end

# Waits until `g.value` is at least `n`.
function _os_await_count(g::_OSGate, n::Int)
    _os_lock(g)
    while (@atomic g.value) < n
        _os_wait(g)
    end
    _os_unlock(g)
    return nothing
end

# Waits until `g.value` is at least `n` or `seconds` have passed; returns whether it is.
function _os_await_count(g::_OSGate, n::Int, seconds::Real)
    t = time() + seconds
    ts = Ref((trunc(Int, t), trunc(Int, (t - trunc(t)) * 1.0e9)))   # struct timespec: tv_sec, tv_nsec
    _os_lock(g)
    while (@atomic g.value) < n
        r = @ccall gc_safe = true pthread_cond_timedwait(
            pointer(g.cond)::Ptr{Cvoid}, pointer(g.mutex)::Ptr{Cvoid}, ts::Ref{NTuple{2, Int}}
        )::Cint
        iszero(r) || break
    end
    reached = (@atomic g.value) >= n
    _os_unlock(g)
    return reached
end

# Destroys the OS objects of `g`; no thread may wait on it or hold its mutex.
function _os_destroy(g::_OSGate)
    @ccall pthread_cond_destroy(pointer(g.cond)::Ptr{Cvoid})::Cint
    @ccall pthread_mutex_destroy(pointer(g.mutex)::Ptr{Cvoid})::Cint
    Threads.atomic_sub!(_LIVE_GATES, 1)
    return nothing
end

# Gates whose OS objects exist, over the whole process.
const _LIVE_GATES = Threads.Atomic{Int}(0)

# Pool states. A failed pool lost a worker to an error, which the loop that saw it reported.
const _POOL_OPEN = 0
const _POOL_FAILED = 1
const _POOL_CLOSED = 2
const _POOL_PARKED = 3      # idled by `park!`; the workers are alive and asleep until `unpark!`

# Whether the workers of a pool in `state` are still running, and so must be stopped.
_pool_is_live(state::Int) = state == _POOL_OPEN || state == _POOL_PARKED

# The state the workers share. Worker `k` waits on `start[k]` for a new loop number, runs chunk `k`
# of phase `phase` of `job[][1]` and counts itself on `done`; loop number -1 stops it. A worker whose
# chunk throws sets `failed[k]`, counts itself and ends with that error. `job` holds the job of the
# running loop, and of the last one until the next loop or `close`. `started` counts the workers
# that are waiting for their first loop. The struct is mutable so that every call passes it as a
# pointer: Julia puts an immutable argument in a new box wherever it calls through a generic entry, and
# which calls do so can differ from one process to the next.
mutable struct _WorkerPool{J}
    const start::Vector{_OSGate}
    const done::_OSGate
    const started::_OSGate
    const tasks::Vector{Task}
    const failed::Vector{Bool}
    const job::Base.RefValue{Vector{J}}       # one element
    const phase::Base.RefValue{Int}
    const loop::Base.RefValue{Int}
end

# The workers of one owner, started by its constructor. They hold the pool but not this object, so
# when it becomes unreachable its finalizer stops them and destroys the OS objects; `close` does
# that at once. `busy` is set while `run_chunks!` or `close` runs: the workers serve one loop at a
# time, and a second loop or a `close` during a loop would take or withhold the answers on `done`
# that the first one waits for.
mutable struct ChunkWorkers{J}
    const pool::_WorkerPool{J}
    const nworkers::Int
    @atomic busy::Bool
    @atomic state::Int
    function ChunkWorkers{J}(nchunks::Integer) where {J}
        nchunks >= 1 || throw(ArgumentError(@msg("integrals: the chunk workers need at least one chunk, got $nchunks")))
        nw = Int(nchunks) - 1
        w = new{J}(_start_pool(J, nw), nw, false, _POOL_OPEN)
        finalizer(_stop_when_unreachable, w)
        return w
    end
end

# A pool of `nw` workers, started and waiting for their first loop; they hold `nw` threads until
# `_stop_pool`.
function _start_pool(::Type{J}, nw::Int) where {J}
    nw > 0 && _check_threads(nw)
    pool = _WorkerPool{J}(
        [_OSGate() for _ in 1:nw], _OSGate(), _OSGate(), Task[], fill(false, nw), Ref(Vector{J}(undef, 1)), Ref(0), Ref(0),
    )
    Threads.atomic_add!(_HELD_THREADS, nw)
    for k in 1:nw
        push!(pool.tasks, Threads.@spawn :default _worker_loop!(pool, k))
    end
    # The calling thread waits in the OS, so no worker can start on it and keep it.
    if nw > 0 && !_os_await_count(pool.started, nw, _START_SECONDS[])
        _stop_pool(pool)
        throw(
            ErrorException(
                @msg("integrals: $nw chunk workers did not all start within $(_START_SECONDS[]) s: other tasks keep the threads they need busy")
            )
        )
    end
    return pool
end

# Seconds a constructor waits for its workers to start.
const _START_SECONDS = Ref(30.0)

# Threads that started workers keep, over every pool that has not stopped.
const _HELD_THREADS = Threads.Atomic{Int}(0)

# Throws unless `nw` more workers each find a thread: every thread of the default pool, less the
# calling one when it is in that pool, less those that other pools' workers keep, counted with `extra`
# more for a pool the caller opens first.
function _check_threads(nw::Int; extra::Int = 0)
    Sys.iswindows() && throw(ArgumentError("integrals: ChunkWorkers needs POSIX threads, which Windows does not provide"))
    caller = Threads.threadpool() === :default ? 1 : 0
    held = _HELD_THREADS[] + extra
    free = Threads.nthreads(:default) - caller - held
    nw <= free || throw(
        ArgumentError(
            @msg("integrals: $(nw + 1) receiver chunks need $nw worker threads besides the calling one, and $free are free: Julia runs $(Threads.nthreads(:default)) default threads, the calling task holds $caller and other ChunkWorkers hold $held. Use at most $(free + 1) chunks, or start Julia with more threads (-t)")
        )
    )
    return nothing
end

function _acquire!(w::ChunkWorkers)
    (@atomicswap w.busy = true) &&
        throw(ArgumentError("integrals: the workspace is in use by another evaluation or close; a workspace serves one evaluation at a time"))
    return nothing
end

_release!(w::ChunkWorkers) = (@atomic w.busy = false; nothing)

# The pool of a task that stops others: the held threads are all in the default pool, so a stop scheduled there might
# find no thread that is free.
_stopping_pool() = Threads.nthreads(:interactive) > 0 ? :interactive : :default

# A finalizer must not wait for another task, which stopping the workers does, so it hands the
# stop to a new task.
function _stop_when_unreachable(w::ChunkWorkers)
    _pool_is_live(@atomic w.state) && Threads.@spawn _stopping_pool() _stop_pool(w.pool)
    return nothing
end

"""
    park!(w::ChunkWorkers) -> nothing

Idle the workers of `w`: they stay asleep in the OS, using no CPU, and `run_chunks!` throws an
`ArgumentError` until [`unpark!`](@ref) releases them. The workers keep their threads, so neither
call allocates or can fail for want of a free thread; `close` stops the workers and frees the
threads. Parking closed, failed or parked workers does nothing. Throws an `ArgumentError` while a
loop runs on `w`.
"""
function park!(w::ChunkWorkers)
    _acquire!(w)
    try
        (@atomic w.state) == _POOL_OPEN && (@atomic w.state = _POOL_PARKED)
    finally
        _release!(w)
    end
    return nothing
end

"""
    unpark!(w::ChunkWorkers) -> nothing

Let `run_chunks!` use the workers of parked `w` again. It does nothing for workers that are not
parked. Throws an `ArgumentError` while a loop runs on `w`.
"""
function unpark!(w::ChunkWorkers)
    _acquire!(w)
    try
        (@atomic w.state) == _POOL_PARKED && (@atomic w.state = _POOL_OPEN)
    finally
        _release!(w)
    end
    return nothing
end

function Base.close(w::ChunkWorkers)
    _acquire!(w)
    try
        _pool_is_live(@atomic w.state) && _stop_pool(w.pool)
        @atomic w.state = _POOL_CLOSED
    finally
        _release!(w)
    end
    return nothing
end

# Stops every worker, waits until each has ended, then destroys the OS objects and frees the
# threads; the job is dropped. A worker that already ended stays ended.
function _stop_pool(pool::_WorkerPool{J}) where {J}
    for k in eachindex(pool.start)
        _os_post(pool.start[k], -1)
    end
    for t in pool.tasks
        try
            wait(t)
        catch
        end
    end
    foreach(_os_destroy, pool.start)
    _os_destroy(pool.done)
    _os_destroy(pool.started)
    Threads.atomic_sub!(_HELD_THREADS, length(pool.start))
    pool.job[] = Vector{J}(undef, 1)
    return nothing
end

function _worker_loop!(pool::_WorkerPool, k::Int)
    _os_count(pool.started)
    seen = 0
    while true
        loop = _os_await_change(pool.start[k], seen)
        loop < 0 && return nothing
        seen = loop
        try
            _worker_chunk!(pool, k)
        catch
            pool.failed[k] = true
            _os_count(pool.done)
            rethrow()
        end
        _os_count(pool.done)
    end
    return nothing
end

# Out of line, so that no variable of the waiting loop still refers to the job.
@noinline function _worker_chunk!(pool::_WorkerPool, k::Int)
    chunk!(pool.job[][1], pool.phase[], k)
    return nothing
end

# Runs chunks `1` to `n - 1` of `phase` of `job` on the workers and chunk `n` on the calling task.
# It returns when every chunk has finished, also when one of them throws: the error of the calling
# task's chunk is rethrown as it is, and that of a worker's chunk (the first by chunk number) as a
# `TaskFailedException`, after which the workers are stopped and every later loop throws.
function run_chunks!(w::ChunkWorkers{J}, job::J, phase::Int, n::Int) where {J}
    phase > 0 || throw(ArgumentError(@msg("integrals: a chunk phase must be positive, got $phase")))
    state = @atomic w.state
    state == _POOL_OPEN || _throw_not_open(state)
    n == w.nworkers + 1 ||
        throw(ArgumentError(@msg("integrals: the chunk workers run $(w.nworkers + 1) chunks, not $n")))
    _acquire!(w)
    # `park!` or `close` may have run between the first check and the acquire.
    state = @atomic w.state
    state == _POOL_OPEN || (_release!(w); _throw_not_open(state))
    pool = w.pool
    pool.job[][1] = job
    pool.phase[] = phase
    pool.loop[] += 1
    # No worker counts on `done` until it has been posted the new loop number.
    @atomic pool.done.value = 0
    for k in eachindex(pool.start)
        _os_post(pool.start[k], pool.loop[])
    end
    try
        chunk!(job, phase, n)
    catch
        _os_await_count(pool.done, n - 1)
        # The failure handling runs while `w` is acquired, so no `park!` or `close` replaces the pool.
        try
            _fail_if_a_worker_failed(w)
        finally
            _release!(w)
        end
        rethrow()
    end
    _os_await_count(pool.done, n - 1)
    try
        k = _first_failed_worker(pool)
        iszero(k) || _throw_worker_failure(w, k)
    finally
        _release!(w)
    end
    return nothing
end

# Number of the first worker whose chunk threw, or 0 when none did.
function _first_failed_worker(pool::_WorkerPool)
    for k in eachindex(pool.failed)
        pool.failed[k] && return k
    end
    return 0
end

@noinline function _throw_not_open(state::Int)
    state == _POOL_CLOSED && throw(ArgumentError("integrals: these ChunkWorkers are closed; construct a new workspace or context"))
    state == _POOL_PARKED && throw(ArgumentError("integrals: these ChunkWorkers are parked; call unpark! on the workspace first"))
    throw(ArgumentError("integrals: a worker of these ChunkWorkers failed and the workers stopped; construct a new workspace or context"))
end

# Marks the pool failed and stops its workers when a worker's chunk threw.
@noinline function _fail_if_a_worker_failed(w::ChunkWorkers)
    iszero(_first_failed_worker(w.pool)) && return nothing
    @atomic w.state = _POOL_FAILED
    _stop_pool(w.pool)
    return nothing
end

# Stops the workers of a pool whose worker `k` failed, and throws that worker's error.
@noinline function _throw_worker_failure(w::ChunkWorkers, k::Int)
    t = w.pool.tasks[k]
    _fail_if_a_worker_failed(w)
    throw(TaskFailedException(t))
end
