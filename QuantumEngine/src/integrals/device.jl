# The value of `done` after an error of the work: above every request number, so that it ends a wait for any of them.
const _DEVICE_FAILED = typemax(Int)

# The channel between the calling task and the device task: `request` counts the posted phases (-1 stops
# the task), `done` holds the number of the last request that finished (`_DEVICE_FAILED` after an error) and `started` is 1
# once the task waits for its first request. `host` holds the arrays both sides read and write, in turn.
struct _DeviceChannel{T}
    request::_OSGate
    done::_OSGate
    started::_OSGate
    phase::Base.RefValue{Int}
    host::Vector{Matrix{T}}
end

"""
    device_work(job, host, phase)

The work of phase `phase` of `job` on a device, run by the task of a [`DeviceTask`](@ref). A job type defines the method.
"""
function device_work end

"""
    DeviceTask{T}(job, host)

A task on a thread of its own that owns `job`, the arrays of a device. [`run_device!`](@ref)`(d, phase)` makes it call
[`device_work`](@ref)`(job, host, phase)` and waits; `host` is the vector of host matrices through which numbers go in
and out. The thread stays taken until `close(d)`, an error of the
work, or the collection of an unreachable `d`.

The caller waits in the operating system and allocates nothing, so a function whose name ends in `!` can use a
device although launching a kernel allocates. The bytes are spent in the device task.

StrictMode does not see `device_work` from the caller: the `Task` hides the type of `job`, so the checks of a function
that calls `run_device!` say nothing about allocations, dynamic calls or boxing in the work. The module that defines
the method has to be swept by itself, and tested.
"""
mutable struct DeviceTask{T <: AbstractFloat}
    const channel::_DeviceChannel{T}
    const task::Task
    @atomic busy::Bool
    @atomic state::Int
    function DeviceTask{T}(job, host::Vector{Matrix{T}}) where {T <: AbstractFloat}
        _check_threads(1)
        channel = _DeviceChannel{T}(_OSGate(), _OSGate(), _OSGate(), Ref(0), host)
        Threads.atomic_add!(_HELD_THREADS, 1)
        # The task takes the job out of `handed`: a `Task` that ended still refers to what it was started with, and the arrays of the
        # job must not outlive it.
        handed = [job]
        task = Threads.@spawn :default _device_loop(channel, handed)
        # The calling thread waits in the OS, so the task cannot start on it and keep it.
        if !_os_await_count(channel.started, 1, _START_SECONDS[])
            # The task may never get a thread, so nothing waits for it here; it ends at once when it does start.
            Threads.@spawn _stopping_pool() _stop_device(channel, task)
            throw(ErrorException(@msg("integrals: the device task did not start within $(_START_SECONDS[]) s: other tasks keep the threads busy")))
        end
        d = new{T}(channel, task, false, _POOL_OPEN)
        finalizer(_stop_when_unreachable, d)
        return d
    end
end

function _device_loop(channel::_DeviceChannel, handed::Vector)
    job = pop!(handed)
    _os_count(channel.started)
    seen = 0
    while true
        seen = _os_await_change(channel.request, seen)
        seen < 0 && return nothing
        try
            device_work(job, channel.host, channel.phase[])
        catch
            _os_post(channel.done, _DEVICE_FAILED)
            rethrow()
        end
        _os_post(channel.done, seen)
    end
    return nothing
end

"""
    run_device!(d::DeviceTask, phase::Int) -> nothing

Let the task of `d` run [`device_work`](@ref) for `phase`, which is positive, and wait until it returns. An error of the
work is thrown here with its own type; it ends the task, and every later call is an `ArgumentError`. A second call while
one runs is an `ArgumentError` too, and so is a call between `park!(d)` and `unpark!(d)`. The call itself allocates nothing; events of Julia's event loop that become due
while it waits may run on the calling thread, and their callbacks may allocate. No gate is locked while they run, and
`run_chunks!` runs a chunk with none locked either, so a callback cannot wait for a lock that the caller holds here; a
caller with a lock of its own must release it first.
"""
function run_device!(d::DeviceTask, phase::Int)
    phase > 0 || throw(ArgumentError(@msg("integrals: a device phase must be positive, got $phase")))
    _claim!(d)
    try
        _run_claimed!(d, phase)
    finally
        _release!(d)
    end
    return nothing
end

# The work of `phase`. The caller has claimed `d` with `_claim!` and releases it, so that it may fill `host` before and read it after.
function _run_claimed!(d::DeviceTask, phase::Int)
    channel = d.channel
    channel.phase[] = phase
    n = (@atomic channel.request.value) + 1
    _os_post(channel.request, n)
    # Julia's main thread runs the event loop, which wakes a work that waits for a timer, a pipe or an
    # `AsyncCondition`. A caller on that thread runs it here, between waits of one millisecond.
    try
        while !_os_await_count(channel.done, n, 1.0e-3)
            Base.process_events()
        end
    catch
        # An interrupt or an error of a callback: the work still uses `host`, so the call ends only after it.
        _os_await_count(channel.done, n)
        rethrow()
    end
    (@atomic channel.done.value) == n || _throw_device_failure(d)
    return nothing
end

function _acquire!(d::DeviceTask)
    (@atomicswap d.busy = true) &&
        throw(ArgumentError("integrals: the device is in use by another evaluation or close; a device serves one evaluation at a time"))
    return nothing
end

# Acquires `d` for work, which a closed, parked or failed device refuses.
function _claim!(d::DeviceTask)
    _acquire!(d)
    state = @atomic d.state
    state == _POOL_OPEN || (_release!(d); _throw_device_not_open(state))
    return nothing
end

_release!(d::DeviceTask) = (@atomic d.busy = false; nothing)

@noinline function _throw_device_not_open(state::Int)
    state == _POOL_CLOSED && throw(ArgumentError("integrals: this DeviceTask is closed; construct a new one"))
    state == _POOL_PARKED && throw(ArgumentError("integrals: this DeviceTask is parked; call unpark! on it first"))
    throw(ArgumentError("integrals: this DeviceTask failed and its task stopped; construct a new one"))
end

# Ends the task of `d`, which is claimed and whose work threw, and throws that error.
@noinline function _throw_device_failure(d::DeviceTask)
    @atomic d.state = _POOL_FAILED
    _stop_device(d.channel, d.task)
    throw(last(current_exceptions(d.task)).exception)
end

# Stops the task, waits until it has ended, then destroys the OS objects and frees the thread. A task that
# already ended stays ended.
function _stop_device(channel::_DeviceChannel, task::Task)
    _os_post(channel.request, -1)
    # A failed task has been reported already; `Base._wait` waits for its end without throwing its failure.
    Base._wait(task)
    _os_destroy(channel.request)
    _os_destroy(channel.done)
    _os_destroy(channel.started)
    Threads.atomic_sub!(_HELD_THREADS, 1)
    return nothing
end

# A finalizer must not wait for another task, which stopping does, so it hands the stop to a new task.
function _stop_when_unreachable(d::DeviceTask)
    _pool_is_live(@atomic d.state) && Threads.@spawn _stopping_pool() _stop_device(d.channel, d.task)
    return nothing
end

"""
    park!(d::DeviceTask) -> nothing
    unpark!(d::DeviceTask) -> nothing

Refuse and allow [`run_device!`](@ref) on `d`, as `park!` and `unpark!` of `ChunkWorkers` do for a loop. The task waits in
the OS between two requests in either state, and keeps its thread and the arrays on the device until `close(d)`.
"""
function park!(d::DeviceTask)
    _acquire!(d)
    try
        (@atomic d.state) == _POOL_OPEN && (@atomic d.state = _POOL_PARKED)
    finally
        _release!(d)
    end
    return nothing
end

function unpark!(d::DeviceTask)
    _acquire!(d)
    try
        (@atomic d.state) == _POOL_PARKED && (@atomic d.state = _POOL_OPEN)
    finally
        _release!(d)
    end
    return nothing
end

function Base.close(d::DeviceTask)
    _acquire!(d)
    try
        _pool_is_live(@atomic d.state) && _stop_device(d.channel, d.task)
        @atomic d.state = _POOL_CLOSED
    finally
        _release!(d)
    end
    return nothing
end

"""
    check_device(backend, ::Type{T}) -> nothing

Throws an `ArgumentError` unless `backend` is a KernelAbstractions `Backend` that computes in `T`: the check that a run makes before it
computes anything. The package extension `QuantumEngineGPUExt` holds the method for a `Backend`; this one refuses any other value.
"""
function check_device(backend, ::Type{T}) where {T}
    throw(
        ArgumentError(
            @msg("integrals: a device needs a KernelAbstractions backend (load KernelAbstractions and Metal, CUDA or AMDGPU), got a value of type $(nameof(typeof(backend)))")
        )
    )
end
