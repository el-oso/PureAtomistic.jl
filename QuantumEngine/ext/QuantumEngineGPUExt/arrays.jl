# The checks that every device entry point applies to its arguments, and the start of its device.

# Whether `backend` computes in Float64, asked in a task (see `Launch`). The task is in the pool of the caller, whose thread
# `wait` lets go: device tasks and chunk workers may hold every default thread.
function _has_float64(backend::Backend)
    answer = Ref(false)
    wait(Threads.@spawn :samepool (answer[] = Launch.has_float64(backend)))
    return answer[]
end

# The name of a backend type without its `Backend` suffix: `Metal` for `MetalBackend`.
_backend_name(backend::Backend) = String(chopsuffix(String(nameof(typeof(backend))), "Backend"))

# Element type `T` must be one the backend computes in.
function _check_precision(backend::Backend, float64::Bool, ::Type{T}) where {T}
    T === Float64 && !float64 &&
        throw(ArgumentError(@msg("gpu: $(_backend_name(backend)) has no Float64; build the basis set in Float32")))
    return nothing
end

# Runs `f()`, which touches a device, in a task (see `Launch`), in the pool of the caller like `_has_float64`. An error of it is thrown
# here with its own type.
function _in_task(f::F) where {F}
    task = Threads.@spawn :samepool f()
    try
        wait(task)
    catch
        istaskfailed(task) || rethrow()
        throw(last(current_exceptions(task)).exception)
    end
    return nothing
end

# The device that `make` returns, a `DeviceTask{T}`, as a vector of one. `make` allocates device arrays, so it runs in a task. The typed
# vector carries the result, which `fetch` would give without a type.
function _start_device(make::F, ::Type{T}) where {F, T}
    made = DeviceTask{T}[]
    _in_task(() -> push!(made, make()))
    return made
end

Integrals.check_device(backend::Backend, ::Type{T}) where {T <: AbstractFloat} = _check_precision(backend, _has_float64(backend), T)
