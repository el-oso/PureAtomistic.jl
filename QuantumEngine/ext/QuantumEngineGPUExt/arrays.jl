# The checks that every device entry point applies to its arguments.

# Whether `backend` computes in Float64, asked in a task (see `Launch`). The task is in the pool of the caller, whose thread
# `fetch` lets go: device tasks and chunk workers may hold every default thread.
_has_float64(backend::Backend) = fetch(Threads.@spawn :samepool Launch.has_float64(backend))::Bool

# The name of a backend type without its `Backend` suffix: `Metal` for `MetalBackend`.
_backend_name(backend::Backend) = String(chopsuffix(String(nameof(typeof(backend))), "Backend"))

# Element type `T` must be one the backend computes in.
function _check_precision(backend::Backend, float64::Bool, ::Type{T}) where {T}
    T === Float64 && !float64 &&
        throw(ArgumentError(@msg("gpu: $(_backend_name(backend)) has no Float64; build the basis set in Float32")))
    return nothing
end
