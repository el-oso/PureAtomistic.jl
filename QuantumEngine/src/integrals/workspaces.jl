# The workspaces with a pool of worker tasks: how a call takes one, and how its workers are parked, released and stopped.

# In each of these types `workers` is a `ChunkWorkers`, or `nothing` in a serial workspace. A workspace of the first group serves one
# call at a time: a call sets `busy` before it writes the first buffer and clears it after it has read the last one. The second
# group has no such flag, and the pool alone refuses a loop while another runs.
const _CallWorkspace = Union{
    ERIHessianWorkspace, FieldGradientWorkspace, JKResponseWorkspace, JKWorkspace, OneElectronWorkspace, PackedJKWorkspace,
    PerturbedWorkspace, RIContext,
}
const _LoopWorkspace = Union{ERIGradientWorkspace, PotentialDerivativeWorkspace, PotentialWorkspace, ThreeCenterGradientWorkspace}
const _PoolWorkspace = Union{_CallWorkspace, _LoopWorkspace}
# The workspaces that a Fock builder keeps between two runs.
const _ParkedWorkspace = Union{JKWorkspace, PackedJKWorkspace, PotentialWorkspace, RIContext}

# The message of each type is a literal: `juliac --trim=safe` does not resolve the call of `string` that would build it here.
for W in Base.uniontypes(_CallWorkspace)
    text = "integrals: the $(nameof(W)) is in use by another call; a $(W === RIContext ? "context" : "workspace") serves one call at a time"
    @eval function _acquire!(ws::$W)
        (@atomicswap ws.busy = true) && throw(ArgumentError($text))
        return nothing
    end
end
_acquire!(::_LoopWorkspace) = nothing

_release!(ws::_CallWorkspace) = (@atomic ws.busy = false; nothing)
_release!(::_LoopWorkspace) = nothing

# `f` of the workers of `ws`, if it has any, while no call runs on `ws`.
function _on_workers(f::F, ws::_PoolWorkspace) where {F}
    _acquire!(ws)
    try
        workers = ws.workers
        isnothing(workers) || f(workers)
    finally
        _release!(ws)
    end
    return nothing
end

"""
    close(ws) -> nothing

Stop the worker tasks of `ws`, a threaded workspace or [`RIContext`](@ref) of this module, and free their threads; every
later call that needs them throws an `ArgumentError` from the worker pool. Closing one that is closed or has no workers does
nothing. Throws an `ArgumentError` while a call runs on `ws`; an `ERIGradientWorkspace`, `PotentialDerivativeWorkspace`,
`PotentialWorkspace` or `ThreeCenterGradientWorkspace` notices the call only while its workers run.
"""
Base.close(ws::_PoolWorkspace) = _on_workers(close, ws)

"""
    park!(ws) -> nothing
    unpark!(ws) -> nothing

Idle the worker tasks of `ws`, a `JKWorkspace`, `PackedJKWorkspace`, `PotentialWorkspace` or [`RIContext`](@ref), so that a call
that needs them throws until `unpark!(ws)` releases them (see [`park!(::ChunkWorkers)`](@ref park!)). Without workers they do nothing. Both
throw an `ArgumentError` while a call runs on `ws`; a `PotentialWorkspace` notices the call only while its workers run.
"""
park!(ws::_ParkedWorkspace) = _on_workers(park!, ws)
unpark!(ws::_ParkedWorkspace) = _on_workers(unpark!, ws)
