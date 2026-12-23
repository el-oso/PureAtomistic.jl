# The fitted J and K on a device: the checks before anything is allocated there, and the work of one item.

function Integrals.ri_device(backend::Backend, ctx::RIContext{T}; device_memory_limit_bytes::Int = 2^31) where {T <: AbstractFloat}
    _check_precision(backend, _has_float64(backend), T)
    nao, naux = ctx.eng.basis.nao, ctx.aux.nao
    if !ctx.in_core
        packed = (nao * (nao + 1) ÷ 2) * naux * sizeof(T)
        throw(ArgumentError(@msg("gpu: the fitted J and K need an in-core RIContext; raise its memory_limit_bytes to at least $(packed) bytes")))
    end
    bytes = _ri_device_bytes(T, nao, naux, ctx.max_occupied)
    bytes <= device_memory_limit_bytes || throw(
        ArgumentError(@msg("gpu: the fitted J and K need $(bytes) bytes on the device, above device_memory_limit_bytes = $(device_memory_limit_bytes)"))
    )
    return _start_device(() -> Launch.ri_task(backend, ctx), T)
end

# The bytes of the arrays of a `Launch.DeviceRI`: the tensor, the density, J, K and the fit coefficients, and for the exchange of at
# most `nocc` orbitals the root of the metric, the orbitals and two half-transformed tensors.
function _ri_device_bytes(::Type{T}, nao::Int, naux::Int, nocc::Int) where {T}
    coulomb = nao^2 * naux + 3 * nao^2 + 2 * naux
    exchange = nocc == 0 ? 0 : naux^2 + nao * nocc + 2 * nao * nocc * naux
    return (coulomb + exchange) * sizeof(T)
end

# One entry of `Z` with its last two indices exchanged.
@inline function _reorder_item!(W, Z, i, A, μ)
    W[i, A, μ] = Z[i, μ, A]
    return nothing
end
