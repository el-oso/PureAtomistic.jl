# The exchange-correlation term on a device.

function DFT.xc_device(backend::Backend, ::MolecularGrid, ::BasisSet{T}; kw...) where {T <: Real}
    _check_precision(backend, _has_float64(backend), T)
    throw(NotImplemented("16-gpu", "gpu: the exchange-correlation term on a device is not built"))
end
