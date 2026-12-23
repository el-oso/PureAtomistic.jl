"""
    xc_device(backend, grid::MolecularGrid, bs::BasisSet; kw...)

The device that evaluates the exchange-correlation term on `grid` in the basis set `bs`. The package extension
`QuantumEngineGPUExt`, loaded with KernelAbstractions, holds the method for a KernelAbstractions `Backend`; any
other `backend` is an `ArgumentError`.
"""
function xc_device(backend, ::MolecularGrid, ::BasisSet; kw...)
    throw(
        ArgumentError(
            @msg("dft: a device needs a KernelAbstractions backend (load KernelAbstractions and Metal, CUDA or AMDGPU), got a value of type $(nameof(typeof(backend)))")
        )
    )
end
