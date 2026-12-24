# The names whose methods the extension PureXCGPUExt defines, which Julia loads together with KernelAbstractions.

"""
    xc_device(backend)

A device for [`xc_evaluate!`](@ref) and [`xc_potential!`](@ref): the KernelAbstractions `backend`, such as
`CUDABackend()`, with the one number in which a call reports that a point needs the host. A call with a device allocates no array.
One device serves one call at a time. The function has a method once KernelAbstractions is loaded.
"""
function xc_device end

"""
    xc_potential!(device, v, f::MathPotential, ρ[, σ[, lapl, τ]])

[`xc_potential`](@ref) at every point of the arrays in the memory of `device` ([`xc_device`](@ref)), with the axes
of `xc_evaluate!`: `v` is a matrix with one row, or two for a polarized ρ. The inputs are exactly those that the potential takes.
Returns `v` when the device has finished; an invalid input throws the error of `xc_potential` for the first such point, and
the contents of `v` are then unspecified.
"""
function xc_potential! end
