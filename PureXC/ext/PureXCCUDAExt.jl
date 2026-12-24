"""
The options with which CUDA compiles the kernels of `PureXCGPUExt`.

CUDA fuses a product and a sum into one operation unless told not to. A difference of two equal terms, which is zero on the CPU,
is then a rounding error, and a large second derivative of the factor beside it brings that error into the output: v2rho2 of
hl_c is off by 1e-4 where one spin density is near the threshold. Without fused operations the outputs are those of the CPU.
"""
module PureXCCUDAExt

using CUDA: CUDABackend
using KernelAbstractions: KernelAbstractions, Kernel
using KernelAbstractions.NDIteration: DynamicSize, StaticSize
using PureXC: PureXC
using StrictMode: @strict_function, @strict_policy

const _LAUNCH = Base.get_extension(PureXC, :PureXCGPUExt).Launch
# The bounds that `Kernel` states: without them the method below is not more specific than the one of CUDA.
const _Size = Union{DynamicSize, StaticSize}

# `CUDA.cufunction` passes the option on to the target of GPUCompiler, which rejects a name it does not know.
exact_options() = (; fma_contraction = false)
KernelAbstractions.compiler_options(::Kernel{CUDABackend, WS, ND, F}) where {WS <: _Size, ND <: _Size, F <: _LAUNCH.KernelFunction} = exact_options()

@strict_function guarantees = (:typestable, :noboxing) signatures = [(typeof(_LAUNCH.evaluate_kernel!(CUDABackend())),), (typeof(_LAUNCH.potential_kernel!(CUDABackend())),)] KernelAbstractions.compiler_options

# Last statement: the policy checks the method defined above it.
@strict_policy (:typestable, :noboxing)

end
