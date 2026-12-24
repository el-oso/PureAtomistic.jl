"""
The options with which CUDA compiles the kernels of `PureXCGPUExt`.

CUDA fuses a product and a sum into one operation unless told not to. A difference of two equal terms, which is zero on the CPU,
is then a rounding error, and a large second derivative of the factor beside it brings that error into the output: v2rho2 of
hl_c is off by 1e-4 where one spin density is near the threshold. Without fused operations the outputs are those of the CPU.
"""
module PureXCCUDAExt

using CUDA: CUDABackend
using KernelAbstractions: KernelAbstractions, Kernel
using PureXC: PureXC
using StrictMode: @strict_function, @strict_policy

const _KernelFunction = Base.get_extension(PureXC, :PureXCGPUExt).Launch.KernelFunction

# `CUDA.cufunction` passes the option on to the target of GPUCompiler, which rejects a name it does not know.
KernelAbstractions.compiler_options(::Kernel{CUDABackend, WS, ND, F}) where {WS, ND, F <: _KernelFunction} = (; fma_contraction = false)

@strict_policy (:typestable, :noboxing)

end
