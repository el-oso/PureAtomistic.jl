# The backend that the :gpu items run on, named by QUANTUMENGINE_GPU_BACKEND: CPU (KernelAbstractions'
# own CPU backend, no vendor package), Metal, CUDA or AMDGPU. Run the items with
#   QUANTUMENGINE_GPU_BACKEND=<name> julia --project=QuantumEngine/test/gpu/<name in lower case> QuantumEngine/test/gpu/runtests.jl
# On macOS, export HWLOC_COMPONENTS=-darwin before the environment is instantiated or precompiled; see the
# KernelAbstractions rule in AGENTS.md.
@testmodule GPUBackend begin
    using KernelAbstractions

    const NAME = get(ENV, "QUANTUMENGINE_GPU_BACKEND", "")
    NAME in ("CPU", "Metal", "CUDA", "AMDGPU") ||
        error("QUANTUMENGINE_GPU_BACKEND must be CPU, Metal, CUDA or AMDGPU, got \"$NAME\"")

    if NAME == "CPU"
        const backend = KernelAbstractions.CPU()
    else
        @eval using $(Symbol(NAME))
        const vendor = getfield(@__MODULE__, Symbol(NAME))
        vendor.functional() || error("$NAME is installed but not functional on this machine")
        const backend = NAME == "Metal" ? vendor.MetalBackend() :
            NAME == "CUDA" ? vendor.CUDABackend() : vendor.ROCBackend()
    end
    const precisions = KernelAbstractions.supports_float64(backend) ? (Float32, Float64) : (Float32,)

    # The device memory that arrays hold, in bytes; 0 on the CPU backend, which has no query.
    device_bytes() = NAME == "CPU" ? 0 : NAME == "Metal" ? Int(vendor.device().currentAllocatedSize) : Int(vendor.used_memory())

    # A backend without Float64, for the checks that come before any launch.
    struct SingleBackend <: KernelAbstractions.GPU end
    KernelAbstractions.supports_float64(::SingleBackend) = false

    export backend, precisions, SingleBackend
end
