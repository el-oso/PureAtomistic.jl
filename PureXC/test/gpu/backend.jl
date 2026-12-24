# The backend that the :gpu items run on, named by PUREXC_GPU_BACKEND: CPU (KernelAbstractions' own CPU backend, no vendor
# package), Metal, CUDA or AMDGPU. Run the items with
#   PUREXC_GPU_BACKEND=<name> julia --project=PureXC/test/gpu/<name in lower case> PureXC/test/gpu/runtests.jl
# On macOS, export HWLOC_COMPONENTS=-darwin before the environment is instantiated or precompiled; see the
# KernelAbstractions rule in AGENTS.md.
@testmodule GPUBackend begin
    using KernelAbstractions
    using StrictMode: @strict_function, @strict_policy

    const NAME = get(ENV, "PUREXC_GPU_BACKEND", "")
    NAME in ("CPU", "Metal", "CUDA", "AMDGPU") || error("PUREXC_GPU_BACKEND must be CPU, Metal, CUDA or AMDGPU, got \"$NAME\"")

    if NAME == "CPU"
        const backend = KernelAbstractions.CPU()
    else
        @eval using $(Symbol(NAME))
        const vendor = getfield(@__MODULE__, Symbol(NAME))
        vendor.functional() || error("$NAME is installed but not functional on this machine")
        const backend = NAME == "Metal" ? vendor.MetalBackend() : NAME == "CUDA" ? vendor.CUDABackend() : vendor.ROCBackend()
    end
    const precisions = KernelAbstractions.supports_float64(backend) ? (Float32, Float64) : (Float32,)

    # A copy of `A` in the memory of the device.
    function upload(A::Array)
        D = KernelAbstractions.allocate(backend, eltype(A), size(A))
        GC.@preserve A begin
            copyto!(D, A)
            KernelAbstractions.synchronize(backend)
        end
        return D
    end
    @strict_function guarantees = (:typestable,) signatures = [(Vector{Float32},), (Matrix{Float32},)] upload
    # `upload` touches a device, and is judged as the functions of `PureXCGPUExt.Launch` are.
    @strict_policy (:typestable,)

    export backend, precisions, upload
end
