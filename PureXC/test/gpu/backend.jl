# The backend that the :gpu items run on, named by PUREXC_GPU_BACKEND: CPU (KernelAbstractions' own CPU backend, no vendor
# package), Metal, CUDA or AMDGPU. Run the items with
#   PUREXC_GPU_BACKEND=<name> julia --project=PureXC/test/gpu/<name in lower case> PureXC/test/gpu/runtests.jl
# On macOS, export HWLOC_COMPONENTS=-darwin before the environment is instantiated or precompiled; see the
# KernelAbstractions rule in AGENTS.md.
@testmodule GPUBackend begin
    using KernelAbstractions
    using PureXC: xc_device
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

    const device = xc_device(backend)
    # A NaN array of the shape and type of `A` on the device.
    blank(A::Array{T}) where {T} = upload(fill!(similar(A), T(NaN)))
    # The inputs of a functional or potential that takes the first `n` of ρ, σ, lapl, τ (three: without lapl), at `m` polarized or restricted points.
    function inputs(::Type{T}, n::Int, polarized::Bool; m::Int = 3) where {T}
        ρ2 = T[(0.2, 0.1, 0.7)[mod1(i + j, 3)] for i in 1:2, j in 1:m]
        σ2 = T[(0.01, 0.005, 0.02)[i] / mod1(j, 3) for i in 1:3, j in 1:m]
        l2, τ2 = T[(0.1, -0.2)[mod1(i + j, 2)] for i in 1:2, j in 1:m], T[(0.1, 0.2, 0.5)[mod1(i + j, 3)] for i in 1:2, j in 1:m]
        x = polarized ? (ρ2, σ2, l2, τ2) : map(a -> a[1, :], (ρ2, σ2, l2, τ2))
        return n == 3 ? (x[1], x[2], x[4]) : x[1:n]
    end
    export backend, blank, device, inputs, precisions, upload
end
