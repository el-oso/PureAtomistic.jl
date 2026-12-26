# # A graphics processor
#
# `xc_evaluate!` takes a device as its first argument. The extension that provides it loads
# with KernelAbstractions. The backend below is the CPU backend of KernelAbstractions, so that
# the program runs without a graphics card. To use a card, load its package and take its
# backend instead:
#
# | processor | package | backend |
# |---|---|---|
# | NVIDIA | CUDA | `CUDABackend()` |
# | Apple | Metal | `MetalBackend()` |
# | AMD | AMDGPU | `ROCBackend()` |

using PureXC, KernelAbstractions

backend = KernelAbstractions.CPU()
device = xc_device(backend)

f = pbe_x()
ρ, σ = rand(1000) .+ 0.1, rand(1000)
out = xc_outputs(f, Val(1), ρ, σ);

# On a card the arrays must lie in its memory, for example `CuArray.(out)` and `CuArray(ρ)`.
# The call is the same:

xc_evaluate!(device, out, f, Val(1), ρ, σ)
out.e[1:3]

# The result equals that of the call without a device:

out_cpu = xc_outputs(f, Val(1), ρ, σ)
xc_evaluate!(out_cpu, f, Val(1), ρ, σ)
out.e == out_cpu.e
