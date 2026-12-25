# Runs the :gpu test items on the backend named by PUREXC_GPU_BACKEND (CPU, Metal, CUDA or AMDGPU):
#
#   PUREXC_GPU_BACKEND=Metal julia --project=PureXC/test/gpu/metal PureXC/test/gpu/runtests.jl
#
# The environment is PureXC/test/gpu/<backend in lower case>.
using TestItemRunner

get(ENV, "PUREXC_GPU_BACKEND", "") in ("CPU", "Metal", "CUDA", "AMDGPU") || error("set PUREXC_GPU_BACKEND to CPU, Metal, CUDA or AMDGPU")
# hwloc's Darwin component is skipped on macOS; see the KernelAbstractions rule in AGENTS.md.
Sys.isapple() && get!(ENV, "HWLOC_COMPONENTS", "-darwin")

# The items of this runner, named so that the test of the CI jobs can read it.
const FILTER = ti -> :gpu in ti.tags
TestItemRunner.run_tests(joinpath(@__DIR__, "..", ".."); filter = FILTER)
