# Runs the :gpu test items on the backend named by QUANTUMENGINE_GPU_BACKEND (CPU, Metal, CUDA or AMDGPU):
#
#   QUANTUMENGINE_GPU_BACKEND=Metal julia --project=QuantumEngine/test/gpu/metal QuantumEngine/test/gpu/runtests.jl
#
# The environment is QuantumEngine/test/gpu/<backend in lower case>. The main suite filters these items out.
using TestItemRunner, TOML

get(ENV, "QUANTUMENGINE_GPU_BACKEND", "") in ("CPU", "Metal", "CUDA", "AMDGPU") ||
    error("set QUANTUMENGINE_GPU_BACKEND to CPU, Metal, CUDA or AMDGPU")
# hwloc's Darwin component is skipped on macOS; see the KernelAbstractions rule in AGENTS.md.
Sys.isapple() && get!(ENV, "HWLOC_COMPONENTS", "-darwin")

# An item runs only if test/gpu/enabled.toml lists it, unless QUANTUMENGINE_ALL_TESTS=1.
# QUANTUMENGINE_TEST_ITEMS, a newline-separated list of names, replaces the list (the mutation runner
# sets it). A listed name that no :gpu item carries fails the run.
# QUANTUMENGINE_NOT_ENABLED=1 runs exactly the items that are not on the list: the nightly job sets it.
const ITEMS = split(get(ENV, "QUANTUMENGINE_TEST_ITEMS", ""), '\n'; keepempty = false)
const ENABLED = Set{String}(isempty(ITEMS) ? TOML.parsefile(joinpath(@__DIR__, "enabled.toml"))["items"] : ITEMS)
const ALL_TESTS = isempty(ITEMS) && get(ENV, "QUANTUMENGINE_ALL_TESTS", "") == "1"
const NOT_ENABLED = isempty(ITEMS) && get(ENV, "QUANTUMENGINE_NOT_ENABLED", "") == "1"
const SEEN = Set{String}()
function selected(ti)
    :gpu in ti.tags || return false
    push!(SEEN, ti.name)
    return NOT_ENABLED ? ti.name ∉ ENABLED : ALL_TESTS || ti.name in ENABLED
end
TestItemRunner.run_tests(joinpath(@__DIR__, "..", ".."); verbose = true, filter = selected)
unseen = sort!(collect(setdiff(ENABLED, SEEN)))
isempty(unseen) || error("these names are no :gpu items: ", join(unseen, "; "))
