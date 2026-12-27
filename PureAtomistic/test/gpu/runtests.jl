# Runs the :gpu test items on the backend named by PUREMLIP_GPU_BACKEND (CPU, Metal, CUDA or AMDGPU):
#
#   PUREMLIP_GPU_BACKEND=Metal julia --check-bounds=yes --project=PureAtomistic/test/gpu/metal PureAtomistic/test/gpu/runtests.jl
#
# The environment is PureAtomistic/test/gpu/<backend in lower case>. The main suite filters these items out.
using TestItemRunner, TOML

get(ENV, "PUREMLIP_GPU_BACKEND", "") in ("CPU", "Metal", "CUDA", "AMDGPU") ||
    error("set PUREMLIP_GPU_BACKEND to CPU, Metal, CUDA or AMDGPU")
# hwloc's Darwin component is skipped on macOS; see the KernelAbstractions rule in AGENTS.md.
Sys.isapple() && get!(ENV, "HWLOC_COMPONENTS", "-darwin")

# JET (through StrictModeTest) loads Revise. In its automatic mode Revise polls for a REPL every
# 50 ms for a second after it loads, and each poll allocates a timer (112 bytes) on the thread that
# runs the items, which the host-byte gates then count when they measure within that second. The
# items need no REPL integration.
ENV["JULIA_REVISE"] = "manual"

# An item runs only if test/gpu/enabled.toml lists it, unless PUREATOMISTIC_ALL_TESTS=1 (the
# mutation runner sets it). A listed name that no :gpu item carries fails the run.
# PUREATOMISTIC_NOT_ENABLED=1 runs exactly the items that are not on the list: the nightly job sets it.
const ENABLED = Set{String}(TOML.parsefile(joinpath(@__DIR__, "enabled.toml"))["items"])
const ALL_TESTS = get(ENV, "PUREATOMISTIC_ALL_TESTS", "") == "1"
const NOT_ENABLED = get(ENV, "PUREATOMISTIC_NOT_ENABLED", "") == "1"
# The nightly job (PUREATOMISTIC_NOT_ENABLED=1) runs the items of test/night.toml, and every other item that the per-push list leaves out only
# when a source file of its test file changed since the last green night. PUREATOMISTIC_CHANGED, a comma-separated list of the changed files
# relative to PureAtomistic/, says which. The sources of a test file are its entry in test/night_sources.toml (a name ending in `/` stands for
# every file below it); a test file with no entry runs when anything in the package changed. Unset, nothing is narrowed.
const CHANGED = haskey(ENV, "PUREATOMISTIC_CHANGED") ? split(ENV["PUREATOMISTIC_CHANGED"], ','; keepempty = false) : nothing
const NIGHT = Set{String}(TOML.parsefile(joinpath(@__DIR__, "..", "night.toml"))["items"])
const FILE_SOURCES = TOML.parsefile(joinpath(@__DIR__, "..", "night_sources.toml"))["files"]
const is_source = (changed, source) -> endswith(source, '/') ? startswith(changed, source) : changed == source
const covers_changed = file -> isnothing(CHANGED) || (
    sources = get(FILE_SOURCES, file, nothing);
    isnothing(sources) ? !isempty(CHANGED) : any(c -> c == "test/gpu/$file" || any(s -> is_source(c, s), sources), CHANGED)
)
const SEEN = Set{String}()
function selected(ti)
    :gpu in ti.tags || return false
    push!(SEEN, ti.name)
    return NOT_ENABLED ? ti.name ∉ ENABLED && (ti.name in NIGHT || covers_changed(basename(ti.filename))) : ALL_TESTS || ti.name in ENABLED
end
TestItemRunner.run_tests(joinpath(@__DIR__, "..", ".."); filter = selected)
unseen = sort!(collect(setdiff(ENABLED, SEEN)))
isempty(unseen) || error("test/gpu/enabled.toml names items that do not exist: ", join(unseen, "; "))
