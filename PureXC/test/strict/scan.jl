# Run in a fresh process by the item "every compiled instance passes the value-free typestable scan":
# loads the package, runs the workload of `workload.jl`, then judges every compiled specialization
# of every method the package defines with StrictMode's value-free `findings` for `:typestable`. A
# specialization is compiled when it has a code instance: `hasmethod` on a signature, as in the
# TypeContracts checks of `src/contracts.jl`, creates a specialization that is never inferred or
# compiled, and none of those is judged.
#
# Each failing record is tagged `R` when its instance is a root: its argument types are all
# concrete, or abstract only where the argument is itself a type (the bare `Type` that Julia
# compiles for a method that does not specialize on its type argument). Any other instance, tagged
# `A`, was compiled for an abstract call site. A record whose method is a closure or local function
# defined in the body of a generated function's generator or of a macro, code that runs when the
# generator or macro expands, is tagged `E` instead. Julia lowers the closures of a generator body
# without a source location (file `none`, line 0); a local function there keeps its own line, and
# belongs to the last method that starts above it.
#
# StrictMode's caches are cleared between batches of instances: that bounds the peak memory, and
# no verdict depends on what an earlier judgment left in them.
#
# Prints the time and peak memory of each phase, one line per failing record, then counts:
#   PHASE <name> <seconds> <peak RSS in MiB>
#   FAIL <R|A|E> <specialization> | <code> <reason>
#   CHECKED <judged instances> ROOTS <roots> EXPANSION <failing records tagged E>
t = time()
using PureXC, StrictMode, StrictModeTest
StrictMode.assert_enabled()
println("PHASE load ", round(time() - t; digits = 1), " ", Sys.maxrss() >> 20)
t = time()
include(joinpath(@__DIR__, "workload.jl"))
run_workload()
println("PHASE workload ", round(time() - t; digits = 1), " ", Sys.maxrss() >> 20)

t = time()
instances = Core.MethodInstance[]
Base.visit(Core.methodtable) do m
    m isa Method && Base.moduleroot(m.module) === PureXC || return nothing
    for mi in Base.specializations(m)
        mi isa Core.MethodInstance && mi.specTypes isa DataType && isdefined(mi, :cache) && push!(instances, mi)
    end
    return nothing
end
# Whether method `m` is of a closure or local function, whose type is named `#<name>#<number>`.
closure = m -> (ft = Base.unwrap_unionall(Base.unwrap_unionall(m.sig).parameters[1]); ft isa DataType && occursin(r"^#.+#\d+$", string(ft.name.name)))
# The start line of every package method that is not a closure, by file, with whether it is a
# generator's or a macro's: a closure belongs to the last such method that starts above it.
starts = Dict{Symbol, Vector{Tuple{Int, Bool}}}()
Base.visit(Core.methodtable) do m
    (m isa Method && Base.moduleroot(m.module) === PureXC && !closure(m)) || return nothing
    push!(get!(Vector{Tuple{Int, Bool}}, starts, m.file), (Int(m.line), isdefined(m, :generator) || startswith(string(m.name), '@')))
    return nothing
end
foreach(sort!, values(starts))
const BATCH = 2000
roots = 0
expansion = 0
for (k, mi) in enumerate(instances)
    global roots, expansion
    m = mi.def::Method
    root = all(p -> isconcretetype(p) || (p isa Type && p <: Type), mi.specTypes.parameters[2:end])
    roots += root
    above = closure(m) ? filter(s -> s[1] <= m.line, get(starts, m.file, Tuple{Int, Bool}[])) : Tuple{Int, Bool}[]
    tag = (closure(m) && m.file === :none) || (!isempty(above) && last(above)[2]) ? "E" : root ? "R" : "A"
    for f in findings(mi.specTypes; guarantees = (:typestable,))
        f.status === :fail || continue
        expansion += tag == "E"
        println("FAIL ", tag, " ", mi.specTypes, " | ", f.code, " ", f.reason)
    end
    if iszero(k % BATCH)
        StrictMode.clear_cache!()
        GC.gc()
    end
end
println("PHASE findings ", round(time() - t; digits = 1), " ", Sys.maxrss() >> 20)
println("CHECKED ", length(instances), " ROOTS ", roots, " EXPANSION ", expansion)
