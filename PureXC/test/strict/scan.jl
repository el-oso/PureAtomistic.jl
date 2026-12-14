# Run in a fresh process by the item "every compiled instance passes the value-free typestable scan":
# loads the package, runs the workload of `workload.jl`, then judges every compiled specialization
# of every method the package defines with StrictMode's value-free `findings` for `:typestable`.
#
# Each failing record is tagged `R` when its instance is a root: its argument types are all
# concrete, or abstract only where the argument is itself a type (the bare `Type` that Julia
# compiles for a method that does not specialize on its type argument). Any other instance, tagged
# `A`, was compiled for an abstract call site.
#
# StrictMode's caches are cleared between batches of instances: that bounds the peak memory, and
# no verdict depends on what an earlier judgment left in them.
#
# Prints the time and peak memory of each phase, one line per failing record, then counts:
#   PHASE <name> <seconds> <peak RSS in MiB>
#   FAIL <R|A> <specialization> | <code> <reason>
#   CHECKED <judged instances> ROOTS <roots>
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
        mi isa Core.MethodInstance && mi.specTypes isa DataType && push!(instances, mi)
    end
    return nothing
end
const BATCH = 2000
roots = 0
for (k, mi) in enumerate(instances)
    global roots
    tag = all(p -> isconcretetype(p) || (p isa Type && p <: Type), mi.specTypes.parameters[2:end]) ? "R" : "A"
    roots += tag == "R"
    for f in findings(mi.specTypes; guarantees = (:typestable,))
        f.status === :fail && println("FAIL ", tag, " ", mi.specTypes, " | ", f.code, " ", f.reason)
    end
    if iszero(k % BATCH)
        StrictMode.clear_cache!()
        GC.gc()
    end
end
println("PHASE findings ", round(time() - t; digits = 1), " ", Sys.maxrss() >> 20)
println("CHECKED ", length(instances), " ROOTS ", roots)
