# Run in a fresh process by the item "every compiled instance passes the value-free typestable scan":
# loads the package, runs the workload of `workload.jl`, then judges every compiled specialization
# of every method of the module `PureXC` itself with StrictMode's value-free `findings` for
# `:typestable`. Its submodule `PureXC.CodeGen`, the code that writes the generated functions' and
# macros' code, is not judged, and neither is the body of a generated function's generator
# (`m.generator.gen` of a method `m` defined with `@generated`): it runs when the function is
# generated, on the argument types as values of type `Any`, and is one call into CodeGen. The
# generated function's own specializations, the code that runs, are judged like any other.
#
# A specialization is compiled when it has a code instance: `hasmethod` on a signature, as in the
# TypeContracts checks of `src/contracts.jl`, creates a specialization that is never inferred or
# compiled, and none of those is judged.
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
#   CHECKED <judged instances> ROOTS <roots> GENERATED <judged> SKIPPED <skipped>
# where GENERATED counts the judged instances of generated functions and SKIPPED the instances of
# generator bodies.
t = time()
using PureXC, StrictMode, StrictModeTest
StrictMode.assert_enabled()
println("PHASE load ", round(time() - t; digits = 1), " ", Sys.maxrss() >> 20)
t = time()
include(joinpath(@__DIR__, "workload.jl"))
run_workload()
println("PHASE workload ", round(time() - t; digits = 1), " ", Sys.maxrss() >> 20)

t = time()
# The types of the generator bodies of the package's generated functions.
generators = Set{Any}()
Base.visit(Core.methodtable) do m
    m isa Method && m.module === PureXC && isdefined(m, :generator) && push!(generators, typeof(m.generator.gen))
    return nothing
end
instances = Core.MethodInstance[]
skipped = 0
generated = 0
Base.visit(Core.methodtable) do m
    global skipped, generated
    m isa Method && m.module === PureXC || return nothing
    body = Base.unwrap_unionall(m.sig).parameters[1] in generators
    for mi in Base.specializations(m)
        mi isa Core.MethodInstance && mi.specTypes isa DataType && isdefined(mi, :cache) || continue
        if body
            skipped += 1
        else
            push!(instances, mi)
            generated += isdefined(m, :generator)
        end
    end
    return nothing
end
const BATCH = 2000
roots = 0
for (k, mi) in enumerate(instances)
    global roots
    root = all(p -> isconcretetype(p) || (p isa Type && p <: Type), mi.specTypes.parameters[2:end])
    roots += root
    for f in findings(mi.specTypes; guarantees = (:typestable,))
        f.status === :fail || continue
        println("FAIL ", root ? "R" : "A", " ", mi.specTypes, " | ", f.code, " ", f.reason)
    end
    if iszero(k % BATCH)
        StrictMode.clear_cache!()
        GC.gc()
    end
end
println("PHASE findings ", round(time() - t; digits = 1), " ", Sys.maxrss() >> 20)
println("CHECKED ", length(instances), " ROOTS ", roots, " GENERATED ", generated, " SKIPPED ", skipped)
