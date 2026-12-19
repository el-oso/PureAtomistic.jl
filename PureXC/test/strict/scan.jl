# Included by `check.jl`; `instance_scan(io, M)` judges, after the package workload, every compiled
# specialization of every method of the module `M` itself with StrictMode's value-free `findings` for
# `:typestable`. A submodule of `PureXC`, `PureXC.CodeGen` (the code that writes the generated functions'
# and macros' code), is not judged, and neither is the body of a generated function's generator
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
# Prints one line per failing record, then the counts:
#   SCANFAIL <R|A> <specialization> | <code> <reason>
#   INSTANCES <judged instances> ROOTS <roots> GENERATED <judged> SKIPPED <skipped>
# where GENERATED counts the judged instances of generated functions and SKIPPED the instances of
# generator bodies.
function instance_scan(io::IO, M::Module)
    generators = Set{Any}()
    Base.visit(Core.methodtable) do m
        m isa Method && m.module === M && isdefined(m, :generator) && push!(generators, typeof(m.generator.gen))
        return nothing
    end
    instances = Core.MethodInstance[]
    skipped = 0
    generated = 0
    Base.visit(Core.methodtable) do m
        m isa Method && m.module === M || return nothing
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
    batch = 2000
    roots = 0
    for (k, mi) in enumerate(instances)
        root = all(p -> isconcretetype(p) || (p isa Type && p <: Type), mi.specTypes.parameters[2:end])
        roots += root
        for f in findings(mi.specTypes; guarantees = (:typestable,))
            f.status === :fail || continue
            println(io, "SCANFAIL ", root ? "R" : "A", " ", mi.specTypes, " | ", f.code, " ", f.reason)
        end
        if iszero(k % batch)
            StrictMode.clear_cache!()
            GC.gc()
        end
    end
    println(io, "INSTANCES ", length(instances), " ROOTS ", roots, " GENERATED ", generated, " SKIPPED ", skipped)
    return nothing
end
