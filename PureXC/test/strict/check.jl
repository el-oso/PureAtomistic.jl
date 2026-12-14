# Run in a fresh process by the items "StrictMode policy holds in PureXC: <group>" (argument: the group,
# one of `GROUPS` in `workload.jl`; no argument runs every group, which takes about 15 minutes and
# 8 GB) and "StrictMode gates reject the failing control" (argument `control`): loads the package, runs
# the workload of `workload.jl` for the group (with `control`, the failing control's workload instead, a method of
# an unlisted Base function, `abs2`, and a type-unstable method of a listed function), then judges
# the package with two engines.
#
# The scan that `@strict_policy` itself applies (`audit` with `sweep = true`) judges `:noalloc` and
# `:noboxing` on every compiled specialization of the package. The proof (JET for `:typestable`,
# AllocCheck for `:noboxing`, through `test_signatures`) judges the compiled specializations of the
# entry points, which cover the call tree under each, for one functional of each code family
# (`is_representative`). `:noalloc` is judged only on functions whose names end in `!`, as the package
# policy states, and only by the scan here: `xc_evaluate!` and `_evaluate_points!` carry
# `@test_noalloc` proofs in the array, hybrid, TPSS and SCAN test items. The control adds such a
# function, `_control_value!`, which allocates.
#
# A third engine, the value-free scan (`StrictMode.findings` for `:typestable`), judges every compiled
# specialization of the methods of the module `PureXC` itself (`TYPESTABLE_INSTANCES`).
#
# The methods the package adds to functions it does not own are judged afterwards, each compiled
# specialization against the guarantees `OTHER_METHODS` lists for it (`:typestable` and
# `:noboxing`), with JET and AllocCheck (`test_signatures`).
#
# Prints one line per finding and a summary line per gate. Each finding's text carries the guarantee
# and code the finding itself reports, as `[✗ <guarantee> <code>]`:
#   POLICY <declared guarantees>
#   GROUP <group>                                 (with a group argument)
#   FUNCTIONALS <count>                           (with a group argument: the functionals the group holds)
#   FAIL <engine> <guarantee> <finding>
#   GENERATED <judged> SKIPPED <skipped>          (instances of generated functions judged, instances of generator bodies not)
#   CHECKED <engine> <guarantee> <judged signatures>
#   FAIL other <guarantee> <specialization> | <finding>
#   FAIL unlisted other <method signature>
#   CHECKED other <guarantee> <specializations>
#   JUDGED other <function>                      (each function of OTHER_METHODS with a specialization)
#   PHASE <name> <seconds> <peak RSS in MiB>      (load, workload, proof, scan, typestable, other)
# With the argument `list`, each judged signature of the proof and scan engines is also printed as
#   SIG <engine> <guarantee> <signature>
# `PHASE <name> <seconds> <peak RSS in MiB>`: the time of each phase and the process's peak memory so far.
const PHASE_START = Ref(time())
phase(name) = (println("PHASE ", name, " ", round(time() - PHASE_START[]; digits = 1), " ", Sys.maxrss() >> 20); PHASE_START[] = time())
using StrictMode, StrictModeTest
StrictMode.assert_enabled()
include(joinpath(@__DIR__, "workload.jl"))

const CONTROL = "control" in ARGS
const GROUP = let g = filter(in(GROUPS), ARGS)
    isempty(g) ? nothing : only(g)
end
const LIST = "list" in ARGS
phase("load")
CONTROL ? run_control_workload() : run_workload(GROUP)
phase("workload")

# The compiled specializations of the methods of the module `PureXC` itself, judged by the value-free
# `:typestable` scan below. The collection is made after the workload and before the proofs, whose
# inference adds specializations of its own. `PureXC.CodeGen`, the code that writes the generated
# functions' and macros' code, is not judged, and neither is the body of a generated function's
# generator (`m.generator.gen` of a method `m` defined with `@generated`): it runs when the function
# is generated, on the argument types as values of type `Any`, and is one call into CodeGen. The
# generated function's own specializations, the code that runs, are judged like any other. A
# specialization is compiled when it has a code instance: `hasmethod` on a signature creates a
# specialization that is never inferred or compiled, and none of those is judged.
const TYPESTABLE_INSTANCES = Core.MethodInstance[]
const TYPESTABLE_COUNTS = (generated = Ref(0), skipped = Ref(0))
let generators = Set{Any}()
    Base.visit(Core.methodtable) do m
        m isa Method && m.module === PureXC && isdefined(m, :generator) && push!(generators, typeof(m.generator.gen))
        return nothing
    end
    Base.visit(Core.methodtable) do m
        m isa Method && m.module === PureXC || return nothing
        body = Base.unwrap_unionall(m.sig).parameters[1] in generators
        for mi in Base.specializations(m)
            mi isa Core.MethodInstance && mi.specTypes isa DataType && isdefined(mi, :cache) || continue
            if body
                TYPESTABLE_COUNTS.skipped[] += 1
            else
                push!(TYPESTABLE_INSTANCES, mi)
                TYPESTABLE_COUNTS.generated[] += isdefined(m, :generator)
            end
        end
        return nothing
    end
end

const P = PureXC
# `:noalloc` is judged only on functions whose names end in `!`.
const NOALLOC_ONLY = r"!$"
only_for(g) = g === :noalloc ? NOALLOC_ONLY : nothing

# The public calls, the input check they run and the per-point loops that evaluate them; the proofs
# analyze the call tree under each. The control adds its allocating function.
const ENTRY_POINTS = (
    "energy_density", "xc_derivatives", "xc_outputs", "xc_evaluate!", "zk", "exx_fraction", "pt2_fractions",
    "_check_inputs", "_evaluate_points!", "_loop_functional", "_evaluate",
)
const PROOF_ONLY = Regex("^(?:" * join(ENTRY_POINTS, "|") * ")\$")

# The failing control of the `:noalloc` gate: a function whose name ends in `!` that allocates.
if CONTROL
    @eval P _control_value!(t::Thresholds) = [t.density][1] * t.density
    Base.invokelatest(P._control_value!, P.Thresholds{Real}(1.0e-15, 1.0e-20, 2.220446049250313e-16))
end
oneline(err) = replace(sprint(showerror, err), '\n' => " | ")

println("POLICY ", join(StrictMode.module_policy(P), ","))
isnothing(GROUP) || println("GROUP ", GROUP)
isnothing(GROUP) || println("FUNCTIONALS ", length(collect(members(GROUP))))

# One functional of each code family stands for it in the proofs: the LDA exchange, the PBE exchange
# (GGA), the TPSS exchange (meta-GGA) and the composite XC of four terms (hybrid).
is_representative(T) = T isa DataType && (
    nameof(T) in (:LDAExchange, :PBEExchange, :TPSSExchange) ||
        (nameof(T) === :XC && length(fieldtype(T, :terms).parameters) >= 4)
)
function proof_signatures(g)
    items = StrictMode._compiled_items(P; guarantees = (g,), only = PROOF_ONLY)
    return [(f, tt) for (f, tt, _) in items if any(is_representative, tt)]
end

for g in (:typestable, :noboxing)
    n = try
        sigs = proof_signatures(g)
        test_signatures(sigs; guarantees = (g,))
        LIST && foreach(s -> println("SIG proof ", g, " ", s), sigs)
        length(sigs)
    catch err
        err isa StrictMode.StrictViolation || rethrow()
        println("FAIL proof ", g, " ", oneline(err))
        0
    end
    println("CHECKED proof ", g, " ", n)
end

# The scan of `audit(P; sweep = true)`, with StrictMode's caches cleared after every `BATCH` signatures:
# that bounds the peak memory, and no verdict depends on what an earlier signature left in them.
const BATCH = 150
function scan_findings(g)
    fs = StrictMode._registered_findings_in(StrictMode._scan_findings, P; guarantees = (g,))
    items = StrictMode._compiled_items(P; guarantees = (g,), only = only_for(g))
    for chunk in Iterators.partition(items, BATCH)
        append!(fs, StrictMode._map_findings(StrictMode._scan_findings, collect(chunk)))
        StrictMode.clear_cache!()
        GC.gc()
    end
    return fs
end

phase("proof")

for g in (:noalloc, :noboxing)
    fs = scan_findings(g)
    for f in fs
        f.status === :fail && println("FAIL scan ", g, " ", f.func, f.signature, " | [✗ ", f.guarantee, " ", f.code, "] ", f.reason)
    end
    LIST && foreach(f -> f.status === :pass && println("SIG scan ", g, " ", f.func, f.signature), fs)
    println("CHECKED scan ", g, " ", count(f -> f.status === :pass, fs))
end

phase("scan")

# The value-free `:typestable` scan of the specializations collected after the workload, with
# StrictMode's caches cleared after every `BATCH` of them.
let n = 0
    for (k, mi) in enumerate(TYPESTABLE_INSTANCES)
        for f in StrictMode.findings(mi.specTypes; guarantees = (:typestable,))
            f.status === :fail && println("FAIL scan typestable ", mi.specTypes, " | ", f.code, " ", f.reason)
        end
        LIST && println("SIG scan typestable ", mi.specTypes)
        n += 1
        if iszero(k % BATCH)
            StrictMode.clear_cache!()
            GC.gc()
        end
    end
    println("CHECKED scan typestable ", n)
    println("GENERATED ", TYPESTABLE_COUNTS.generated[], " SKIPPED ", TYPESTABLE_COUNTS.skipped[])
end
phase("typestable")

# Every function of another package the package adds methods to (the methods `@contract` writes),
# with the guarantees its methods are held to: none of them ends in `!`, so `:noalloc` is not one.
# A method of a function missing here fails the item, so a new one is listed when it is written.
const OTHER_FUNCTIONS = (
    TypeContracts.interface_trait, TypeContracts._contract_specs, TypeContracts._contract_desc,
)
const OTHER_GUARANTEES = (:typestable, :noboxing)
const OTHER_METHODS = Dict{Any, Tuple{Vararg{Symbol}}}(f => OTHER_GUARANTEES for f in OTHER_FUNCTIONS)

# The function of method `m` when the package does not own it, `:swept` for a function the
# package owns, or `:skip` for a method that no listing can name (keyword sorters and
# constructors).
function other_function(m::Method)
    ft = Base.unwrap_unionall(m.sig).parameters[1]
    (ft === typeof(Core.kwcall) || ft <: Type) && return :skip
    isdefined(ft, :instance) || return :skip
    f = ft.instance
    return Base.moduleroot(parentmodule(f)) === P ? :swept : f
end

# The failing control of the listing: a method of a Base function that `OTHER_METHODS` does not list.
CONTROL && @eval P Base.abs2(t::Thresholds) = t.density * t.density
# The failing control of the `other` gates: a method of a listed function, called on thresholds of
# the abstract number type `Real`, which is type-unstable and boxed.
if CONTROL
    @eval P $(TypeContracts).interface_trait(t::Thresholds) = t.density * t.density
    Base.invokelatest(TypeContracts.interface_trait, P.Thresholds{Real}(1.0e-15, 1.0e-20, 2.220446049250313e-16))
end

nother = Dict(g => 0 for g in OTHER_GUARANTEES)
judged = Set{Any}()
Base.visit(Core.methodtable) do m
    m isa Method && Base.moduleroot(m.module) === P || return nothing
    f = other_function(m)
    f in (:skip, :swept) && return nothing
    gs = get(OTHER_METHODS, f, nothing)
    if isnothing(gs)
        println("FAIL unlisted other ", m.sig)
        return nothing
    end
    for mi in Base.specializations(m)
        (mi.specTypes isa DataType && Base.isdispatchtuple(mi.specTypes)) || continue
        sig = (f, Tuple(mi.specTypes.parameters[2:end]))
        push!(judged, f)
        for g in gs
            nother[g] += 1
            try
                test_signatures([sig]; guarantees = (g,))
            catch err
                err isa StrictMode.StrictViolation || rethrow()
                println("FAIL other ", g, " ", mi.specTypes, " | ", oneline(err))
            end
        end
    end
    return nothing
end
for g in OTHER_GUARANTEES
    println("CHECKED other ", g, " ", nother[g])
end
for f in judged
    println("JUDGED other ", nameof(f))
end
phase("other")
