# Run in a fresh process by the items "StrictMode policy holds in PureXC" (no argument),
# "StrictMode scan holds in PureXC" (argument `scan`) and "StrictMode gates reject the failing control"
# (argument `control`): loads the package, runs the workload of `workload.jl` (with `control`, the
# failing control's workload instead, a method of an unlisted Base function, `abs2`, and a
# type-unstable method of a listed function), then judges the package with two engines. The scan runs
# only with `scan` or `control`; the proofs and the methods of other packages always run.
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
# The methods the package adds to functions it does not own are judged afterwards, each compiled
# specialization against the guarantees `OTHER_METHODS` lists for it (`:typestable` and
# `:noboxing`), with JET and AllocCheck (`test_signatures`).
#
# Prints one line per finding and a summary line per gate. Each finding's text carries the guarantee
# and code the finding itself reports, as `[✗ <guarantee> <code>]`:
#   POLICY <declared guarantees>
#   FAIL <engine> <guarantee> <finding>
#   CHECKED <engine> <guarantee> <judged signatures>
#   FAIL other <guarantee> <specialization> | <finding>
#   FAIL unlisted other <method signature>
#   CHECKED other <guarantee> <specializations>
#   JUDGED other <function>                      (each function of OTHER_METHODS with a specialization)
using StrictMode, StrictModeTest
StrictMode.assert_enabled()
include(joinpath(@__DIR__, "workload.jl"))

const CONTROL = "control" in ARGS
const SCAN = CONTROL || FULL_WORKLOAD
const T0 = time()
phase(name) = println("PHASE ", name, " ", round(time() - T0; digits = 1), " ", Sys.maxrss() >> 20)
CONTROL ? run_control_workload() : run_workload()
phase("workload")

const P = PureXC

# The value-free `:typestable` scan (scan.jl) of the instances the workload compiled, before the proofs run.
# The control skips it.
SCAN && !CONTROL && include(joinpath(@__DIR__, "scan.jl"))
SCAN && phase("instances")

# `:noalloc` is judged only on functions whose names end in `!`.
const NOALLOC_ONLY = r"!$"
only_for(g) = g === :noalloc ? NOALLOC_ONLY : nothing

# The public calls, the input check they run and the per-point loops that evaluate them; the proofs
# analyze the call tree under each. The control adds its allocating function.
const ENTRY_POINTS = (
    "energy_density", "xc_derivatives", "xc_outputs", "xc_evaluate!", "zk", "exx_fraction", "pt2_fractions",
    "_check_inputs", "_evaluate_points!", "_loop_functional", "_evaluate", "xc_potential!", "nlc_prepare!", "nlc_accumulate!", "nlc_evaluate!",
)
# The entry points whose argument types are not those of a functional; every compiled specialization of them is judged.
const ANY_TYPES = ("xc_potential!", "nlc_prepare!", "nlc_accumulate!", "nlc_evaluate!")
const PROOF_ONLY = Regex("^(?:" * join(ENTRY_POINTS, "|") * ")\$")

# The failing control of the `:noalloc` gate: a function whose name ends in `!` that allocates.
if CONTROL
    @eval P _control_value!(t::Thresholds) = [t.density][1] * t.density
    Base.invokelatest(P._control_value!, P.Thresholds{Real}(1.0e-15, 1.0e-20, 2.220446049250313e-16))
end
oneline(err) = replace(sprint(showerror, err), '\n' => " | ")

println("POLICY ", join(StrictMode.module_policy(P), ","))

# One functional of each code family stands for it in the proofs: the LDA exchange, the PBE exchange
# (GGA), the TPSS exchange (meta-GGA) and the composite XC of four terms (hybrid).
is_representative(T) = T isa DataType && (
    nameof(T) in (:LDAExchange, :PBEExchange, :TPSSExchange) ||
        (nameof(T) === :XC && length(fieldtype(T, :terms).parameters) >= 4)
)
function proof_signatures(g)
    items = StrictMode._compiled_items(P; guarantees = (g,), only = PROOF_ONLY)
    return [(f, tt) for (f, tt, _) in items if any(is_representative, tt) || string(nameof(f)) in ANY_TYPES]
end

for g in (:typestable, :noboxing)
    n = try
        sigs = proof_signatures(g)
        test_signatures(sigs; guarantees = (g,))
        length(sigs)
    catch err
        err isa StrictMode.StrictViolation || rethrow()
        println("FAIL proof ", g, " ", oneline(err))
        0
    end
    println("CHECKED proof ", g, " ", n)
    phase("proof $g")
end

# The scan of `audit(P; sweep = true)`, in batches: StrictMode's memos are cleared between them, which
# bounds the peak memory, and no verdict depends on what an earlier judgment left in them.
const SCAN_BATCH = 1000
function scan_findings(g)
    fs = audit(P; guarantees = (g,), dispatch_suggest = false)
    items = StrictMode._compiled_items(P; guarantees = (g,), only = only_for(g))
    for batch in Iterators.partition(items, SCAN_BATCH)
        append!(fs, StrictMode._map_findings(StrictMode._scan_findings, batch))
        StrictMode.clear_cache!()
        GC.gc()
    end
    return fs
end

for g in (SCAN ? (:noalloc, :noboxing) : ())
    fs = scan_findings(g)
    for f in fs
        f.status === :fail && println("FAIL scan ", g, " ", f.func, f.signature, " | [✗ ", f.guarantee, " ", f.code, "] ", f.reason)
    end
    println("CHECKED scan ", g, " ", count(f -> f.status === :pass, fs))
    phase("scan $g")
end

# Every function of another package the package adds methods to (the methods `@contract` writes, the array
# methods of the block vectors of vdW-DF), with the guarantees its methods are held to.
# A method of a function missing here fails the item, so a new one is listed when it is written.
const OTHER_FUNCTIONS = (
    TypeContracts.interface_trait, TypeContracts._contract_specs, TypeContracts._contract_desc,
    size, getindex, setindex!,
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
phase("other")
for g in OTHER_GUARANTEES
    println("CHECKED other ", g, " ", nother[g])
end
for f in judged
    println("JUDGED other ", nameof(f))
end
