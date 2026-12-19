# The strict check, run in the test process by the items of `test/strict_tests.jl`:
# `StrictCheck.strict_check(io, M; ...)` judges the module `M` (`PureXC`, or `ControlModule`, the
# failing control) after its workload (`workload.jl`; `control.jl`) has compiled its specializations,
# with two engines. `StrictCheck.instance_scan` (`scan.jl`) adds the value-free `:typestable` scan of
# every compiled instance of the package.
#
# The scan that `@strict_policy` itself applies (`audit` with `sweep = true`) judges `:noalloc` and
# `:noboxing` on every compiled specialization of the module. The proof (JET for `:typestable`,
# AllocCheck for `:noboxing`, through `test_signatures`) judges the compiled specializations of the
# entry points, which cover the call tree under each, for one functional of each code family
# (`is_representative`). `:noalloc` is judged only on functions whose names end in `!`, as the package
# policy states, and only by the scan here: `xc_evaluate!` and `_evaluate_points!` carry
# `@test_noalloc` proofs in the array, hybrid, TPSS and SCAN test items.
#
# The methods the module adds to functions it does not own are judged afterwards, each compiled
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
module StrictCheck
using PureXC, StrictMode, StrictModeTest
using TypeContracts: TypeContracts

include("workload.jl")
include("control.jl")
include("scan.jl")

phase(io, t0, name) = println(io, "PHASE ", name, " ", round(time() - t0; digits = 1), " ", Sys.maxrss() >> 20)

# `:noalloc` is judged only on functions whose names end in `!`.
const NOALLOC_ONLY = r"!$"
only_for(g) = g === :noalloc ? NOALLOC_ONLY : nothing

# The public calls, the input check they run and the per-point loops that evaluate them; the proofs
# analyze the call tree under each. The control's `energy_density` is the one it shares.
const ENTRY_POINTS = (
    "energy_density", "xc_derivatives", "xc_outputs", "xc_evaluate!", "zk", "exx_fraction", "pt2_fractions",
    "_check_inputs", "_evaluate_points!", "_loop_functional", "_evaluate",
)
const PROOF_ONLY = Regex("^(?:" * join(ENTRY_POINTS, "|") * ")\$")

# One functional of each code family stands for it in the proofs: the LDA exchange, the PBE exchange
# (GGA), the TPSS exchange (meta-GGA) and the composite XC of four terms (hybrid).
is_representative(T) = T isa DataType && (
    nameof(T) in (:LDAExchange, :PBEExchange, :TPSSExchange) ||
        (nameof(T) === :XC && length(fieldtype(T, :terms).parameters) >= 4)
)
# The control's type.
is_control(T) = T isa DataType && nameof(T) === :Thresholds && parentmodule(T) === ControlModule

# Every function of another package the package adds methods to (the methods `@contract` writes),
# with the guarantees its methods are held to: none of them ends in `!`, so `:noalloc` is not one.
# A method of a function missing here fails the item, so a new one is listed when it is written.
const OTHER_FUNCTIONS = (
    TypeContracts.interface_trait, TypeContracts._contract_specs, TypeContracts._contract_desc,
)
const OTHER_GUARANTEES = (:typestable, :noboxing)
const OTHER_METHODS = Dict{Any, Tuple{Vararg{Symbol}}}(f => OTHER_GUARANTEES for f in OTHER_FUNCTIONS)

oneline(err) = replace(sprint(showerror, err), '\n' => " | ")

# Whether `mod` is `M` or a submodule of it.
function within(M::Module, mod::Module)
    while true
        mod === M && return true
        p = parentmodule(mod)
        p === mod && return false
        mod = p
    end
end

# The function of method `m` when `M` does not own it, `:swept` for a function `M` owns, or `:skip`
# for a method that no listing can name (keyword sorters and constructors).
function other_function(M::Module, m::Method)
    ft = Base.unwrap_unionall(m.sig).parameters[1]
    (ft === typeof(Core.kwcall) || ft <: Type) && return :skip
    isdefined(ft, :instance) || return :skip
    f = ft.instance
    return within(M, parentmodule(f)) ? :swept : f
end

# The scan of `audit(M; sweep = true)`, in batches: StrictMode's memos are cleared between them, which
# bounds the peak memory, and no verdict depends on what an earlier judgment left in them.
const SCAN_BATCH = 1000
function scan_findings(M::Module, g)
    fs = audit(M; guarantees = (g,), dispatch_suggest = false)
    items = StrictMode._compiled_items(M; guarantees = (g,), only = only_for(g))
    for batch in Iterators.partition(items, SCAN_BATCH)
        append!(fs, StrictMode._map_findings(StrictMode._scan_findings, batch))
        StrictMode.clear_cache!()
        GC.gc()
    end
    return fs
end

function strict_check(io::IO, M::Module; representative = is_representative, other_methods = OTHER_METHODS)
    t0 = time()
    println(io, "POLICY ", join(StrictMode.module_policy(M), ","))

    for g in (:typestable, :noboxing)
        n = try
            items = StrictMode._compiled_items(M; guarantees = (g,), only = PROOF_ONLY)
            sigs = [(f, tt) for (f, tt, _) in items if any(representative, tt)]
            test_signatures(sigs; guarantees = (g,))
            length(sigs)
        catch err
            err isa StrictMode.StrictViolation || rethrow()
            println(io, "FAIL proof ", g, " ", oneline(err))
            0
        end
        println(io, "CHECKED proof ", g, " ", n)
        phase(io, t0, "proof $g")
    end

    for g in (:noalloc, :noboxing)
        fs = scan_findings(M, g)
        for f in fs
            f.status === :fail && println(io, "FAIL scan ", g, " ", f.func, f.signature, " | [✗ ", f.guarantee, " ", f.code, "] ", f.reason)
        end
        println(io, "CHECKED scan ", g, " ", count(f -> f.status === :pass, fs))
        phase(io, t0, "scan $g")
    end

    nother = Dict(g => 0 for g in OTHER_GUARANTEES)
    judged = Set{Any}()
    Base.visit(Core.methodtable) do m
        m isa Method && within(M, m.module) || return nothing
        f = other_function(M, m)
        f in (:skip, :swept) && return nothing
        gs = get(other_methods, f, nothing)
        if isnothing(gs)
            println(io, "FAIL unlisted other ", m.sig)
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
                    println(io, "FAIL other ", g, " ", mi.specTypes, " | ", oneline(err))
                end
            end
        end
        return nothing
    end
    phase(io, t0, "other")
    for g in OTHER_GUARANTEES
        println(io, "CHECKED other ", g, " ", nother[g])
    end
    for f in judged
        println(io, "JUDGED other ", nameof(f))
    end
    return nothing
end

# The package: its workload, the value-free scan of its compiled instances, and the check.
function package_check(io::IO)
    run_workload()
    instance_scan(io, PureXC)
    strict_check(io, PureXC)
    return nothing
end

# The failing control.
function control_check(io::IO)
    ControlModule.run_control_workload()
    strict_check(io, ControlModule; representative = is_control)
    return nothing
end
end
