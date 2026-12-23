# Run in a fresh process by the items "StrictMode policy holds in PureTaylor" (no argument) and
# "StrictMode gates reject the failing control" (argument `control`): loads the package, runs the
# workload of `workload.jl` (with `control`, the failing control's workload instead, and a method
# of an unlisted Base function), then judges every compiled specialization of the package with
# StrictMode's scan (`audit` with `sweep = true`), each guarantee on its own. A finding is a
# failure: the scan judges, and no proof clears a finding.
#
# The module sweep judges the functions the package owns. The methods it adds to functions it does
# not own are judged afterwards, each compiled specialization against the guarantees
# `OTHER_METHODS` lists for it, by the scan (`findings`).
#
# Prints one line per finding and a summary line per gate. Each finding's text carries the guarantee
# and code the finding itself reports, as `[✗ <guarantee> <code>]`:
#   POLICY <declared guarantees>
#   FAIL scan <guarantee> <finding>
#   CHECKED scan <guarantee> <judged signatures>
#   UNJUDGED <findings that the scan could not establish>
#   FAIL other <guarantee> <specialization> | <finding>
#   FAIL unlisted other <method signature>
#   CHECKED other <guarantee> <specializations>
#   JUDGED other <function>                      (each function of OTHER_METHODS with a specialization)
using StrictMode, StrictModeTest
StrictMode.assert_enabled()
include(joinpath(@__DIR__, "workload.jl"))

const CONTROL = "control" in ARGS
CONTROL ? run_control_workload() : run_workload()

const P = PureTaylor
const GUARANTEES = (:typestable, :noalloc, :noboxing)

println("POLICY ", join(StrictMode.module_policy(P), ","))

unjudged = 0
for g in GUARANTEES
    fs = audit(P; sweep = true, guarantees = (g,), dispatch_suggest = false)
    for f in fs
        f.status === :fail && println("FAIL scan ", g, " ", f.func, f.signature, " | [✗ ", f.guarantee, " ", f.code, "] ", f.reason)
    end
    global unjudged += count(f -> f.code === :SM0207, fs)
    println("CHECKED scan ", g, " ", count(f -> f.status === :pass, fs))
end
println("UNJUDGED ", unjudged)

# Every Base function the package adds methods to, with the guarantees its methods are held to. A
# method of a function missing here fails the item, so a new one is listed when it is written.
const OTHER_FUNCTIONS = (
    +, -, *, /, inv, ^, Base.literal_pow, sqrt, cbrt, exp, expm1, log, log1p, atan,
    sin, cos, tan, asin, acos, sinh, cosh, tanh, asinh, acosh, atanh, zero, one, isfinite, isnan,
    convert, promote_rule, float, <, <=, ==, isless, floor,
)
const OTHER_METHODS = Dict{Any, Tuple{Vararg{Symbol}}}(f => GUARANTEES for f in OTHER_FUNCTIONS)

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
CONTROL && @eval P Base.abs2(a::Taylor) = a * a

nother = Dict(g => 0 for g in GUARANTEES)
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
            fs = findings(sig...; guarantees = (g,))
            isempty(fs) && println("FAIL other ", g, " ", mi.specTypes, " | not judged")
            nother[g] += count(x -> x.status === :pass, fs)
            for x in fs
                x.status === :pass || println("FAIL other ", g, " ", mi.specTypes, " | [✗ ", x.guarantee, " ", x.code, "] ", x.reason)
            end
        end
    end
    return nothing
end
for g in GUARANTEES
    println("CHECKED other ", g, " ", nother[g])
end
for f in judged
    println("JUDGED other ", nameof(f))
end
