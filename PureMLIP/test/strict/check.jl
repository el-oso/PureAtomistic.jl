# Run in a fresh process by the item "StrictMode policy holds in every module": loads the package,
# runs `workload.jl`, then judges every compiled specialization of each module against the policy
# that the end of each module declares: `(:typestable, :noboxing)` for every function, and
# `:noalloc` for the functions whose name ends in `!`, by StrictMode's scan (`audit` with
# `sweep = true`), each guarantee on its own. A finding is a failure; no proof clears one.
#
# Prints one line per finding and a summary line per module:
#   POLICY <module> <declared guarantees>
#   FAIL <guarantee> <module> <function and signature>
#   CHECKED <module> <typestable signatures> <noboxing signatures> <noalloc signatures>
#   UNJUDGED <findings that the scan could not establish>
using StrictMode, StrictModeTest
StrictMode.assert_enabled()
include(joinpath(@__DIR__, "workload.jl"))

const P = PureMLIP
const BANG = r"!$"
has_bang(M) = any(n -> occursin(BANG, string(n)) && isdefined(M, n) && getfield(M, n) isa Function, names(M; all = true))
unjudged = 0
for M in (P, P.Checkpoint, P.Equivariant, P.Tensors, P.Model)
    name = nameof(M)
    println("POLICY ", name, " ", join(StrictMode.module_policy(M), ","))
    passed = Int[]
    # The sweep of `:noalloc` is scoped to the names ending in `!`, and a scope that matches nothing is an error.
    for (g, only) in ((:typestable, nothing), (:noboxing, nothing), (:noalloc, BANG))
        if g === :noalloc && !has_bang(M)
            push!(passed, 0)
            continue
        end
        fs = audit(M; sweep = true, guarantees = (g,), only, dispatch_suggest = false)
        for f in fs
            f.status === :fail && println("FAIL ", g, " ", name, " ", f.func, f.signature, " | [✗ ", f.guarantee, " ", f.code, "] ", f.reason)
        end
        global unjudged += count(f -> f.code === :SM0207, fs)
        push!(passed, count(f -> f.status === :pass, fs))
    end
    println("CHECKED ", name, " ", join(passed, " "))
end
println("UNJUDGED ", unjudged)
