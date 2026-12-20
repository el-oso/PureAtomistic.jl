# Run in a fresh process by the item "StrictMode policy holds in every module": loads the package,
# runs `workload.jl`, then judges every compiled specialization of each module against the policy
# that the end of each module declares: `(:typestable, :noboxing)` for every function, and
# `:noalloc` for the functions whose name ends in `!`. `:typestable` is proved by StrictModeTest
# (JET); `:noboxing` and `:noalloc` are the value-free scans that `@strict_policy` itself applies.
#
# Prints one line per finding and a summary line per module:
#   POLICY <module> <declared guarantees>
#   FAIL <guarantee> <module> <function and signature>
#   CHECKED <module> <typestable signatures> <noboxing signatures> <noalloc signatures>
using StrictMode, StrictModeTest
StrictMode.assert_enabled()
include(joinpath(@__DIR__, "workload.jl"))

const P = PureMLIP
for M in (P, P.Checkpoint, P.Equivariant, P.Tensors, P.Model)
    name = nameof(M)
    println("POLICY ", name, " ", join(StrictMode.module_policy(M), ","))
    ntypestable = try
        length(test_compiled(M; guarantees = (:typestable,)))
    catch err
        err isa StrictMode.StrictViolation || rethrow()
        println("FAIL typestable ", name, " ", replace(sprint(showerror, err), '\n' => " | "))
        0
    end
    passed = Int[]
    for (g, only) in ((:noboxing, nothing), (:noalloc, r"!$"))
        fs = audit(M; sweep = true, guarantees = (g,), only, dispatch_suggest = false)
        for f in fs
            f.status === :fail && println("FAIL ", g, " ", name, " ", f.func, f.signature)
        end
        push!(passed, count(f -> f.status === :pass, fs))
    end
    println("CHECKED ", name, " ", ntypestable, " ", join(passed, " "))
end
