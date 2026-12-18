# StrictModeTest `test_signatures` (:typestable, :noboxing) on every function of the module of
# `becke_ab.jl`, run by `becke_ab.sh` before any timing; exits with status 1 on a finding.
#
#     julia --project=QuantumEngine/bench QuantumEngine/test/scans/becke_ab_check.jl
include(joinpath(@__DIR__, "becke_ab.jl"))
using StrictModeTest: test_signatures

let path = joinpath(@__DIR__, "..", "..", "bench", "oracle_cases", "water.xyz")
    M = typeof(BeckeAB.case_molecule(read(path, String), path))
    sigs = Any[
        (BeckeAB.case_molecule, (String, String)),
        (BeckeAB.ab_case, (M, Int)),
        (BeckeAB.median_ns, (Vector{Int},)),
    ]
    results = try
        test_signatures(sigs; guarantees = (:typestable, :noboxing))
    catch e
        showerror(stderr, e)
        println(stderr)
        exit(1)
    end
    all(r -> r.status === :pass, results) || exit(1)
    println("becke_ab_check: ", length(results), " signatures pass (:typestable, :noboxing)")
end
