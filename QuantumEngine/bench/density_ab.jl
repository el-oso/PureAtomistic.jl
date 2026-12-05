# Interleaved A/B of `density!` against the version of src/scf/density.jl at the git revision in
# ENV["AB_BASE"] (default HEAD~1 of the checkout), evaluated into a module of its own.
using QuantumEngine, Chairmarks, LinearAlgebra, Random
using QuantumEngine.SCF: EigenWorkspace, density!
BLAS.set_num_threads(1)
const ROOT = dirname(dirname(@__DIR__))
const BASE = get(ENV, "AB_BASE", "HEAD~1")
module Old
    using QuantumEngine.SCF: EigenWorkspace, SCFOptions, _check_square
    using QuantumEngine.Errors: @msg, NumericalError
end
Base.include_string(Old, read(`git -C $ROOT show $BASE:QuantumEngine/src/scf/density.jl`, String), "old_density.jl")
med(v) = (s = sort(v); s[cld(length(s), 2)])
for (n, q) in ((13, 5), (66, 21))
    rng = MersenneTwister(1)
    C = Matrix(qr(randn(rng, n, n)).Q)
    occ = [k <= q ? 2.0 : 0.0 for k in 1:n]
    ws = EigenWorkspace{Float64}(n)
    P, Po = zeros(n, n), zeros(n, n)
    density!(P, C, occ, ws)
    Old.density!(Po, C, occ, ws)
    println("n=$n: max |new − old| = ", maximum(abs, P - Po), " at ", [Tuple(I) for I in findall(P .!= Po)][1:min(end, 12)], " of ", count(P .!= Po))
    tn, to = Float64[], Float64[]
    for round in 1:20
        b1 = @be Old.density!(Po, C, occ, ws) evals = 1 samples = 1000 seconds = Inf
        b2 = @be density!(P, C, occ, ws) evals = 1 samples = 1000 seconds = Inf
        append!(to, [s.time for s in b1.samples])
        append!(tn, [s.time for s in b2.samples])
    end
    mo, mn = med(to) * 1.0e9, med(tn) * 1.0e9
    println("n=$n q=$q: old $(round(mo; digits = 1)) ns, new $(round(mn; digits = 1)) ns, speed-up old/new $(round(mo / mn; digits = 3))")
    flush(stdout)
end
# The largest difference on the core-guess orbitals of the gate's water and benzene in 6-31G.
include(joinpath(@__DIR__, "common.jl"))
for (case, nocc) in (("water", 5), ("benzene", 21))
    mol = case_molecule(case)
    C = core_guess(QuantumEngine.Basis.build_basis(mol, "6-31g"), mol, nocc).C
    n = size(C, 1)
    occ = [k <= nocc ? 2.0 : 0.0 for k in 1:n]
    ws = EigenWorkspace{Float64}(n)
    P, Po = density!(zeros(n, n), C, occ, ws), Old.density!(zeros(n, n), C, occ, ws)
    println("$case (n = $n): differing entries ", count(P .!= Po), ", max |new − old| = ", maximum(abs, P - Po), ", max |P| = ", maximum(abs, P))
end
