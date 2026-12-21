# The route-A probe (SCF on Taylor positions, `test/scans/ad_scf_probe_dual.jl`) against the
# route-B probe (`test/scans/ad_scf_probe_b.jl`) on H₂ and water RHF/STO-3G at their minima, in
# one warm process: per round, Chairmarks medians of each arm, arms alternated over three rounds.
# Also the parts of route A, the step-06 Evaluator (SCF + gradient) and the Float64 SCF, and
# route A's Hessian and frequencies against `response_tol`.
#
#     julia --project=QuantumEngine/bench -t 1,0 QuantumEngine/bench/ad_scf_probe_dual_bench.jl
using QuantumEngine, Chairmarks
using LinearAlgebra: norm
using QuantumEngine.Units: ANGSTROM_TO_BOHR
using QuantumEngine.Gradients: Evaluator
using QuantumEngine.SCF: HartreeFock, PackedJK
include(joinpath(pkgdir(QuantumEngine), "test", "scans", "ad_scf_probe_dual.jl"))

module ProbeDualBench
    using QuantumEngine
    using LinearAlgebra: Symmetric, eigvals, norm
    using QuantumEngine.SCF: SCFOptions, HartreeFock, PackedJK, RestrictedReference, run_scf
    using StrictMode: @strict_policy
    using ..ADSCFProbeDual.ADSCFProbeB: probe_hessian_b

    const OPTIONS = SCFOptions(; energy_tol = 1.0e-10)

    "Route B: the SCF at the 1e-10 mapping, then the CPHF Hessian."
    function route_b(mol)
        bs = build_basis(mol, "sto-3g")
        r = run_scf(RestrictedReference(), mol, bs, HartreeFock(PackedJK()); options = OPTIONS)
        return probe_hessian_b(mol, bs, r.mo_coefficients[1], r.mo_energies[1], r.n_alpha, r.fock[1])
    end

    "The Float64 SCF of route B, with its basis build."
    scf64(mol) = run_scf(RestrictedReference(), mol, build_basis(mol, "sto-3g"), HartreeFock(PackedJK()); options = OPTIONS)

    function median(x)
        s = sort(x)
        n = length(s)
        return isodd(n) ? s[(n + 1) ÷ 2] : (s[n ÷ 2] + s[n ÷ 2 + 1]) / 2
    end

    "Harmonic frequencies (cm⁻¹, signed) of the symmetrized Hessian `H` of `mol`."
    function frequencies(H, mol)
        m = [a.mass * 1822.888486 for a in mol.atoms for _ in 1:3]
        λ = eigvals(Symmetric(((H .+ H') ./ 2) ./ sqrt.(m * m')))
        return sign.(λ) .* sqrt.(abs.(λ)) .* 219474.63
    end

    @strict_policy (:typestable, :noboxing)
    @strict_policy :noalloc only = r"!$"
end

using .ProbeDualBench: route_b, scf64, median, frequencies
const D = ADSCFProbeDual
med(b) = median([s.time for s in b.samples])

println("check_bounds = ", Base.JLOptions().check_bounds, ", threads = ", Threads.nthreads())
h2 = Molecule([Atom("H", [0.0, 0.0, -0.67300538]), Atom("H", [0.0, 0.0, 0.67300538])])
water = Molecule(
    [
        Atom("O", [0.0, 0.0, 0.1501679646] .* ANGSTROM_TO_BOHR),
        Atom("H", [0.0, 0.7580805817, -0.4856339823] .* ANGSTROM_TO_BOHR),
        Atom("H", [0.0, -0.7580805817, -0.4856339823] .* ANGSTROM_TO_BOHR),
    ]
)
for (name, mol, C) in (("h2", h2, Val(6)), ("water", water, Val(9)))
    ev = Evaluator(HartreeFock(PackedJK()), "sto-3g"; scf_options = ProbeDualBench.OPTIONS)
    a8 = D.probe_hessian_dual(mol; chunk = C, response_tol = 1.0e-8)
    a11 = D.probe_hessian_dual(mol; chunk = C, response_tol = 1.0e-11)
    rb = route_b(mol)
    ev(mol)
    r = scf64(mol)
    for round in 1:3
        bA8 = @be D.probe_hessian_dual(mol; chunk = C, response_tol = 1.0e-8) evals = 1 samples = 15 seconds = 60
        bB = @be route_b(mol) evals = 1 samples = 15 seconds = 60
        bA11 = @be D.probe_hessian_dual(mol; chunk = C, response_tol = 1.0e-11) evals = 1 samples = 15 seconds = 60
        println(name, " round ", round, ": route A (1e-8) ", med(bA8), " s; route B ", med(bB), " s; route A (1e-11) ", med(bA11), " s")
    end
    bG = @be ev(mol) evals = 1 samples = 15 seconds = 60
    bS = @be scf64(mol) evals = 1 samples = 15 seconds = 60
    println(name, ": Evaluator (SCF + gradient) ", med(bG), " s; Float64 SCF with basis ", med(bS), " s, ", r.iterations, " iterations")
    for tol in (1.0e-8, 1.0e-11)
        p = reduce(hcat, [D.probe_hessian_dual(mol; chunk = C, response_tol = tol).parts for _ in 1:7])
        q = D.probe_hessian_dual(mol; chunk = C, response_tol = tol)
        println(name, ": route A at ", tol, ": iterations ", q.iterations, "; parts [reference SCF, Taylor SCF, fixed-density, assembly] ", [median(p[i, :]) for i in 1:4])
    end
    f10 = frequencies(D.probe_hessian_dual(mol; chunk = C, response_tol = 1.0e-10).H, mol)
    for tol in (1.0e-6, 1.0e-7, 1.0e-8, 1.0e-9, 1.0e-10, 1.0e-11, 1.0e-12)
        q = D.probe_hessian_dual(mol; chunk = C, response_tol = tol)
        println(
            name, ": response_tol ", tol, ": iterations ", q.iterations, ", asym ", q.asym, " (1e3 eps ‖H‖ = ",
            1.0e3 * eps() * norm(q.H), "), max|H − H_B| ", maximum(abs, q.H .- rb.H),
            ", max|Δν| against 1e-10 ", maximum(abs, frequencies(q.H, mol) .- f10), " cm⁻¹"
        )
    end
end
