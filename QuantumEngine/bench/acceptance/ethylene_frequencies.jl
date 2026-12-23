# The harmonic frequencies of ethylene in HF/6-31G* against Table I of J. A. Pople, R. Krishnan, H. B. Schlegel and
# J. S. Binkley, Int. J. Quantum Chem. Symp. 13, 225 (1979), doi:10.1002/qua.560160825: a published result of another program
# for the whole path from the optimized geometry to the frequencies.
#
#     julia -t 4 --project=QuantumEngine/bench QuantumEngine/bench/acceptance/ethylene_frequencies.jl
#
# The tolerance of each frequency is fixed before the comparison and printed first. It has three parts:
#   0.05 cm⁻¹        half a unit of the printed digit;
#   the geometry     both optima round to the printed one (r_CC to 0.0005 Å, r_CH to 0.0005 Å, the angle HCH to 0.05°), so the two
#                    frequencies differ by at most the spread over that box, taken from its eight corners;
#   1e-5 relative    an allowance for the physical constants of the time.
# The first part of the script fails when the optimum found here does not round to the printed geometry, since the second
# part of the tolerance then has no basis. QuantumEngine's 6-31G* has Cartesian d functions, and its masses are those of ¹²C
# and ¹H; the paper states neither. The table is compared in ascending order, without its symmetry labels.
using QuantumEngine, LinearAlgebra, Printf
using QuantumEngine.Geometry: Geometry, OptimizationOptions, RICOptimizer
using QuantumEngine.Gradients: Evaluator
using QuantumEngine.SCF: HartreeFock, PackedJK, SCFOptions
using QuantumEngine.Units: ANGSTROM_TO_BOHR
using QuantumEngine.Vibrations: analyze, hessian

const PRINTED = (; r_cc = 1.317, r_ch = 1.076, hch = 116.4)
const HALF_DIGIT = (0.0005, 0.0005, 0.05)
const TABLE_HF = sort([897.0, 1099.4, 1095.0, 1154.9, 1352.5, 1496.9, 1610.2, 1856.2, 3320.9, 3344.2, 3394.6, 3420.7])

# Planar D2h ethylene: the C=C bond along z, the hydrogens in the xz plane; lengths in Å, the angle in degrees.
function ethylene(r_cc, r_ch, hch)
    z, x = r_cc / 2 + r_ch * cosd(hch / 2), r_ch * sind(hch / 2)
    at = [("C", 0.0, r_cc / 2), ("C", 0.0, -r_cc / 2), ("H", x, z), ("H", -x, z), ("H", x, -z), ("H", -x, -z)]
    return Molecule([Atom(s, ANGSTROM_TO_BOHR .* [x, 0.0, z]) for (s, x, z) in at])
end

# The bond lengths (Å) and the angle (degrees) of the geometry `X` (3 × 6, bohr) in the atom order of `ethylene`.
function parameters(X)
    a, b = X[:, 3] - X[:, 1], X[:, 4] - X[:, 1]
    return (;
        r_cc = norm(X[:, 1] - X[:, 2]) / ANGSTROM_TO_BOHR, r_ch = norm(a) / ANGSTROM_TO_BOHR,
        hch = acosd(dot(a, b) / (norm(a) * norm(b))),
    )
end

function main()
    nw = Threads.nthreads()
    evaluator() = Evaluator(HartreeFock(PackedJK()), "6-31g*"; scf_options = SCFOptions(; energy_tol = 1.0e-10, max_iterations = 200), nworkers = nw)
    frequencies(mol) = (hr = hessian(evaluator(), mol; dipole = false); (sort(analyze(hr, mol).frequencies_cm), hr))
    t = time()
    opts = OptimizationOptions{Float64}(; grad_tol = 1.0e-6, rms_grad_tol = 1.0e-6, energy_tol = 1.0e-10)
    res = Geometry.optimize(evaluator(), ethylene(values(PRINTED)...); optimizer = RICOptimizer{Float64}(), options = opts)
    res.converged || error("the optimization did not converge")
    p = parameters(res.geometry)
    @printf("optimum: r_CC %.6f Å, r_CH %.6f Å, HCH %.4f°, energy %.10f Ha, %d steps\n", p.r_cc, p.r_ch, p.hch, res.energy, res.steps)
    all(abs.(values(p) .- values(PRINTED)) .<= HALF_DIGIT) ||
        error("the optimum does not round to the printed geometry $PRINTED")
    boxes = [first(frequencies(ethylene((values(PRINTED) .+ (i, j, k) .* HALF_DIGIT)...))) for i in (-1, 1), j in (-1, 1), k in (-1, 1)]
    spread = [maximum(f[m] for f in boxes) - minimum(f[m] for f in boxes) for m in eachindex(TABLE_HF)]
    ν, hr = frequencies(ethylene(values(p)...))
    tol = 0.05 .+ spread .+ 1.0e-5 .* ν
    println("tolerances (cm⁻¹): ", join((@sprintf("%.2f", x) for x in tol), ", "))
    println("largest gradient component at the optimum: ", maximum(abs, hr.gradient), " Ha/bohr")
    println("| Pople et al. 1979 | QuantumEngine | difference | tolerance |\n|---|---|---|---|")
    for m in eachindex(TABLE_HF)
        @printf("| %.1f | %.2f | %+.2f | %.2f |\n", TABLE_HF[m], ν[m], ν[m] - TABLE_HF[m], tol[m])
    end
    outside = count(abs.(ν .- TABLE_HF) .> tol)
    @printf("%d of %d frequencies outside the tolerance; %.1f s\n", outside, length(TABLE_HF), time() - t)
    return outside
end

exit(main() == 0 ? 0 : 1) # noidiom
