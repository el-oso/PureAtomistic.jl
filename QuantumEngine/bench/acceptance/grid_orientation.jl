# How far the orientation of a molecule moves its Kohn–Sham frequencies: hydrogen peroxide, whose torsion is soft, in
# PBE/6-31G* in three orientations, on the default grid (75 shells, 302 angular points) and on one with 99 shells and 770
# angular points. The grid levels above 1 add shells only, and it is the angular part that depends on the orientation.
#
#     julia -t 4 --project=QuantumEngine/bench QuantumEngine/bench/acceptance/grid_orientation.jl
#
# The atomic grids are shifted to the atoms and not turned with the molecule, so the energy depends slightly on the
# orientation. The geometry is optimized once per grid in the first orientation and turned as a rigid body for the others;
# the spread of a frequency over the orientations is the size of the effect.
using QuantumEngine, LinearAlgebra, Printf
using QuantumEngine.DFT: AtomicGridSpec, grid_level_spec, resolve_functional
using QuantumEngine.Geometry: Geometry, OptimizationOptions, RICOptimizer
using QuantumEngine.Gradients: Evaluator
using QuantumEngine.SCF: KohnSham, PackedJK, SCFOptions
using QuantumEngine.Units: ANGSTROM_TO_BOHR
using QuantumEngine.Vibrations: analyze, hessian

const GRIDS = (("default (75, 302)", grid_level_spec(1)), ("(99, 770)", AtomicGridSpec(99, 770)))

# The rotation by the angle `θ` (radians) about the axis `u`.
function rotation(u, θ)
    n = normalize(u)
    K = [0.0 -n[3] n[2]; n[3] 0.0 -n[1]; -n[2] n[1] 0.0]
    return I + sin(θ) * K + (1 - cos(θ)) * K^2
end
const ORIENTATIONS = (rotation([1.0, 0.0, 0.0], 0.0), rotation([1.0, 2.0, 3.0], 0.7), rotation([-2.0, 1.0, 0.5], 1.9))

# O–O along z, both O–H bonds at `a` degrees to it, the torsion `t` degrees; lengths in Å.
function peroxide(; oo = 1.46, oh = 0.98, a = 100.0, t = 118.0)
    h(φ, z0, s) = [oh * sind(a) * cosd(φ), oh * sind(a) * sind(φ), z0 + s * oh * cosd(a)]
    at = [("O", [0.0, 0.0, 0.0]), ("O", [0.0, 0.0, oo]), ("H", h(0.0, 0.0, 1)), ("H", h(t, oo, -1))]
    return Molecule([Atom(s, ANGSTROM_TO_BOHR .* x) for (s, x) in at])
end
turned(X, R) = Molecule([Atom(s, R * X[:, k]) for (k, s) in enumerate(("O", "O", "H", "H"))])

function main()
    nw = Threads.nthreads()
    for (name, grid) in GRIDS
        method = KohnSham(resolve_functional(Val(:pbe), Float64), PackedJK(); grid)
        evaluator() = Evaluator(method, "6-31g*"; scf_options = SCFOptions(; energy_tol = 1.0e-10, max_iterations = 200), nworkers = nw)
        opts = OptimizationOptions{Float64}(; grad_tol = 1.0e-5, rms_grad_tol = 1.0e-5, energy_tol = 1.0e-9, max_steps = 200)
        res = Geometry.optimize(evaluator(), peroxide(); optimizer = RICOptimizer{Float64}(), options = opts)
        println("grid ", name, ": ", res.steps, " steps, last energies ", last(res.energies, 3))
        res.converged || error("the optimization on the grid $name did not converge")
        runs = map(ORIENTATIONS) do R
            hr = hessian(evaluator(), turned(res.geometry, R); dipole = false)
            va = analyze(hr, turned(res.geometry, R))
            all_modes = analyze(hr, turned(res.geometry, R); project = false)
            (; ν = va.frequencies_cm, raw = all_modes.frequencies_cm, E = hr.energy, g = maximum(abs, hr.gradient))
        end
        @printf("grid %s: energies differ by %.1e Ha, largest gradient component %.1e Ha/bohr\n", name, maximum(r.E for r in runs) - minimum(r.E for r in runs), maximum(r.g for r in runs))
        println("| mode | orientation 1 | 2 | 3 | spread |\n|---|---|---|---|---|")
        for m in eachindex(runs[1].ν)
            f = [r.ν[m] for r in runs]
            @printf("| %d | %.2f | %.2f | %.2f | %.2f |\n", m, f..., maximum(f) - minimum(f))
        end
        println("the six lowest without projection:")
        foreach(r -> println("  ", join((@sprintf("%.1f", x) for x in sort(r.raw; by = abs)[1:6]), ", ")), runs)
    end
    return nothing
end

main()
