# Grid error of the Cu2(HCOO)4 broken-symmetry singlet UKS PBE state.
#
#     julia --project=bench -t 4 bench/acceptance/grid_probe.jl
#
# Runs the singlet UKS (direct J and K) to a loose energy tolerance on the 75-shell, 770-point atomic grid (the state is a
# fixed test density here, not a result), then evaluates, on that density, the PBE exchange-correlation energy,
# the integrated alpha and beta electron counts and the largest deviation of the potential matrix on a ladder
# of atomic grids against the finest one. Prints one TOML table per grid.
using QuantumEngine
using QuantumEngine: Basis, Integrals, Input
using QuantumEngine.SCF: SCFOptions, run_scf, UnrestrictedReference, KohnSham, DirectJK, SADGuess
using QuantumEngine.DFT: resolve_functional, AtomicGridSpec, build_grid, XCWorkspace, xc_energy_potential!, lebedev_orders,
    AOBatch, evaluate_aos!, density!
using QuantumEngine.IO: Logger, Silent
using Printf

const INPUT = joinpath(@__DIR__, "inputs", "cu2_singlet.inp")

# The electron count of the density matrix `P` on `grid`: the weighted sum of its density at the points.
function electron_count(grid, bs, P)
    b = AOBatch{Float64}(bs.nao, grid.max_batch)
    n = 0.0
    for (ib, r) in enumerate(grid.batches)
        evaluate_aos!(b, bs, grid.points, r, grid.shell_lists[ib])
        density!(b, P)
        for p in 1:b.npts
            n += grid.weights[first(r) + p - 1] * b.ρ[p]
        end
    end
    return n
end

function main()
    inp = Input.parse_inp(read(INPUT, String); source = "cu2_singlet.inp").input
    mol = Input.molecule(inp)
    bs = Basis.build_basis(mol, inp.basis)
    S = Integrals.overlap(bs)
    spec = resolve_functional(Val(:pbe), Float64)
    charges = [at.symbol == "Cu" ? 2 : 0 for at in mol.atoms]
    spins = [at.symbol == "Cu" ? 1 : 0 for at in mol.atoms]
    cus = findall(at -> at.symbol == "Cu", mol.atoms)
    spins[cus[2]] = -1
    method = KohnSham(spec, DirectJK(); grid = AtomicGridSpec(75, 770))
    opts = SCFOptions{Float64}(; energy_tol = 1.0e-3, max_iterations = 200, nworkers = Threads.nthreads(), memory_limit_bytes = 2_000_000_000)
    res = run_scf(UnrestrictedReference(), mol, bs, method; options = opts, guess = SADGuess(; charges, spins), S, logger = Logger(devnull, devnull; verbosity = Silent))
    Pα, Pβ = res.density
    @printf("# probe density: %d iterations, E = %.8f\n", res.iterations, res.energy)
    top = maximum(filter(<=(1202), lebedev_orders()))
    ladder = [(75, 302), (75, 590), (75, 770), (99, 770), (150, 770), (150, top)]
    ladder = [g for g in ladder if g[2] in lebedev_orders()]
    results = map(ladder) do (nr, nl)
        g = AtomicGridSpec(nr, nl)
        grid = build_grid(mol, bs, g; nworkers = 4)
        ws = XCWorkspace{Float64}(spec, grid, bs)
        Vα, Vβ = zeros(bs.nao, bs.nao), zeros(bs.nao, bs.nao)
        e = xc_energy_potential!(Vα, Vβ, ws, Pα, Pβ)
        (; nr, nl, npoints = size(grid.points, 2), e, nα = electron_count(grid, bs, Pα), nβ = electron_count(grid, bs, Pβ), Vα, Vβ)
    end
    ref = results[end]
    for r in results
        @printf("[[grid]]\nradial = %d\nangular = %d\npoints = %d\nexc = %.10f\nexc_minus_finest = %.3e\n", r.nr, r.nl, r.npoints, r.e, r.e - ref.e)
        @printf("n_alpha_minus_exact = %.3e\nn_beta_minus_exact = %.3e\n", r.nα - res.n_alpha, r.nβ - res.n_beta)
        @printf("max_dV_alpha = %.3e\nmax_dV_beta = %.3e\n\n", maximum(abs, r.Vα .- ref.Vα), maximum(abs, r.Vβ .- ref.Vβ))
    end
    return
end

main()
