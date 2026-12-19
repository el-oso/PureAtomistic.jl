# One arm of `vxc_ab.sh`: the XC energy and potential (`DFT.xc_energy_potential!`) on the level-1
# grid with the 6-31G basis at 1 thread, for the core-Hamiltonian guess density, with the
# QuantumEngine of the active project (a checkout's `QuantumEngine/bench`):
#
#     julia --project=<checkout>/QuantumEngine/bench -t 1,0 --gcthreads=1,0 vxc_ab_arm.jl <cell> <samples>
#
# After two warm-up calls it prints `SAMPLES <ns,…> CHECK <energy> <potential sum>`: the per-call
# times of `samples` calls (Chairmarks, one evaluation each) and a check of the result.
module VXCArm

    # StrictMode is a dependency of QuantumEngine, not of the bench project, so it is loaded by its
    # package id from the manifest.
    const StrictMode = Base.require(Base.PkgId(Base.UUID("0e98b4f4-d0e6-42ac-af0a-707c24852f32"), "StrictMode"))

    # Cell => (case, functional, nocc, nα, nβ); nα = 0 is the restricted density of nocc doubly
    # occupied orbitals, otherwise the spin densities of the first nα and nβ orbitals.
    const CELLS = Dict{String, Tuple{String, String, Int, Int, Int}}(
        "water-lda" => ("water", "lda", 5, 0, 0),
        "water-pbe" => ("water", "pbe", 5, 0, 0),
        "benzene-pbe" => ("benzene", "pbe", 21, 0, 0),
        "o2-uks" => ("o2", "pbe", 8, 9, 7),
    )

    function cell_spec(cell::String)
        haskey(CELLS, cell) || throw(ArgumentError("vxc_ab: unknown cell $cell"))
        return CELLS[cell]
    end

    # Last statements: the policy checks the methods defined above it, and :noalloc only on names ending in !.
    StrictMode.@strict_policy (:typestable, :noboxing)
    StrictMode.@strict_policy :noalloc only = r"!$"

end

# Loaded before the block below, which uses `@be` and is lowered as a whole.
using QuantumEngine, Chairmarks

if abspath(PROGRAM_FILE) == (@__FILE__)
    include(joinpath(pkgdir(QuantumEngine), "bench", "common.jl"))
    let cell = ARGS[1], samples = parse(Int, ARGS[2])
        case, fn, nocc, nα, nβ = VXCArm.cell_spec(cell)
        mol = case_molecule(case)
        bs = QuantumEngine.Basis.build_basis(mol, "6-31g")
        g = core_guess(bs, mol, nocc)
        grid = QuantumEngine.DFT.build_grid(mol, bs, QuantumEngine.DFT.grid_level_spec(1); nworkers = 1)
        xws = QuantumEngine.DFT.XCWorkspace{Float64}(QuantumEngine.DFT.resolve_functional(Val(Symbol(fn)), Float64), grid, bs; nworkers = 1)
        V, Vβ, P = zeros(bs.nao, bs.nao), zeros(bs.nao, bs.nao), Matrix(g.P)
        Pa, Pb = g.C[:, 1:max(nα, 1)] * g.C[:, 1:max(nα, 1)]', g.C[:, 1:max(nβ, 1)] * g.C[:, 1:max(nβ, 1)]'
        if iszero(nα)
            E = QuantumEngine.DFT.xc_energy_potential!(V, xws, P)
            QuantumEngine.DFT.xc_energy_potential!(V, xws, P)
            b = @be QuantumEngine.DFT.xc_energy_potential!(V, xws, P) evals = 1 samples = samples seconds = Inf
        else
            E = QuantumEngine.DFT.xc_energy_potential!(V, Vβ, xws, Pa, Pb)
            QuantumEngine.DFT.xc_energy_potential!(V, Vβ, xws, Pa, Pb)
            b = @be QuantumEngine.DFT.xc_energy_potential!(V, Vβ, xws, Pa, Pb) evals = 1 samples = samples seconds = Inf
        end
        println("SAMPLES ", join([round(Int, s.time * 1.0e9) for s in b.samples], ","), " CHECK ", repr(E), " ", repr(sum(V) + sum(Vβ)))
        close(xws)
    end
end
