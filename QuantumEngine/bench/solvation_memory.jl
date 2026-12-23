# The bytes a solvated run holds beside the gas-phase one: benzene and C32H66 (98 atoms), 6-31G, both cavities, and the surface
# term of the SMD model.
#
#     julia --project=QuantumEngine/bench QuantumEngine/bench/solvation_memory.jl
#
# The table "Memory" of docs/src/solvation.md holds what it prints.
include(joinpath(@__DIR__, "common.jl"))

module SolvatedMemory
    using QuantumEngine
    using QuantumEngine.Solvation: CavityOptions, build_cavity, CPCM, solvation_workspace, smd_surface_term
    using QuantumEngine.Input: WATER
    using StrictMode: @strict_function, @strict_policy

    # The points, the bytes of the charges and the factorization, of the integrals in core and of the workspace without them.
    function cavity_bytes(bs, mol, switching::Symbol)
        pcm = CPCM(build_cavity(mol, CavityOptions(; switching)), 78.39; nworkers = 4)
        n = length(pcm.q)
        return n, Base.summarysize(pcm), 4 * bs.nao * (bs.nao + 1) * n, Base.summarysize(solvation_workspace(pcm, bs; memory_limit_bytes = 0))
    end

    surface_bytes(mol) = Base.summarysize(smd_surface_term(mol, WATER))

    @strict_function signatures = [(Molecule{Float64, Vector{Atom{Float64}}},)] surface_bytes
    @strict_policy (:typestable, :noboxing)
end

benzene = case_molecule("benzene")
mb(x) = round(x / 1.0e6; digits = 2)
for (name, mol) in (("benzene", benzene), ("C32H66", alkane(32)))
    bs = build_basis(mol, "6-31g")
    for switching in (:none, :iswig)
        n, charges, integrals, workspace = SolvatedMemory.cavity_bytes(bs, mol, switching)
        println("$name, $(length(mol.atoms)) atoms, $(bs.nao) functions, $switching: $n points, charges and factorization $(mb(charges)) MB, integrals $(mb(integrals)) MB, workspace with the integrals in blocks $(mb(workspace)) MB")
    end
    println("$name, surface term: $(mb(SolvatedMemory.surface_bytes(mol))) MB")
end
