# The bytes a solvated run holds beside the gas-phase one: benzene and C32H66 (98 atoms), 6-31G, both cavities, and the surface
# term of the SMD model.
#
#     julia --project=QuantumEngine/bench QuantumEngine/bench/solvation_memory.jl
#
# The table "Memory" of docs/src/solvation.md holds what it prints.
using QuantumEngine
module SolvatedMemory
    using QuantumEngine
    using QuantumEngine.Solvation: CavityOptions, build_cavity, CPCM, solvation_workspace, smd_surface_term
    using QuantumEngine.Input: WATER
    using QuantumEngine.Units: ANGSTROM_TO_BOHR as Å
    using StrictMode: @strict_function, @strict_policy

    # The all-trans alkane of `n` carbons, C–C 1.53 and C–H 1.09 Å, tetrahedral angles.
    function alkane(n::Int)
        a, b = 1.53 * sind(54.75), 1.53 * cosd(54.75)
        atoms = QuantumEngine.System.Atom{Float64}[]
        for k in 1:n
            s = iseven(k) ? 1 : -1
            x = Å * [a * k, s * b / 2, 0.0]
            push!(atoms, Atom("C", x))
            push!(atoms, Atom("H", x + Å * [0, s * 0.63, 0.89]), Atom("H", x + Å * [0, s * 0.63, -0.89]))
            k == 1 && push!(atoms, Atom("H", x + Å * [-0.89, -s * 0.63, 0]))
            k == n && push!(atoms, Atom("H", x + Å * [0.89, -s * 0.63, 0]))
        end
        return Molecule(atoms)
    end

    # The points, the bytes of the charges and the factorization, of the integrals in core and of the workspace without them.
    function cavity_bytes(bs, mol, switching::Symbol)
        pcm = CPCM(build_cavity(mol, CavityOptions(; switching)), 78.39; nworkers = 4)
        n = length(pcm.q)
        return n, Base.summarysize(pcm), 4 * bs.nao * (bs.nao + 1) * n, Base.summarysize(solvation_workspace(pcm, bs; memory_limit_bytes = 0))
    end

    surface_bytes(mol) = Base.summarysize(smd_surface_term(mol, WATER))

    @strict_function signatures = [(Int,)] alkane
    @strict_policy (:typestable, :noboxing)
end

benzene = Molecule(only(open(QuantumEngine.IO.read_xyz, joinpath(@__DIR__, "oracle_cases", "benzene.xyz"))).atoms)
mb(x) = round(x / 1.0e6; digits = 2)
for (name, mol) in (("benzene", benzene), ("C32H66", SolvatedMemory.alkane(32)))
    bs = build_basis(mol, "6-31g")
    for switching in (:none, :iswig)
        n, charges, integrals, workspace = SolvatedMemory.cavity_bytes(bs, mol, switching)
        println("$name, $(length(mol.atoms)) atoms, $(bs.nao) functions, $switching: $n points, charges and factorization $(mb(charges)) MB, integrals $(mb(integrals)) MB, workspace with the integrals in blocks $(mb(workspace)) MB")
    end
    println("$name, surface term: $(mb(SolvatedMemory.surface_bytes(mol))) MB")
end
