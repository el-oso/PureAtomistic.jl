# The QuantumEngine side of the embedding kernels of the oracle speed gate (`oracle_gate.jl`): the readers of the harness's
# `--field`, `--point-charges`, `--hubbard`, `--fragments` and `--oniom-model` values, the molecule, methods and inputs they give, the
# counterpoise and ONIOM calls of `bsse_total` and `oniom_total`, and the field energy without the nuclear term the oracle leaves out. The module carries the
# strictness policy of `QuantumEngine.SCF`; `embedding_arm_signatures` lists the concrete signatures that
# `StrictModeTest.test_signatures` proves.

module EmbeddingArm

    using StaticArrays: SVector
    using StrictMode: @strict_function, @strict_policy
    using QuantumEngine: Units
    using QuantumEngine.System: Atom, Molecule, PointCharge
    using QuantumEngine.SCF: PackedJK, DirectJK
    using QuantumEngine.SCF: HartreeFock, WithField, WithHubbard
    using QuantumEngine: Input
    using QuantumEngine.Input: InputFile, ONIOMSpec, method_word
    using QuantumEngine.Embedding: ONIOMEvaluator, ONIOMPartition, counterpoise, _layer_evaluator, _layer_inputs

    const Mol = Molecule{Float64, Vector{Atom{Float64}}}
    const Field = SVector{3, Float64}

    export parse_field, point_charges, hubbard_pairs, charged_molecule, field_method, hubbard_method, oracle_hubbard_method,
        embedding_molecule, embedding_method, embedding_check, field_energy_without_nuclear_term,
        bsse_corrected, driver_input, index_groups, oniom_energy

    "The field (au) of `--field`: three numbers separated by spaces."
    function parse_field(s::String)
        p = split(s)
        length(p) == 3 || throw(ArgumentError("bench: a field takes three numbers, got $s"))
        return SVector{3, Float64}(parse(Float64, p[1]), parse(Float64, p[2]), parse(Float64, p[3]))
    end

    "The point charges of `--point-charges`: `q,x,y,z` groups (bohr) separated by semicolons."
    function point_charges(s::String)
        out = PointCharge{Float64}[]
        for group in split(s, ';')
            p = split(group, ',')
            length(p) == 4 || throw(ArgumentError("bench: a point charge takes q,x,y,z, got $group"))
            push!(out, PointCharge(parse(Float64, p[1]), SVector{3, Float64}(parse(Float64, p[2]), parse(Float64, p[3]), parse(Float64, p[4]))))
        end
        return out
    end

    "The `symbol => U` pairs (hartree) of `--hubbard`: `Symbol:U` groups (eV) separated by commas."
    function hubbard_pairs(s::String)
        out = Pair{String, Float64}[]
        for group in split(s, ',')
            p = split(group, ':')
            length(p) == 2 || throw(ArgumentError("bench: a Hubbard U takes Symbol:U, got $group"))
            push!(out, String(p[1]) => parse(Float64, p[2]) / Units.HARTREE_TO_EV)
        end
        return out
    end

    "`mol` as a singlet with the point charges of the `--point-charges` value `s`."
    charged_molecule(mol::Mol, s::String) = Molecule(mol.atoms; mol.charge, multiplicity = 1, point_charges = point_charges(s))

    "Hartree-Fock on the J/K builder `jk` in the field `F`."
    field_method(jk, F::Field) = WithField(HartreeFock(jk), F)

    "Hartree-Fock on `jk` with the U of the `--hubbard` value `s`."
    hubbard_method(jk, s::String) = WithHubbard(HartreeFock(jk), hubbard_pairs(s))

    "The method whose energy `scf_hubbard` checks: the oracle's projection of the d and f shells."
    oracle_hubbard_method(jk, s::String) = WithHubbard(HartreeFock(jk), hubbard_pairs(s); projection = :cartesian)

    """
        field_energy_without_nuclear_term(energy, mol, F) -> Float64

    `energy` of a run in the field `F` without the nuclear term `-F·Σ Z R` (origin 0), which the oracle's energy lacks.
    """
    function field_energy_without_nuclear_term(energy::Float64, mol::Mol, F::Field)
        ZR = zero(SVector{3, Float64})
        for a in mol.atoms
            a.Z > 0 && (ZR += a.Z * a.position)
        end
        return energy + (F[1] * ZR[1] + F[2] * ZR[2] + F[3] * ZR[3])
    end

    "The molecule of the embedding kernel `kv`: `mol` as a singlet, with the point charges `s` for `scf_charges`."
    embedding_molecule(::Val, mol::Mol, s::String) = Molecule(mol.atoms; mol.charge, multiplicity = 1)
    embedding_molecule(::Val{:scf_charges}, mol::Mol, s::String) = charged_molecule(mol, s)

    "The method of the embedding kernel `kv` on the J/K builder `jk`: Hartree-Fock, in the field `F`, or with the U of `s`."
    embedding_method(::Val, jk, F::Field, s::String) = HartreeFock(jk)
    embedding_method(::Val{:scf_field}, jk, F::Field, s::String) = field_method(jk, F)
    embedding_method(::Val{:scf_hubbard}, jk, F::Field, s::String) = hubbard_method(jk, s)

    "The `check` energy of the embedding kernel `kv`: `energy`, without the nuclear term for `scf_field`."
    embedding_check(::Val, energy::Float64, mol::Mol, F::Field) = energy
    embedding_check(::Val{:scf_field}, energy::Float64, mol::Mol, F::Field) = field_energy_without_nuclear_term(energy, mol, F)

    "The 1-based atom groups of 0-based indices `i,j,...` separated by semicolons (`--fragments`; `--oniom-model` is one group)."
    index_groups(s::String) = Vector{Int}[Int[parse(Int, i) + 1 for i in split(g, ',')] for g in split(s, ';')]

    "The Hartree-Fock input of the drivers on `mol` in `basis`, a singlet, at the SCF energy threshold `conv` and the grid level `level`."
    driver_input(mol::Mol, basis::String, conv::Float64, level::Int) =
        InputFile(; atoms = mol.atoms, mol.charge, basis, scf_convergence = conv, grid_level = level, max_iterations = 100)

    "The corrected interaction energy of one `counterpoise` call on `inp`."
    bsse_corrected(inp::InputFile, fragments::Vector{Vector{Int}}, nworkers::Int) = counterpoise(inp, fragments; nworkers).corrected

    """
        oniom_energy(inp, high, low, model, nworkers) -> Float64

    The energy of one ONIOM energy and gradient on the molecule of `inp`, with the layer methods `high` and `low` (words of the input) and the
    model atoms `model`. The links, the evaluators and their basis sets are made in the call, so every SCF starts cold, as in the oracle's `run_oniom`.
    """
    function oniom_energy(inp::InputFile, high::String, low::String, model::Vector{Int}, nworkers::Int)
        h, l = method_word([high]), method_word([low])
        (isnothing(h) || isnothing(l)) && throw(ArgumentError("bench: unknown ONIOM layer method"))
        mol = Input.molecule(inp)
        p = ONIOMPartition(mol, model)
        high_model, low_real, low_model = _layer_inputs(inp, ONIOMSpec(h, l, model, nothing, nothing), p, mol)
        layer(i) = _layer_evaluator(i, nworkers, 512_000_000)
        return ONIOMEvaluator(layer(high_model), layer(low_model), layer(low_real), p)(mol)[1]
    end

    @strict_function signatures = [(PackedJK, Field), (DirectJK, Field)] field_method
    @strict_function signatures = [(PackedJK, String), (DirectJK, String)] hubbard_method
    @strict_function signatures = [(PackedJK, String), (DirectJK, String)] oracle_hubbard_method
    @strict_function signatures = [(Val{:scf_field}, PackedJK, Field, String), (Val{:scf_field}, DirectJK, Field, String), (Val{:scf_hubbard}, PackedJK, Field, String), (Val{:scf_hubbard}, DirectJK, Field, String), (Val{:scf_charges}, PackedJK, Field, String), (Val{:scf_charges}, DirectJK, Field, String)] embedding_method

    @strict_policy (:typestable, :noboxing)
    @strict_policy :noalloc only = r"!$"

end

using .EmbeddingArm
using StaticArrays: SVector
using QuantumEngine.SCF: PackedJK, DirectJK

"""
    embedding_arm_signatures() -> outputs

The concrete signatures of `EmbeddingArm` for `StrictModeTest.test_signatures` (typestable, no boxing), on a
`Molecule{Float64}`, a `String` and the `PackedJK` and `DirectJK` builders.
"""
function embedding_arm_signatures()
    M = EmbeddingArm.Mol
    F = EmbeddingArm.Field
    return Any[
        (parse_field, (String,)), (point_charges, (String,)), (hubbard_pairs, (String,)), (charged_molecule, (M, String)),
        (field_method, (PackedJK, F)), (field_method, (DirectJK, F)),
        (hubbard_method, (PackedJK, String)), (hubbard_method, (DirectJK, String)),
        (oracle_hubbard_method, (PackedJK, String)), (oracle_hubbard_method, (DirectJK, String)),
        (field_energy_without_nuclear_term, (Float64, M, F)), (index_groups, (String,)), (driver_input, (M, String, Float64, Int)),
        (bsse_corrected, (EmbeddingArm.InputFile, Vector{Vector{Int}}, Int)), (oniom_energy, (EmbeddingArm.InputFile, String, String, Vector{Int}, Int)),
        (embedding_molecule, (Val{:scf_charges}, M, String)), (embedding_molecule, (Val{:scf_field}, M, String)),
        (embedding_check, (Val{:scf_field}, Float64, M, F)), (embedding_check, (Val{:scf_hubbard}, Float64, M, F)),
        (embedding_method, (Val{:scf_field}, PackedJK, F, String)), (embedding_method, (Val{:scf_field}, DirectJK, F, String)),
        (embedding_method, (Val{:scf_hubbard}, PackedJK, F, String)), (embedding_method, (Val{:scf_hubbard}, DirectJK, F, String)),
        (embedding_method, (Val{:scf_charges}, PackedJK, F, String)), (embedding_method, (Val{:scf_charges}, DirectJK, F, String)),
    ]
end
