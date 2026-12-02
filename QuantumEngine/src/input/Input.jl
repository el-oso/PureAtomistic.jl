"""
    QuantumEngine.Input

The typed input file. `InputFile` holds every setting with the oracle's default, `ParsedInput`
pairs it with the warnings of lenient reading, and the enumerations and structs of its fields
name the methods, run modes and options. The vocabulary functions (`method_word`,
`run_mode_word` and the others) map the words an input file may use to those
values, without regard to ASCII case, and return `nothing` for an unknown word; each has an
`accepted_*` companion that lists its words. A solvent is a `Solvent` record: `solvent_index` finds
the row of a solvent table (`shipped_solvents()`, or one read by `parse_solvents`) that a word
names, and the parsers take such a table as their `solvents` keyword. `parse_inp` reads an `.inp` file into a `ParsedInput`,
and `molecule` builds the `Molecule` of an `InputFile`. Structured input is a tree of `Node`s:
`json_node` reads JSON text into one and `node` any `AbstractDict`, `parse_structured` reads the tree
into a `ParsedInput`, and `parse_json` and `parse_dict` do both. `parse_yaml` reads YAML text; its
method is in the extension `QuantumEngineYAMLExt`, which loads with YAML.jl. `parse_input` reads a
file with the reader its extension names (`input_format`), a molecule file into an `InputFile` that
holds only its atoms.
"""
module Input

using JSON: JSON
using Parsers: Parsers
using StaticArrays: SVector, SMatrix
using StrictMode: @strict_exempt, @strict_policy
using ..Errors: InputError, InputWarning
using ..Units: ANGSTROM_TO_BOHR, ascii_lowercase
using ..System: Atom, PointCharge, Molecule, nalpha, nelectrons, element_number
using ..IO: input_line, is_decimal_int, reject_or_warn, parse_coordinate, read_xyz, read_pdb, read_cif, is_path_separator

include("solvents.jl")
include("types.jl")
include("vocabulary.jl")
include("inp.jl")
include("node.jl")
include("structured.jl")
include("json.jl")
include("dict.jl")
include("dispatch.jl")

export RunMode, SinglePoint, Optimization, TransitionState, NEB, Frequency, TDDFT, Spectroscopy,
    OptFreq, BSSE, NBO, Bands, DOS, NMR, QTAIM, IRC
export Reference, AutoReference, Restricted, Unrestricted
export MethodKind, HF, MP2, MP2_F12, BWS2, DLPNO_MP2, CCSD, CCSD_T, CCSD_F12, CCSD_T_F12, LDA, PBE,
    BLYP, SCAN, TPSS, M06L, M062X, PBE0, B3LYP, RPA, B88_VDW, PBE_VDW, B97X_D, WB97M_V, B2PLYP,
    MPW2PLYP, DSD_PBEP86, EOM_CCSD, PWDFT, CASSCF, LIBXC_GGA, LIBXC_MGGA, LIBXC_HGGA, LIBXC_HMGGA
export ComputeMode, CPU, GPU, Hybrid
export DIISMethod, CDIIS, EDIIS
export SolvationModel, NoSolvation, PCM, SMD
export PCMSurface, VdwSurface, SASSurface, SMDSurface
export VdwKernel, D2, D3, D3BJ, B97X_D_DISP, VV10
export TDDFTMethod, TDA, RPA_TD, SpinFlip
export IRCDirection, Forward, Backward, Both
export PopulationKind, Mulliken, Lowdin
export ConstraintKind, FreezeAtom, FreezeBond, FreezeAngle, FreezeDihedral
export InputFormat, INP, JSON_INPUT, YAML_INPUT, XYZ, PDB, CIF
export MethodSpec, Constraint, HubbardU, ONIOMSpec, SolvationSpec, InputFile, ParsedInput,
    use_fock_damping
export run_mode_word, method_word, solvation_word, vdw_kernel_word, tddft_method_word,
    grid_word, irc_direction_word, compute_mode_word, diis_word, population_word, surface_word
export accepted_run_modes, accepted_methods, accepted_solvation_models, accepted_solvents,
    accepted_vdw_kernels, accepted_tddft_methods, accepted_grids, accepted_irc_directions,
    accepted_compute_modes, accepted_diis_methods, accepted_populations, accepted_surfaces
export Solvent, SolventRow, solvent_index, shipped_solvents, parse_solvents, check_solvents
export parse_inp, molecule, accepted_keywords
export NodeKind, NullNode, BoolNode, IntNode, FloatNode, StringNode, ArrayNode, MapNode, Node
export parse_structured, json_node, parse_json, node, parse_dict, parse_yaml
export input_format, parse_input


@strict_exempt :typestable :noboxing types = (AbstractString,) parse_json reason = "reads JSON.jl's untyped values (JSON.parse returns Any); not on the trimmed path"
@strict_exempt :typestable :noboxing types = (AbstractString, Bool, AbstractVector{SolventRow}, typeof(parse_json), AbstractString) parse_json reason = "reads JSON.jl's untyped values (JSON.parse returns Any); not on the trimmed path"
@strict_exempt :typestable :noboxing types = (AbstractString,) json_node reason = "reads JSON.jl's untyped values (JSON.parse returns Any); not on the trimmed path"
@strict_exempt :typestable :noboxing types = (AbstractString, typeof(json_node), AbstractString) json_node reason = "reads JSON.jl's untyped values (JSON.parse returns Any); not on the trimmed path"
@strict_exempt :typestable :noalloc :noboxing types = (_JSONObject, Any, AbstractString) setindex! reason = "reads JSON.jl's untyped values (JSON.parse returns Any); not on the trimmed path"
@strict_exempt :typestable :noboxing types = (_JSONObject,) iterate reason = "reads JSON.jl's untyped values (JSON.parse returns Any); not on the trimmed path"
@strict_exempt :typestable :noboxing types = (_JSONObject, Int) iterate reason = "reads JSON.jl's untyped values (JSON.parse returns Any); not on the trimmed path"

@strict_exempt :typestable :noboxing types = (AbstractDict,) node reason = "reads a dictionary's untyped values (an AbstractDict holds Any); not on the trimmed path"
@strict_exempt :typestable :noboxing types = (AbstractString, typeof(node), AbstractDict) node reason = "reads a dictionary's untyped values (an AbstractDict holds Any); not on the trimmed path"
@strict_exempt :typestable :noboxing types = (Any, String, String) _dict_node reason = "reads a dictionary's untyped values (an AbstractDict holds Any); not on the trimmed path"
@strict_exempt :typestable :noboxing types = (AbstractDict, String, String) _dict_map reason = "reads a dictionary's untyped values (an AbstractDict holds Any); not on the trimmed path"
@strict_exempt :typestable :noboxing types = (AbstractDict,) parse_dict reason = "reads a dictionary's untyped values (an AbstractDict holds Any); not on the trimmed path"
@strict_exempt :typestable :noboxing types = (AbstractString, Bool, AbstractVector{SolventRow}, typeof(parse_dict), AbstractDict) parse_dict reason = "reads a dictionary's untyped values (an AbstractDict holds Any); not on the trimmed path"
@strict_exempt :typestable :noboxing types = (AbstractString,) parse_input reason = "dispatches to the readers of untyped values (parse_json, parse_yaml); not on the trimmed path"
@strict_exempt :typestable :noboxing types = (Bool, AbstractVector{SolventRow}, typeof(parse_input), AbstractString) parse_input reason = "dispatches to the readers of untyped values (parse_json, parse_yaml); not on the trimmed path"

# Last statements: the policy checks the methods defined above it, and :noalloc only on names ending in !.
@strict_policy (:typestable, :noboxing)
@strict_policy :noalloc only = r"!$"

end
