"""
    QuantumEngine.Basis

Gaussian basis sets: the shell geometry (the Cartesian component order, the primitive
normalization and the contraction renormalization), the types of the basis data as a file gives
it (`Primitive`, `ShellSpec`, `ECPChannel`, `ECPPotential`, `ElementBasis`), the Gaussian94
`.gbs` reader (`parse_gbs`, `read_element_basis`), the reader of the oracle's ECP JSON format
(`parse_ecp_json`, `read_ecp_json`), the resolution of a basis name to its file
(`normalize_basis_name`, `candidate_stems`, `basis_search_paths`, `locate_basis_file`) and the
molecular basis (`Shell`, `BasisSet`) with its AO ranges and shell pairs, built from a basis name
by `build_basis`.
"""
module Basis

using StaticArrays: SVector
using StrictMode: @strict_policy
using ..Errors: @msg, BasisError, JSONSyntaxError, NotImplemented
using ..IO: input_line, is_decimal_int, is_path_separator, parse_coordinate, Logger, log_print, Normal
using ..IO: JSONValue, JSONInt, JSONBigInt, JSONFloat, JSONString, JSONArray, JSONObject, parse_json_value
using ..System: Molecule, basis_element
using ..Units: element, ascii_lowercase, symbol_number

include("geometry.jl")
include("types.jl")
include("gbs.jl")
include("ecp_json.jl")
include("names.jl")
include("search.jl")
include("build.jl")

export ncart, cartesian_component, primitive_norm, contraction_renorm
export Primitive, ShellSpec, ECPChannel, ECPPotential, ElementBasis, Shell, BasisSet
export ao_range, shell_pairs, ShellPairs
export parse_gbs, read_element_basis
export parse_ecp_json, read_ecp_json
export normalize_basis_name, candidate_stems, basis_search_paths, locate_basis_file
export BasisFile, build_basis

# Storing an `ECPPotential` in the field `ecp::Union{Nothing,ECPPotential{T}}` allocates (48 bytes
# per construction in Float64 and Float32, measured); given `nothing`, and for the other type
# constructors, nothing is allocated. The sweep judges no constructor; the item "basis: constructor
# signatures" proves both.

# Last statements: the policy checks the methods defined above it, and :noalloc only on names ending in !.
@strict_policy (:typestable, :noboxing)
@strict_policy :noalloc only = r"!$"

end
