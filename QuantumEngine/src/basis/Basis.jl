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

using JSON: JSON
using StaticArrays: SVector
using StrictMode: @strict_exempt, @strict_policy
using ..Errors: BasisError
using ..IO: input_line, is_decimal_int, is_path_separator, parse_coordinate, Logger, log_print, Normal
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
export build_basis

# Storing an `ECPPotential` in the field `ecp::Union{Nothing,ECPPotential{T}}` allocates (48 bytes
# per construction in Float64 and Float32, measured); given `nothing`, and for the other type
# constructors, nothing is allocated. The sweep judges no constructor; the item "basis: constructor
# signatures" proves both.
# JSON.jl's `parse` dispatches at run time inside itself and hands `setindex!` values typed `Any`
# (arrays as `Vector{Any}`); `_ecp_value` turns each into an `_ECPValue` once, and the ECP walker
# reads concrete fields only.
@strict_exempt :typestable :noboxing types = (Base.IO,) parse_ecp_json reason = "reads JSON.jl's untyped values (JSON.parse returns Any); not on the trimmed path"
@strict_exempt :typestable :noboxing types = (AbstractString, typeof(parse_ecp_json), Base.IO) parse_ecp_json reason = "reads JSON.jl's untyped values (JSON.parse returns Any); not on the trimmed path"
@strict_exempt :typestable :noboxing types = (AbstractString,) read_ecp_json reason = "reads JSON.jl's untyped values (JSON.parse returns Any); not on the trimmed path"
@strict_exempt :noboxing types = (Any,) _ecp_value reason = "reads JSON.jl's untyped values (JSON.parse returns Any); not on the trimmed path"
@strict_exempt :noalloc :noboxing types = (_ECPObject, Any, AbstractString) setindex! reason = "reads JSON.jl's untyped values (JSON.parse returns Any); not on the trimmed path"

# Last statements: the policy checks the methods defined above it, and :noalloc only on names ending in !.
@strict_policy (:typestable, :noboxing)
@strict_policy :noalloc only = r"!$"

end
