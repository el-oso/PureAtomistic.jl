# Base's dictionaries, vectors and scalars to `Node`, as a YAML, JSON or TOML reader builds them.
# The values of such a dictionary are untyped, so `_dict_node` tells their kinds apart with an
# `isa` chain over Base's concrete types and reads each value only through the narrowed type; the
# reader decides the scalar types, and the schema walker's type checks judge them. An element of an
# `Any`-element container is narrowed inside the inlined `_dict_node`: passed on as an `Any`, it is a
# boxed argument. Each list of maps or lists has its own method, so that type inference of the
# recursion keeps one specialization of `_dict_list`.

"""
    node(d::AbstractDict; source::AbstractString = "<dict>") -> Node

The `Node` tree of the dictionary `d`, converted recursively. A value is read by its concrete Base
type; these are the accepted types:

- a map: `Dict{String, Any}`, `Dict{Any, Any}`, `IdDict{Any, Any}`, `Dict{String, V}` for `V` one of
  `Float64`, `Int`, `String` and `Bool`, and `Dict{Symbol, V}` for `V` one of `Any`, `Float64`, `Int`
  and `String` (a `Symbol` key is an error, as below). The map keeps the dictionary's iteration
  order; a key must be a `String` or `SubString{String}`.
- a list: `Vector{T}` for `T` one of `Any`, `Float64`, `Int`, `String`, `Bool`, `Vector{Float64}`, `Vector{Int}`,
  `Vector{Any}`, `Dict{String, Any}` and `Dict{Any, Any}`. Write a list of dictionaries of different
  value types as `Any[...]`.
- a scalar: `Bool`; `Int8`, `Int16`, `Int32`, `Int`, `Int128`, `UInt8`, `UInt16`, `UInt32`, `UInt64`,
  `UInt128` and `BigInt` (an integer in the `Int` range); `Float16`, `Float32` and `Float64` (a float,
  converted to `Float64`); `String` and `SubString{String}`; `nothing` and `missing` (null).

`d` itself must be one of the map types. A key of another type, a key repeated within one map, an
integer outside the `Int` range and a value of any other type, a dictionary or vector of another
type included, are an `InputError` of `source`, line 0, naming the key path
(`input: <dict>: geometry[1].position[2]: unsupported value of type Char`). The message names a type
without its parameters.
"""
node(d::AbstractDict; source::AbstractString = "<dict>") = _dict_node(d, "", String(source))

_path_prefix(path::String) = isempty(path) ? "" : path * ": "

# The name of the type of `x` with its module path (omitted for `Core` and `Base`), without type
# parameters: the parameters are elements of a `Core.SimpleVector`, which can only be read as boxed
# `Any` values. The type is read through `inferencebarrier` so that a value narrowed to an abstract
# type still has the concrete `DataType` of its instance.
function _type_text(@nospecialize(x))
    T = Base.inferencebarrier(typeof(x))::DataType
    io = IOBuffer()
    m = parentmodule(T)
    if m !== Core && m !== Base
        _write_module(io, m)
    end
    write(io, String(nameof(T)))
    return String(take!(io))
end

function _write_module(io::IOBuffer, m::Module)
    up = parentmodule(m)
    if up !== m && up !== Main
        _write_module(io, up)
    end
    write(io, String(nameof(m)), ".")
    return nothing
end

# The text of a key that is not a string: its value for the kinds listed, `<value>` for any other.
@inline function _key_text(@nospecialize(k))
    k isa Symbol && return ":" * String(k)
    k isa Bool && return k ? "true" : "false"
    k isa Int && return string(k)
    k isa Float64 && return string(k)
    k isa Char && return "'" * String([k]) * "'"
    return "<value>"
end

@inline function _dict_node(@nospecialize(x), path::String, source::String)::Node
    x isa Nothing && return Node(nothing)
    x isa Missing && return Node(nothing)
    x isa Bool && return Node(x)
    x isa Int && return Node(x)
    x isa Int8 && return Node(Int(x))
    x isa Int16 && return Node(Int(x))
    x isa Int32 && return Node(Int(x))
    x isa UInt8 && return Node(Int(x))
    x isa UInt16 && return Node(Int(x))
    x isa UInt32 && return Node(Int(x))
    x isa UInt64 && return _int_node(x, path, source)
    x isa Int128 && return _int_node(x, path, source)
    x isa UInt128 && return _int_node(x, path, source)
    x isa BigInt && return _int_node(x, path, source)
    x isa Float64 && return Node(x)
    x isa Float32 && return Node(Float64(x))
    x isa Float16 && return Node(Float64(x))
    x isa String && return Node(x)
    x isa SubString{String} && return Node(String(x))
    x isa Dict{String, Any} && return _dict_map(x, path, source)
    x isa Dict{String, Float64} && return _dict_map(x, path, source)
    x isa Dict{String, Int} && return _dict_map(x, path, source)
    x isa Dict{String, String} && return _dict_map(x, path, source)
    x isa Dict{String, Bool} && return _dict_map(x, path, source)
    x isa Dict{Symbol, Any} && return _dict_map(x, path, source)
    x isa Dict{Symbol, Float64} && return _dict_map(x, path, source)
    x isa Dict{Symbol, Int} && return _dict_map(x, path, source)
    x isa Dict{Symbol, String} && return _dict_map(x, path, source)
    x isa Dict{Any, Any} && return _dict_map(x, path, source)
    x isa IdDict{Any, Any} && return _dict_map(x, path, source)
    x isa Vector{Any} && return _dict_list(x, path, source)
    x isa Vector{Float64} && return _dict_list(x, path, source)
    x isa Vector{Int} && return _dict_list(x, path, source)
    x isa Vector{String} && return _dict_list(x, path, source)
    x isa Vector{Bool} && return _dict_list(x, path, source)
    x isa Vector{Vector{Float64}} && return _dict_lists(x, path, source)
    x isa Vector{Vector{Int}} && return _dict_lists(x, path, source)
    x isa Vector{Vector{Any}} && return _dict_lists(x, path, source)
    x isa Vector{Dict{String, Any}} && return _dict_maps(x, path, source)
    x isa Vector{Dict{Any, Any}} && return _dict_maps(x, path, source)
    x isa AbstractDict && throw(InputError(source, 0, @msg("$(_path_prefix(path))unsupported dictionary type $(_type_text(x)); `node` lists the accepted types")))
    x isa AbstractVector && throw(InputError(source, 0, @msg("$(_path_prefix(path))unsupported vector type $(_type_text(x)); `node` lists the accepted types")))
    throw(InputError(source, 0, @msg("$(_path_prefix(path))unsupported value of type $(_type_text(x))")))
end

function _int_node(x, path::String, source::String)
    typemin(Int) <= x <= typemax(Int) ||
        throw(InputError(source, 0, @msg("$(_path_prefix(path))the integer $(x) is outside the Int64 range")))
    return Node(Int(x))
end

function _dict_list(v::Vector, path::String, source::String)::Node
    items = Node[]
    for k in eachindex(v)
        push!(items, _dict_node(v[k], _list_path(path, k), source))
    end
    return Node(items)
end

# A list whose items are maps or lists of one concrete type reads each item with the method for
# that type, so `_dict_list` is the only method that re-enters `_dict_node`.
function _dict_maps(v::Vector{D}, path::String, source::String)::Node where {D <: AbstractDict}
    items = Node[]
    for k in eachindex(v)
        push!(items, _dict_map(v[k], _list_path(path, k), source))
    end
    return Node(items)
end

function _dict_lists(v::Vector{V}, path::String, source::String)::Node where {V <: Vector}
    items = Node[]
    for k in eachindex(v)
        push!(items, _dict_list(v[k], _list_path(path, k), source))
    end
    return Node(items)
end

function _dict_map(d::AbstractDict, path::String, source::String)::Node
    keys = String[]
    items = Node[]
    for (k, v) in d
        key = _dict_key(k, path, source)
        key in keys && throw(InputError(source, 0, @msg("$(_path_prefix(path))duplicate key $(repr(key))")))
        push!(keys, key)
        push!(items, _dict_node(v, _child(path, key), source))
    end
    return Node(keys, items)
end

@inline function _dict_key(@nospecialize(k), path::String, source::String)::String
    k isa String && return k
    k isa SubString{String} && return String(k)
    throw(InputError(source, 0, @msg("$(_path_prefix(path))the key $(_key_text(k)) of type $(_type_text(k)) is not a string")))
end

"""
    parse_dict(d::AbstractDict; source::AbstractString = "<dict>", lenient::Bool = false, solvents = shipped_solvents()) -> ParsedInput

The structured input `d`, read by `parse_structured(node(d; source); source, lenient, solvents)`.
"""
parse_dict(
    d::AbstractDict; source::AbstractString = "<dict>", lenient::Bool = false,
    solvents::AbstractVector{SolventRow} = shipped_solvents(),
) = parse_structured(node(d; source); source, lenient, solvents)
