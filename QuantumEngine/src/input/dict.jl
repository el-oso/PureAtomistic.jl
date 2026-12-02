# Any `AbstractDict` to `Node`, as a YAML or JSON reader builds one. The values of such
# a dictionary are untyped, so `_dict_node` tells their kinds apart with `isa`; the reader decides
# the scalar types, and the schema walker's type checks judge them.

"""
    node(d::AbstractDict; source::AbstractString = "<dict>") -> Node

The `Node` tree of the dictionary `d`, converted recursively: an `AbstractDict` is a map, in the
dictionary's iteration order, with its keys converted with `String`; an `AbstractVector` is a list;
a `Bool`, an `Integer` in the `Int` range, an `AbstractFloat` (converted to `Float64`) and an
`AbstractString` are scalars; `nothing` and `missing` are null. A key that is not an
`AbstractString`, a key repeated within one map, an integer outside the `Int` range and a value of
any other type are an `InputError` of `source`, line 0, naming the key path
(`input: <dict>: geometry[1].position[2]: unsupported value of type Char`).
"""
node(d::AbstractDict; source::AbstractString = "<dict>") = _dict_map(d, "", String(source))

_path_prefix(path::String) = isempty(path) ? "" : path * ": "

function _dict_node(@nospecialize(x), path::String, source::String)
    x isa Nothing && return Node(nothing)
    x isa Missing && return Node(nothing)
    x isa Bool && return Node(x)
    x isa Int && return Node(x)
    if x isa Integer
        typemin(Int) <= x <= typemax(Int) ||
            throw(InputError(source, 0, @msg("$(_path_prefix(path))the integer $(string(x)) is outside the Int64 range")))
        return Node(Int(x))
    end
    x isa AbstractFloat && return Node(Float64(x))
    x isa AbstractString && return Node(String(x))
    x isa AbstractDict && return _dict_map(x, path, source)
    if x isa AbstractVector
        items = Node[]
        for (k, y) in enumerate(x)
            push!(items, _dict_node(y, _list_path(path, k), source))
        end
        return Node(items)
    end
    throw(InputError(source, 0, @msg("$(_path_prefix(path))unsupported value of type $(string(typeof(x)))")))
end

function _dict_map(@nospecialize(d::AbstractDict), path::String, source::String)
    keys = String[]
    items = Node[]
    for (k, v) in d
        k isa AbstractString ||
            throw(InputError(source, 0, @msg("$(_path_prefix(path))the key $(repr(k)) of type $(string(typeof(k))) is not a string")))
        key = String(k)
        key in keys && throw(InputError(source, 0, @msg("$(_path_prefix(path))duplicate key $(repr(key))")))
        push!(keys, key)
        push!(items, _dict_node(v, _child(path, key), source))
    end
    return Node(keys, items)
end

"""
    parse_dict(d::AbstractDict; source::AbstractString = "<dict>", lenient::Bool = false, solvents = shipped_solvents()) -> ParsedInput

The structured input `d`, read by `parse_structured(node(d; source); source, lenient, solvents)`.
"""
parse_dict(
    d::AbstractDict; source::AbstractString = "<dict>", lenient::Bool = false,
    solvents::AbstractVector{SolventRow} = shipped_solvents(),
) = parse_structured(node(d; source); source, lenient, solvents)
