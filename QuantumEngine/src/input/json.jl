# JSON text to `Node`. The reader of the `IO` module builds a `JSONValue` tree that keeps every
# key of an object in the order of the text, a repeated key included, and `_json_node` converts it
# to `Node`s, naming the key path in its errors: a repeated key (the oracle's reader rejects
# them) and an integer beyond the `Int64` range. A number beyond the `Float64` range converts to
# ±Inf, as Rust's `f64` parser, which the oracle uses, reads it.

# The `Node` of `v`, located at `path` in error messages.
function _json_node(v::JSONValue, path::String, source::String)::Node
    k = v.kind
    k == JSONNull && return Node(nothing)
    k == JSONBool && return Node(v.int != 0)
    k == JSONInt && return Node(v.int)
    if k == JSONBigInt
        throw(InputError(source, 0, @msg("$(_path_prefix(path))the integer $(v.str) is outside the Int64 range")))
    end
    k == JSONFloat && return Node(v.num)
    k == JSONString && return Node(v.str)
    if k == JSONArray
        items = Node[]
        for j in eachindex(v.items)
            push!(items, _json_node(v.items[j], _list_path(path, j), source))
        end
        return Node(items)
    end
    items = Node[]
    for j in eachindex(v.keys)
        key = v.keys[j]
        for i in firstindex(v.keys):(j - 1)
            v.keys[i] == key && throw(InputError(source, 0, @msg("$(_path_prefix(path))duplicate key $(repr(key))")))
        end
        push!(items, _json_node(v.items[j], _child(path, key), source))
    end
    return Node(v.keys, items)
end

"""
    json_node(text::AbstractString; source::AbstractString = "<string>") -> Node

The `Node` tree of the JSON document `text`. A JSON integer is an `IntNode` and a number with a
fraction or an exponent a `FloatNode`; a number beyond the `Float64` range is ±Inf. Text that is
not JSON is an `InputError` of `source`, line 0,
`not valid JSON (invalid JSON at byte position <n>: <reason>)`. A key repeated within one object
and an integer outside the `Int64` range are `InputError`s naming the key path, as `node` gives
them (`input: <string>: scf: duplicate key "a"`).
"""
function json_node(text::AbstractString; source::AbstractString = "<string>")
    src = String(source)
    v = try
        parse_json_value(text)
    catch e
        e isa JSONSyntaxError || rethrow()
        throw(InputError(src, 0, @msg("not valid JSON (invalid JSON at byte position $(e.position): $(e.what))")))
    end
    return _json_node(v, "", src)
end

"""
    parse_json(text::AbstractString; source = "<string>", lenient = false, solvents = shipped_solvents()) -> ParsedInput

The JSON input file `text`, read by `parse_structured(json_node(text; source); source, lenient, solvents)`.
"""
parse_json(
    text::AbstractString; source::AbstractString = "<string>", lenient::Bool = false,
    solvents::AbstractVector{SolventRow} = shipped_solvents(),
) = parse_structured(json_node(text; source); source, lenient, solvents)
