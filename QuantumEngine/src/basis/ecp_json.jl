# The oracle's ECP JSON format: a top-level array of entries
# `{symbol, z_core, l_max, projectors: [{l, primitives: [{n, alpha, coeff}]}]}`. The text is read
# by the scanner of the `IO` module into a `JSONValue` tree, which keeps the keys of an object in
# the order of the text, a repeated key included, so that the walker below can reject it. An
# integer is a `JSONInt` (a `JSONBigInt` beyond the Int64 range), a number with a fraction or an
# exponent a `JSONFloat` (±Inf beyond the Float64 range); `true`, `false` and `null` are
# `JSONBool` and `JSONNull`.

const ECP_ENTRY_KEYS = ("symbol", "z_core", "l_max", "projectors")
const ECP_PROJECTOR_KEYS = ("l", "primitives")
const ECP_PRIMITIVE_KEYS = ("n", "alpha", "coeff")

_ecp_error(src::String, path::String, msg) = BasisError(@msg("$(src): $(path): $(msg)"))

# The remaining text of `io`. `read(io, String)` boxes the `Union` field of the `StatStruct` it
# builds for an `IOStream`, so the text is read in chunks.
function _read_text(io::Base.IO)
    data = UInt8[]
    chunk = Vector{UInt8}(undef, 65536)
    while !eof(io)
        k = readbytes!(io, chunk)
        append!(data, view(chunk, 1:k))
    end
    return String(data)
end

# The object `x` at `path`, with its keys checked against `allowed` in text order (a repeated key,
# then a key outside `allowed`) and then in the order of `allowed` (a missing key).
function _ecp_object(src::String, x::JSONValue, path::String, allowed::Tuple{Vararg{String}})
    x.kind == JSONObject || throw(_ecp_error(src, path, "expected an object"))
    ks = x.keys
    for k in eachindex(ks)
        key = ks[k]
        for j in firstindex(ks):(k - 1)
            ks[j] == key && throw(_ecp_error(src, path, @msg("duplicate key $(repr(key))")))
        end
        key in allowed || throw(_ecp_error(src, path, @msg("unexpected key $(repr(key))")))
    end
    for key in allowed
        key in ks || throw(_ecp_error(src, path, @msg("missing key $(repr(key))")))
    end
    return x
end

# The readers of one field: the value of `key` in the object `obj` at `path`, which `_ecp_object`
# has checked to hold `key` once. An error is located at `<path>.<key>`.
_ecp_field(obj::JSONValue, key::String) = obj.items[findfirst(==(key), obj.keys)::Int]

function _ecp_int(src::String, obj::JSONValue, key::String, path::String)
    x = _ecp_field(obj, key)
    x.kind == JSONInt && return x.int
    if x.kind == JSONBigInt
        throw(_ecp_error(src, path * "." * key, @msg("the integer $(x.str) is outside the Int64 range")))
    end
    throw(_ecp_error(src, path * "." * key, "expected an integer"))
end

function _ecp_nonnegative(src::String, obj::JSONValue, key::String, path::String)
    v = _ecp_int(src, obj, key, path)
    v >= 0 || throw(_ecp_error(src, path * "." * key, @msg("must be ≥ 0, got $(v)")))
    return v
end

function _ecp_finite(src::String, obj::JSONValue, key::String, path::String)
    x = _ecp_field(obj, key)
    x.kind in (JSONInt, JSONBigInt, JSONFloat) || throw(_ecp_error(src, path * "." * key, "expected a number"))
    v = x.num
    isfinite(v) || throw(_ecp_error(src, path * "." * key, @msg("must be finite, got $(v)")))
    return v
end

function _ecp_positive(src::String, obj::JSONValue, key::String, path::String)
    x = _ecp_field(obj, key)
    x.kind in (JSONInt, JSONBigInt, JSONFloat) || throw(_ecp_error(src, path * "." * key, "expected a number"))
    v = x.num
    isfinite(v) && v > 0 || throw(_ecp_error(src, path * "." * key, @msg("must be positive and finite, got $(v)")))
    return v
end

function _ecp_string(src::String, obj::JSONValue, key::String, path::String)
    x = _ecp_field(obj, key)
    x.kind == JSONString || throw(_ecp_error(src, path * "." * key, "expected a string"))
    return x.str
end

function _ecp_array(src::String, obj::JSONValue, key::String, path::String)
    x = _ecp_field(obj, key)
    x.kind == JSONArray || throw(_ecp_error(src, path * "." * key, "expected an array"))
    return x.items
end

# The location of item `k` of the array at `path`, counted from 1.
_ecp_index(path::String, k::Int) = path * "[" * string(k) * "]"

function _ecp_channel(src::String, x::JSONValue, path::String, lmax::Int)
    obj = _ecp_object(src, x, path, ECP_PROJECTOR_KEYS)
    l = _ecp_int(src, obj, "l", path)
    0 <= l <= lmax || throw(_ecp_error(src, path * ".l", @msg("l = $(l) is outside 0:$(lmax)")))
    prims = _ecp_array(src, obj, "primitives", path)
    powers = Int[]
    exponents = Float64[]
    coefficients = Float64[]
    for i in eachindex(prims)
        ipath = _ecp_index(path * ".primitives", i)
        p = _ecp_object(src, prims[i], ipath, ECP_PRIMITIVE_KEYS)
        push!(powers, _ecp_nonnegative(src, p, "n", ipath))
        push!(exponents, _ecp_positive(src, p, "alpha", ipath))
        push!(coefficients, _ecp_finite(src, p, "coeff", ipath))
    end
    return ECPChannel{Float64}(l, powers, exponents, coefficients)
end

"""
    parse_ecp_json(io::Base.IO; source::AbstractString = "<stream>") -> Dict{String,ECPPotential{Float64}}

The effective core potentials of the ECP JSON document read from `io`, in the oracle's format: a
top-level array of objects `{"symbol", "z_core", "l_max", "projectors": [{"l", "primitives":
[{"n", "alpha", "coeff"}]}]}`. Each entry becomes one `ECPPotential` keyed by its capitalized
symbol (`"br"` is keyed `"Br"`), with `ncore = z_core` and `lmax = l_max`; each projector becomes
one `ECPChannel(l, n…, alpha…, coeff…)`, in the order of the document. The values are stored as
read.

Every key named above is required and no other is accepted. Any failure is a `BasisError` that
names `source` and the location in the document, `[2].projectors[1].primitives[3].alpha` (arrays
counted from 1; `\$` for the top level): text that is not JSON, a top level that is not an array,
an unexpected, missing or repeated key, a value of the wrong type, an integer outside the Int64
range, a negative `z_core`, `l_max` or power `n`, a `z_core` above the atomic number, a
projector `l` outside `0:l_max`, an `alpha` that is not positive and finite, a `coeff` that is
not finite (a number beyond the Float64 range reads as ±Inf, one too small for it as 0), an
unknown element symbol and a second entry for one element, printed as
`basis: t.json: [3]: second entry for Br (first at [1])`.
"""
function parse_ecp_json(io::Base.IO; source::AbstractString = "<stream>")
    src = String(source)
    x = try
        parse_json_value(_read_text(io))
    catch e
        e isa JSONSyntaxError || rethrow()
        throw(_ecp_error(src, "\$", @msg("not valid JSON (invalid JSON at byte position $(e.position): $(e.what))")))
    end
    x.kind == JSONArray || throw(_ecp_error(src, "\$", "expected an array of ECP entries"))
    entries = x.items
    data = Dict{String, ECPPotential{Float64}}()
    first = Dict{String, Int}()
    for k in eachindex(entries)
        path = _ecp_index("", k)
        e = _ecp_object(src, entries[k], path, ECP_ENTRY_KEYS)
        s = _ecp_string(src, e, "symbol", path)
        z = symbol_number(s)
        iszero(z) && throw(_ecp_error(src, path * ".symbol", @msg("unknown element symbol $(repr(s))")))
        sym = element(z).symbol
        haskey(first, sym) && throw(_ecp_error(src, path, @msg("second entry for $(sym) (first at [$(first[sym])])")))
        first[sym] = k
        ncore = _ecp_nonnegative(src, e, "z_core", path)
        ncore <= z || throw(_ecp_error(src, path * ".z_core", @msg("z_core $(ncore) is above the atomic number $(z)")))
        lmax = _ecp_nonnegative(src, e, "l_max", path)
        projectors = _ecp_array(src, e, "projectors", path)
        channels = ECPChannel{Float64}[]
        for j in eachindex(projectors)
            push!(channels, _ecp_channel(src, projectors[j], _ecp_index(path * ".projectors", j), lmax))
        end
        data[sym] = ECPPotential{Float64}(sym, ncore, lmax, channels)
    end
    return data
end

"""
    read_ecp_json(path::AbstractString) -> Dict{String,ECPPotential{Float64}}

The effective core potentials of the ECP JSON file at `path`, read with
[`parse_ecp_json`](@ref) with `source = path`.
"""
function read_ecp_json(path::AbstractString)
    p = String(path)
    io = open(p)
    return try
        parse_ecp_json(io; source = p)
    finally
        close(io)
    end
end
