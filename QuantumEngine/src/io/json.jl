# A JSON reader that builds one concrete tree type. It accepts RFC 8259: one value, surrounded by
# any of the four whitespace bytes (space, tab, LF, CR); strings are UTF-8 with the escapes of the
# RFC and surrogate pairs for code points above U+FFFF; a number is `-? (0 | [1-9][0-9]*)` with an
# optional fraction and exponent. An object keeps its keys in the order of the text, a repeated key
# included, so that the caller decides what a repeat means. Arrays and objects nest at most
# `_JSON_MAX_DEPTH` deep, so a hostile text raises an error instead of exhausting the stack.
#
# A `JSONSyntaxError` carries the 1-based index into `codeunits(text)` of the first byte the reader
# cannot accept, `ncodeunits(text) + 1` when the text ends too early, and for an invalid number the
# index of its first byte.

const _JSON_MAX_DEPTH = 1000

"""
    JSONKind

The kind of a [`JSONValue`](@ref): `JSONNull`, `JSONBool`, `JSONInt`, `JSONBigInt`, `JSONFloat`,
`JSONString`, `JSONArray` or `JSONObject`.
"""
@enum JSONKind JSONNull JSONBool JSONInt JSONBigInt JSONFloat JSONString JSONArray JSONObject

"""
    JSONValue

One JSON value in a concrete tree type. `kind` says which fields hold the value: `int` holds a
`JSONInt` (and 0 or 1 for a `JSONBool`), `num` the value of every number kind (±Inf beyond the
`Float64` range, 0.0 below it), `str` a `JSONString` or the digits of a `JSONBigInt` as written,
`items` the elements of a `JSONArray` or the values of a `JSONObject`, and `keys` the keys of a
`JSONObject`, in the order of `items`. An integer within the `Int64` range is a `JSONInt`, one
beyond it a `JSONBigInt`. Fields a kind does not use hold `0`, `0.0`, `""` and empty vectors.
"""
struct JSONValue
    kind::JSONKind
    int::Int
    num::Float64
    str::String
    keys::Vector{String}
    items::Vector{JSONValue}
end

_json_scalar(kind::JSONKind, int::Int, num::Float64, str::String) =
    JSONValue(kind, int, num, str, String[], JSONValue[])

@inline _json_ws(c::UInt8) = c == 0x20 || c == 0x09 || c == 0x0a || c == 0x0d
@inline _json_digit(c::UInt8) = 0x30 <= c <= 0x39

# The index of the first byte at or after `p` that is not whitespace.
function _json_skip(b::Vector{UInt8}, p::Int)
    while p <= length(b) && _json_ws(b[p])
        p += 1
    end
    return p
end

# `unexpected end of input` at the end of the text, otherwise `what` at `p`.
function _json_fail(b::Vector{UInt8}, p::Int, what::String)
    p > length(b) && throw(JSONSyntaxError(length(b) + 1, "unexpected end of input"))
    throw(JSONSyntaxError(p, what))
end

"""
    parse_json_value(text::AbstractString) -> JSONValue

The JSON value of `text`, which holds one value and whitespace around it. Text that is not JSON
throws a `JSONSyntaxError` that carries the 1-based byte index of the first byte the reader
cannot accept (`ncodeunits(text) + 1` when the text ends too early) and the reason. A nesting of
arrays and objects deeper than 1000 is an error. An integer within the `Int64` range is a
`JSONInt`, one beyond it a `JSONBigInt`; a number with a fraction or an exponent is a `JSONFloat`.
"""
function parse_json_value(text::AbstractString)
    b = Vector{UInt8}(codeunits(text))
    p = _json_skip(b, 1)
    v, p = _json_value(b, p, 0)
    p = _json_skip(b, p)
    p <= length(b) && throw(JSONSyntaxError(p, "trailing text after the value"))
    return v
end

function _json_value(b::Vector{UInt8}, p::Int, depth::Int)::Tuple{JSONValue, Int}
    p > length(b) && throw(JSONSyntaxError(length(b) + 1, "unexpected end of input"))
    c = b[p]
    c == UInt8('{') && return _json_object(b, p, depth + 1)
    c == UInt8('[') && return _json_array(b, p, depth + 1)
    if c == UInt8('"')
        s, q = _json_string(b, p)
        return _json_scalar(JSONString, 0, 0.0, s), q
    end
    c == UInt8('t') && return _json_literal(b, p, "true", _json_scalar(JSONBool, 1, 0.0, ""))
    c == UInt8('f') && return _json_literal(b, p, "false", _json_scalar(JSONBool, 0, 0.0, ""))
    c == UInt8('n') && return _json_literal(b, p, "null", _json_scalar(JSONNull, 0, 0.0, ""))
    (c == UInt8('-') || _json_digit(c)) && return _json_number(b, p)
    throw(JSONSyntaxError(p, "unexpected character"))
end

function _json_literal(b::Vector{UInt8}, p::Int, word::String, v::JSONValue)::Tuple{JSONValue, Int}
    w = codeunits(word)
    for k in eachindex(w)
        q = p + k - 1
        (q <= length(b) && b[q] == w[k]) || _json_fail(b, q, "unexpected character")
    end
    return v, p + length(w)
end

function _json_array(b::Vector{UInt8}, p::Int, depth::Int)::Tuple{JSONValue, Int}
    depth > _JSON_MAX_DEPTH && throw(JSONSyntaxError(p, "nesting deeper than 1000"))
    items = JSONValue[]
    p = _json_skip(b, p + 1)
    if p <= length(b) && b[p] == UInt8(']')
        return JSONValue(JSONArray, 0, 0.0, "", String[], items), p + 1
    end
    while true
        v, p = _json_value(b, p, depth)
        push!(items, v)
        p = _json_skip(b, p)
        p > length(b) && throw(JSONSyntaxError(length(b) + 1, "unexpected end of input"))
        if b[p] == UInt8(',')
            p = _json_skip(b, p + 1)
        elseif b[p] == UInt8(']')
            p += 1
            break
        else
            throw(JSONSyntaxError(p, "expected ',' or ']'"))
        end
    end
    return JSONValue(JSONArray, 0, 0.0, "", String[], items), p
end

function _json_object(b::Vector{UInt8}, p::Int, depth::Int)::Tuple{JSONValue, Int}
    depth > _JSON_MAX_DEPTH && throw(JSONSyntaxError(p, "nesting deeper than 1000"))
    keys = String[]
    items = JSONValue[]
    p = _json_skip(b, p + 1)
    if p <= length(b) && b[p] == UInt8('}')
        return JSONValue(JSONObject, 0, 0.0, "", keys, items), p + 1
    end
    while true
        (p <= length(b) && b[p] == UInt8('"')) || _json_fail(b, p, "expected a string key")
        key, p = _json_string(b, p)
        push!(keys, key)
        p = _json_skip(b, p)
        (p <= length(b) && b[p] == UInt8(':')) || _json_fail(b, p, "expected ':'")
        p = _json_skip(b, p + 1)
        v, p = _json_value(b, p, depth)
        push!(items, v)
        p = _json_skip(b, p)
        p > length(b) && throw(JSONSyntaxError(length(b) + 1, "unexpected end of input"))
        if b[p] == UInt8(',')
            p = _json_skip(b, p + 1)
        elseif b[p] == UInt8('}')
            p += 1
            break
        else
            throw(JSONSyntaxError(p, "expected ',' or '}'"))
        end
    end
    return JSONValue(JSONObject, 0, 0.0, "", keys, items), p
end

# The number whose first byte is at `p`: `Int64` digits stay exact, a longer integer keeps its
# text, and a fraction or an exponent goes to `Parsers.parsefloat`, which gives ±Inf beyond the
# Float64 range and 0.0 below it.
function _json_number(b::Vector{UInt8}, p::Int)::Tuple{JSONValue, Int}
    n = length(b)
    start = p
    neg = b[p] == UInt8('-')
    neg && (p += 1)
    (p <= n && _json_digit(b[p])) || throw(JSONSyntaxError(start, "invalid number"))
    mag = UInt64(0)
    overflow = false
    if b[p] == 0x30
        p += 1
    else
        while p <= n && _json_digit(b[p])
            d = UInt64(b[p] - 0x30)
            if mag > (typemax(UInt64) - d) ÷ 10
                overflow = true
            else
                mag = mag * 10 + d
            end
            p += 1
        end
    end
    isfloat = false
    if p <= n && b[p] == UInt8('.')
        p += 1
        (p <= n && _json_digit(b[p])) || throw(JSONSyntaxError(start, "invalid number"))
        while p <= n && _json_digit(b[p])
            p += 1
        end
        isfloat = true
    end
    if p <= n && (b[p] == UInt8('e') || b[p] == UInt8('E'))
        p += 1
        p <= n && (b[p] == UInt8('+') || b[p] == UInt8('-')) && (p += 1)
        (p <= n && _json_digit(b[p])) || throw(JSONSyntaxError(start, "invalid number"))
        while p <= n && _json_digit(b[p])
            p += 1
        end
        isfloat = true
    end
    stop = p - 1
    num, rc = Parsers.parsefloat(Float64, b, start, stop)
    # Only RC_INVALID is an error: RC_OVERFLOW and RC_UNDERFLOW return ±Inf and 0.0 as required.
    rc == Parsers.RC_INVALID && throw(JSONSyntaxError(start, "invalid number"))
    isfloat && return _json_scalar(JSONFloat, 0, num, ""), p
    limit = neg ? UInt64(1) << 63 : (UInt64(1) << 63) - 1
    if overflow || mag > limit
        return _json_scalar(JSONBigInt, 0, num, String(b[start:stop])), p
    end
    return _json_scalar(JSONInt, reinterpret(Int, neg ? (0 % UInt64) - mag : mag), num, ""), p
end

# The byte length of the UTF-8 sequence that starts at `p`, or 0 when the bytes there are not a
# well-formed sequence (an overlong form, a surrogate, a code point above U+10FFFF, a truncation).
function _json_utf8_length(b::Vector{UInt8}, p::Int)
    n = length(b)
    c = b[p]
    c < 0x80 && return 1
    if 0xc2 <= c <= 0xdf
        return (p + 1 <= n && 0x80 <= b[p + 1] <= 0xbf) ? 2 : 0
    elseif 0xe0 <= c <= 0xef
        p + 2 <= n || return 0
        lo = c == 0xe0 ? 0xa0 : 0x80
        hi = c == 0xed ? 0x9f : 0xbf
        return (lo <= b[p + 1] <= hi && 0x80 <= b[p + 2] <= 0xbf) ? 3 : 0
    elseif 0xf0 <= c <= 0xf4
        p + 3 <= n || return 0
        lo = c == 0xf0 ? 0x90 : 0x80
        hi = c == 0xf4 ? 0x8f : 0xbf
        return (lo <= b[p + 1] <= hi && 0x80 <= b[p + 2] <= 0xbf && 0x80 <= b[p + 3] <= 0xbf) ? 4 : 0
    end
    return 0
end

# The value of the four hex digits at `p:p+3`; the first byte that is not a hex digit is an invalid
# escape.
function _json_hex4(b::Vector{UInt8}, p::Int)
    v = 0
    for k in 0:3
        q = p + k
        q <= length(b) || throw(JSONSyntaxError(length(b) + 1, "unexpected end of input"))
        c = b[q]
        d = if 0x30 <= c <= 0x39
            Int(c) - 0x30
        elseif 0x61 <= c <= 0x66
            Int(c) - 0x61 + 10
        elseif 0x41 <= c <= 0x46
            Int(c) - 0x41 + 10
        else
            throw(JSONSyntaxError(q, "invalid escape"))
        end
        v = v * 16 + d
    end
    return v
end

# Appends the UTF-8 bytes of the code point `cp`.
function _json_push_codepoint(out::Vector{UInt8}, cp::Int)
    if cp < 0x80
        push!(out, cp % UInt8)
    elseif cp < 0x0800
        push!(out, (0xc0 | (cp >> 6)) % UInt8)
        push!(out, (0x80 | (cp & 0x3f)) % UInt8)
    elseif cp < 0x00010000
        push!(out, (0xe0 | (cp >> 12)) % UInt8)
        push!(out, (0x80 | ((cp >> 6) & 0x3f)) % UInt8)
        push!(out, (0x80 | (cp & 0x3f)) % UInt8)
    else
        push!(out, (0xf0 | (cp >> 18)) % UInt8)
        push!(out, (0x80 | ((cp >> 12) & 0x3f)) % UInt8)
        push!(out, (0x80 | ((cp >> 6) & 0x3f)) % UInt8)
        push!(out, (0x80 | (cp & 0x3f)) % UInt8)
    end
    return out
end

# The string whose opening quote is at `p`, and the index after its closing quote.
function _json_string(b::Vector{UInt8}, p::Int)::Tuple{String, Int}
    n = length(b)
    out = UInt8[]
    p += 1
    while true
        p <= n || throw(JSONSyntaxError(n + 1, "unexpected end of input"))
        c = b[p]
        if c == UInt8('"')
            p += 1
            break
        elseif c < 0x20
            throw(JSONSyntaxError(p, "control character in string"))
        elseif c == UInt8('\\')
            p + 1 <= n || throw(JSONSyntaxError(n + 1, "unexpected end of input"))
            e = b[p + 1]
            if e == UInt8('u')
                cp = _json_hex4(b, p + 2)
                if 0xd800 <= cp <= 0xdbff
                    (p + 7 <= n && b[p + 6] == UInt8('\\') && b[p + 7] == UInt8('u')) ||
                        throw(JSONSyntaxError(p, "unpaired surrogate"))
                    lo = _json_hex4(b, p + 8)
                    0xdc00 <= lo <= 0xdfff || throw(JSONSyntaxError(p, "unpaired surrogate"))
                    _json_push_codepoint(out, 0x00010000 + ((cp - 0xd800) << 10) + (lo - 0xdc00))
                    p += 12
                elseif 0xdc00 <= cp <= 0xdfff
                    throw(JSONSyntaxError(p, "unpaired surrogate"))
                else
                    _json_push_codepoint(out, cp)
                    p += 6
                end
            else
                r = if e == UInt8('"')
                    UInt8('"')
                elseif e == UInt8('\\')
                    UInt8('\\')
                elseif e == UInt8('/')
                    UInt8('/')
                elseif e == UInt8('b')
                    0x08
                elseif e == UInt8('f')
                    0x0c
                elseif e == UInt8('n')
                    0x0a
                elseif e == UInt8('r')
                    0x0d
                elseif e == UInt8('t')
                    0x09
                else
                    throw(JSONSyntaxError(p + 1, "invalid escape"))
                end
                push!(out, r)
                p += 2
            end
        elseif c < 0x80
            push!(out, c)
            p += 1
        else
            len = _json_utf8_length(b, p)
            len == 0 && throw(JSONSyntaxError(p, "invalid UTF-8 in string"))
            for k in 0:(len - 1)
                push!(out, b[p + k])
            end
            p += len
        end
    end
    return String(out), p
end

"""
    write_json(io::Base.IO, v::JSONValue) -> nothing

Writes `v` as JSON text on one line, without a line break at the end. [`parse_json_value`](@ref) reads the same value back, with these exceptions: a
`JSONFloat` that is not finite is written as `null`, and a character that is not valid Unicode as U+FFFD. Floats have the shortest
digits that give the same `Float64`, and a `JSONBigInt` the digits it holds.
"""
function write_json(io::Base.IO, v::JSONValue)
    k = v.kind
    if k == JSONNull
        write(io, "null")
    elseif k == JSONBool
        write(io, v.int == 1 ? "true" : "false")
    elseif k == JSONInt
        write(io, string(v.int))
    elseif k == JSONBigInt
        write(io, v.str)
    elseif k == JSONFloat
        write(io, isfinite(v.num) ? string(v.num) : "null")
    elseif k == JSONString
        _write_json_string(io, v.str)
    else
        write(io, k == JSONArray ? '[' : '{')
        for i in eachindex(v.items)
            i > 1 && write(io, ", ")
            if k == JSONObject
                _write_json_string(io, v.keys[i])
                write(io, ": ")
            end
            write_json(io, v.items[i])
        end
        write(io, k == JSONArray ? ']' : '}')
    end
    return nothing
end

function _write_json_string(io::Base.IO, s::String)
    write(io, '"')
    for c in s
        if c == '"' || c == '\\'
            write(io, '\\', c)
        elseif !isvalid(c)
            write(io, '�')
        elseif c < ' '
            write(io, "\\u", string(UInt16(c); base = 16, pad = 4))
        else
            write(io, c)
        end
    end
    write(io, '"')
    return nothing
end
