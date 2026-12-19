# Checker of the math files of `PureXC/math/` (format: `PureXC/math/FORMAT.md`). A file that
# passes holds numbers, equations and our own names only: no comment, no unknown key, no node
# outside the whitelist and no undefined name. Standard library only.
#
#     julia PureXC/gen/check_math.jl FILE...      # exit status 1 if any file has a problem
#
# The standard-library TOML parser decides whether the file is TOML; the values are then read by the
# reader of the format's subset (`read_doc!`) into concretely typed tables, so that no `Any`-valued
# container enters the checks.
module CheckMath

using TOML
using StrictMode: @strict_policy

export check_math

const TOP_KEYS = ("format", "name", "libxc", "id", "frame", "use")
const REQUIRED_KEYS = ("format", "name", "libxc", "id", "frame")
const TABLES = ("constants", "params", "define", "thresholds", "result")
const FRAMES = (:lda_x, :lda_c, :gga_x, :gga_c, :mgga_x, :mix)
const CALLS_1 = (:sqrt, :cbrt, :exp, :log, :atan, :erf)
const OPERATORS = (:+, :-, :*, :/, :^)
const COMPARISONS = (:<, :<=, :>, :>=, :(==))
const RESERVED = (:pi, :poly, :ifelse, :min, :max, CALLS_1...)
const DECIMAL = r"^[+-]?[0-9]+(\.[0-9]+)?([eE][+-]?[0-9]+)?$"
const IDENTIFIER = r"^[A-Za-z][A-Za-z0-9_]*$"
const LOWER_NAME = r"^[a-z][a-z0-9_]*$"
const HEADER = r"^\[([A-Za-z][A-Za-z0-9_]*(?:\.[A-Za-z][A-Za-z0-9_]*)?)\]$"
const ASSIGNMENT = r"^([A-Za-z][A-Za-z0-9_]*)\s*=\s*(.*)$"
const STRING_LITERAL = r"\"((?:[^\"\\]|\\.)*)\""

# The input names and the result keys a frame fixes.
frame_inputs(frame::Symbol)::Vector{Symbol} =
    frame === :lda_x ? [:n] : frame === :lda_c ? [:rs, :zeta] : frame === :gga_x ? [:s] :
    frame === :gga_c ? [:rs, :zeta, :t] : frame === :mgga_x ? [:s, :alpha] : Symbol[]
frame_results(frame::Symbol)::Vector{String} =
    frame === :lda_x || frame === :lda_c || frame === :gga_c ? ["energy_per_particle"] :
    frame === :mix ? String[] : ["enhancement"]

# One value of a file: a string, an integer or an array of strings.
struct Item
    kind::Symbol
    text::String
    number::Int
    list::Vector{String}
end

const Table = Dict{String, Item}
const Doc = Dict{String, Table}

_integer_literal(a) = a isa Integer || (a isa Expr && a.head === :call && length(a.args) == 2 && a.args[1] === :- && a.args[2] isa Integer)

# Records every problem of the expression tree `x` (at position `where_`) in `errs` and every name it
# uses in `refs`. `condition` is true where a comparison is the condition of an `ifelse`.
function walk!(errs::Vector{String}, refs::Vector{Symbol}, x, where_::String, condition::Bool)::Nothing
    if x isa Integer
        return nothing
    elseif x isa Symbol
        x === :pi || push!(refs, x)
        return nothing
    elseif !(x isa Expr)
        push!(errs, "$where_: a $(typeof(x)) literal is not allowed (write a number as a decimal string in [constants] or [params])")
        return nothing
    end
    if x.head !== :call
        push!(errs, "$where_: node `$(x.head)` is not allowed")
        return nothing
    end
    f = x.args[1]
    args = view(x.args, 2:length(x.args))
    n = length(args)
    if f === :(//)
        (n == 2 && all(_integer_literal, args)) || push!(errs, "$where_: `//` takes two integer literals")
    elseif f in OPERATORS
        (n == 2 || (n == 1 && (f === :+ || f === :-))) || push!(errs, "$where_: wrong number of arguments to `$f`")
        foreach(a -> walk!(errs, refs, a, where_, false), args)
    elseif f in CALLS_1
        n == 1 || push!(errs, "$where_: `$f` takes one argument")
        foreach(a -> walk!(errs, refs, a, where_, false), args)
    elseif f === :min || f === :max
        n == 2 || push!(errs, "$where_: `$f` takes two arguments")
        foreach(a -> walk!(errs, refs, a, where_, false), args)
    elseif f === :ifelse
        if n == 3
            walk!(errs, refs, args[1], where_, true)
            walk!(errs, refs, args[2], where_, false)
            walk!(errs, refs, args[3], where_, false)
        else
            push!(errs, "$where_: `ifelse` takes three arguments")
        end
    elseif f === :poly
        n >= 2 || push!(errs, "$where_: `poly` takes a variable and at least one coefficient")
        foreach(a -> walk!(errs, refs, a, where_, false), args)
    elseif f isa Symbol && f in COMPARISONS
        condition || push!(errs, "$where_: a comparison is allowed only as the condition of `ifelse`")
        n == 2 || push!(errs, "$where_: wrong number of arguments to `$f`")
        foreach(a -> walk!(errs, refs, a, where_, false), args)
    else
        push!(errs, "$where_: call `$f` is not allowed")
    end
    return nothing
end

# A decimal literal (where `decimal_ok`) or an expression string using only the names in `allowed`.
# Returns the names the expression uses.
function check_value!(errs::Vector{String}, value::String, where_::String, allowed::Set{Symbol}, decimal_ok::Bool)::Vector{Symbol}
    refs = Symbol[]
    if occursin(DECIMAL, value)
        decimal_ok || push!(errs, "$where_: a decimal literal is not allowed here")
        return refs
    end
    ex = try
        Meta.parse(value)::Union{Expr, Symbol, Int, Float64, String, Bool, Char, Nothing}
    catch
        push!(errs, "$where_: `$value` is not a valid expression")
        return refs
    end
    if ex isa Expr && (ex.head === :incomplete || ex.head === :error)
        push!(errs, "$where_: `$value` is not a valid expression")
        return refs
    end
    walk!(errs, refs, ex, where_, false)
    for r in refs
        r in allowed || push!(errs, "$where_: undefined name `$r`")
    end
    return refs
end

# The value text of a basic string literal, or `nothing` with an escape this format does not use.
function unescape(s::AbstractString)::Union{String, Nothing}
    occursin(r"\\[^\"\\]", s) && return nothing
    return replace(s, "\\\"" => "\"", "\\\\" => "\\")
end

# The item written as `text`, or `nothing` where it is not a string, an integer or an array of strings.
function parse_item(text::AbstractString)::Union{Item, Nothing}
    m = match(r"^\"((?:[^\"\\]|\\.)*)\"$", text)
    if !isnothing(m)
        s = unescape(m[1]::SubString{String})
        return isnothing(s) ? nothing : Item(:string, s, 0, String[])
    end
    n = tryparse(Int, text)
    isnothing(n) || return Item(:integer, "", n, String[])
    if startswith(text, '[') && endswith(text, ']')
        inner = text[2:(end - 1)]
        out = String[]
        for lit in eachmatch(STRING_LITERAL, inner)
            s = unescape(lit.captures[1]::SubString{String})
            isnothing(s) && return nothing
            push!(out, s)
        end
        isempty(strip(replace(inner, STRING_LITERAL => "", "," => ""))) || return nothing
        return Item(:strings, "", 0, out)
    end
    return nothing
end

# The file's tables, by name ("" for the top level, "result.weights", "variant.<name>"), with the
# problems of lines outside the format's subset recorded in `errs`.
function read_doc!(errs::Vector{String}, text::String)::Doc
    doc = Doc("" => Table())
    current = ""
    no = 0
    for raw in split(text, '\n')
        no += 1
        line = strip(raw)
        isempty(line) && continue
        if startswith(line, '[')
            m = match(HEADER, line)
            if isnothing(m)
                push!(errs, "line $no: unsupported table header")
                current = "<unreadable>"
            else
                current = String(m[1]::SubString{String})
            end
            get!(doc, current, Table())
            continue
        end
        m = match(ASSIGNMENT, line)
        if isnothing(m)
            push!(errs, "line $no: not a `key = value` line of the format")
            continue
        end
        item = parse_item(strip(m[2]::SubString{String}))
        if isnothing(item)
            push!(errs, "line $no: the value of `$(m[1])` is not a string, an integer or a one-line array of strings")
            continue
        end
        doc[current][String(m[1]::SubString{String})] = item
    end
    return doc
end

# The strings of the table `t` (named `table` in messages); another kind of value is a problem.
function strings_of!(errs::Vector{String}, t::Table, table::String)::Dict{String, String}
    out = Dict{String, String}()
    for (k, v) in t
        if v.kind === :string
            out[k] = v.text
        else
            push!(errs, "[$table].$k: must be a string")
        end
    end
    return out
end

# The string at key `k` of `t`, "" where absent or not a string.
function string_at!(errs::Vector{String}, t::Table, k::String)::String
    v = get(t, k, nothing)
    isnothing(v) && return ""
    v.kind === :string && return v.text
    push!(errs, "$k must be a string")
    return ""
end

function integer_at(t::Table, k::String)::Union{Int, Nothing}
    v = get(t, k, nothing)
    (isnothing(v) || v.kind !== :integer) && return nothing
    return v.number
end

function strings_at!(errs::Vector{String}, t::Table, k::String)::Vector{String}
    v = get(t, k, nothing)
    isnothing(v) && return String[]
    v.kind === :strings && return v.list
    push!(errs, "$k must be an array of strings")
    return String[]
end

# Whether `s` depends on itself, directly or through others, in `deps`: a name with no order.
function visit!(state::Dict{Symbol, Int}, deps::Dict{Symbol, Vector{Symbol}}, s::Symbol)::Bool
    st = get(state, s, 0)
    st == 1 && return false
    st == 2 && return true
    haskey(deps, s) || return true
    state[s] = 1
    ok = true
    for r in deps[s]
        ok &= visit!(state, deps, r)
    end
    state[s] = 2
    return ok
end

function check_acyclic!(errs::Vector{String}, deps::Dict{Symbol, Vector{Symbol}})::Nothing
    state = Dict{Symbol, Int}()
    for s in sort!(collect(keys(deps)))
        if !visit!(state, deps, s)
            push!(errs, "[define]: `$s` depends on itself")
            break
        end
    end
    return nothing
end

function check_variant!(errs::Vector{String}, vn::String, vt::Table, params::Dict{String, String})::Nothing
    for k in sort!(collect(keys(vt)))
        v = vt[k]
        if k == "libxc"
            v.kind === :string || push!(errs, "[variant.$vn].libxc must be a string")
        elseif k == "id"
            v.kind === :integer || push!(errs, "[variant.$vn].id must be an integer")
        elseif haskey(params, k)
            if v.kind === :string
                check_value!(errs, v.text, "[variant.$vn].$k", Set{Symbol}(), true)
            else
                push!(errs, "[variant.$vn].$k must be a string")
            end
        else
            push!(errs, "[variant.$vn]: `$k` is neither libxc, id nor a parameter")
        end
    end
    (haskey(vt, "libxc") && haskey(vt, "id")) || push!(errs, "[variant.$vn]: needs libxc and id")
    return nothing
end

function check_names!(errs::Vector{String}, seen::Set{Symbol}, table::String, t::Dict{String, String})::Nothing
    for k in sort!(collect(keys(t)))
        occursin(IDENTIFIER, k) || (push!(errs, "[$table]: `$k` is not a name"); continue)
        s = Symbol(k)
        s in RESERVED && push!(errs, "[$table]: `$k` is a reserved name")
        s in seen && push!(errs, "[$table]: `$k` is defined twice or is an input or used name")
        push!(seen, s)
    end
    return nothing
end

function check_tables!(errs::Vector{String}, doc::Doc, frame::Symbol)::Nothing
    for name in sort!(collect(keys(doc)))
        known = name == "" || name in TABLES || name == "<unreadable>" ||
            (name == "result.weights" && frame === :mix) ||
            (startswith(name, "variant.") && occursin(LOWER_NAME, name[9:end]))
        known || push!(errs, "unknown table `$name`")
    end
    return nothing
end

function check_doc!(errs::Vector{String}, doc::Doc, file::String)::Nothing
    top = doc[""]
    for k in sort!(collect(keys(top)))
        k in TOP_KEYS || push!(errs, "unknown key `$k`")
    end
    for k in REQUIRED_KEYS
        haskey(top, k) || push!(errs, "missing key `$k`")
    end
    integer_at(top, "format") == 1 || push!(errs, "format must be 1")
    name = string_at!(errs, top, "name")
    occursin(LOWER_NAME, name) || push!(errs, "name must match [a-z][a-z0-9_]*")
    name == splitext(basename(file))[1] || push!(errs, "name `$name` is not the file name")
    string_at!(errs, top, "libxc")
    isnothing(integer_at(top, "id")) && push!(errs, "id must be an integer")
    use = strings_at!(errs, top, "use")
    frame = Symbol(string_at!(errs, top, "frame"))
    if !(frame in FRAMES)
        push!(errs, "frame must be one of $(join(FRAMES, ", "))")
        return nothing
    end
    check_tables!(errs, doc, frame)
    inputs = frame_inputs(frame)
    result_keys = frame_results(frame)

    constants = strings_of!(errs, get(doc, "constants", Table()), "constants")
    params = strings_of!(errs, get(doc, "params", Table()), "params")
    define = strings_of!(errs, get(doc, "define", Table()), "define")
    thresholds = strings_of!(errs, get(doc, "thresholds", Table()), "thresholds")

    seen = Set{Symbol}(inputs)
    union!(seen, Symbol.(use))
    check_names!(errs, seen, "constants", constants)
    check_names!(errs, seen, "params", params)
    check_names!(errs, seen, "define", define)
    check_names!(errs, seen, "thresholds", thresholds)

    cnames = Set{Symbol}(Symbol.(keys(constants)))
    pnames = Set{Symbol}(Symbol.(keys(params)))
    dnames = Set{Symbol}(Symbol.(keys(define)))
    for (k, v) in constants
        check_value!(errs, v, "[constants].$k", cnames, true)
    end
    for (k, v) in params
        check_value!(errs, v, "[params].$k", Set{Symbol}(), true)
    end
    for (k, v) in thresholds
        occursin(DECIMAL, v) || push!(errs, "[thresholds].$k: must be a decimal string")
    end
    allowed = union(Set{Symbol}(inputs), Set{Symbol}(Symbol.(use)), cnames, pnames, dnames)
    deps = Dict{Symbol, Vector{Symbol}}()
    for (k, v) in define
        deps[Symbol(k)] = check_value!(errs, v, "[define].$k", allowed, false)
    end
    check_acyclic!(errs, deps)

    result = get(doc, "result", Table())
    for k in sort!(collect(keys(result)))
        k in result_keys || push!(errs, "[result]: unknown key `$k` for frame `$frame`")
    end
    for k in result_keys
        haskey(result, k) || push!(errs, "[result]: missing key `$k` required by frame `$frame`")
    end
    for (k, v) in strings_of!(errs, result, "result")
        check_value!(errs, v, "[result].$k", allowed, false)
    end
    if frame === :mix
        isempty(use) && push!(errs, "frame `mix` needs a non-empty `use`")
        haskey(doc, "result.weights") || push!(errs, "frame `mix` needs [result.weights]")
        for (k, v) in strings_of!(errs, get(doc, "result.weights", Table()), "result.weights")
            k in use || push!(errs, "[result.weights]: `$k` is not in `use`")
            check_value!(errs, v, "[result.weights].$k", Set{Symbol}(), true)
        end
    end
    for name in sort!(collect(keys(doc)))
        startswith(name, "variant.") && check_variant!(errs, name[9:end], doc[name], params)
    end
    return nothing
end

"""
    check_math(path) -> Vector{String}

The problems of the math file `path`; empty if it conforms to `PureXC/math/FORMAT.md`.
"""
function check_math(path::String)::Vector{String}
    errs = String[]
    text = read(path, String)
    occursin('#', text) && push!(errs, "the file contains `#`: no comments allowed")
    parsed = TOML.tryparse(text)
    if parsed isa TOML.ParserError
        push!(errs, "not TOML: $(parsed.type)")
        return errs
    end
    check_doc!(errs, read_doc!(errs, text), path)
    return errs
end

function main(args::Vector{String})::Int
    bad = 0
    for f in args
        errs = check_math(f)
        for e in errs
            println(f, ": ", e)
        end
        bad += !isempty(errs)
    end
    return iszero(bad) ? 0 : 1
end

@strict_policy (:typestable, :noboxing)

end

abspath(PROGRAM_FILE) == @__FILE__ && exit(CheckMath.main(copy(ARGS)))
