# Checker of the math files of `PureXC/math/` (format: `PureXC/math/FORMAT.md`). A file that
# passes holds numbers, equations and our own names only: no comment, no unknown key, no node
# outside the whitelist and no undefined name. Standard library only.
#
#     julia PureXC/gen/check_math.jl FILE...      # exit status 1 if any file has a problem
#
# The standard-library TOML parser decides whether the file is TOML; the values are then read by the
# reader of the format's subset (`read_doc!`) into concretely typed tables, so that no `Any`-valued
# container enters the checks. Whether a component exists and has the parameters a file sets is not
# checked: the file may be written before the component.
module CheckMath

using TOML
using StrictMode: @strict_policy

export check_math

const TOP_KEYS = ("format", "name", "libxc", "id", "frame", "dimension", "use", "external")
const REQUIRED_KEYS = ("format", "name", "libxc", "id", "frame")
const TABLES = ("source", "constants", "params", "params.arrays", "define", "thresholds", "result", "exact_exchange", "nonlocal")
const FRAMES = (:general, :lda_x, :lda_c, :gga_x, :gga_c, :gga_k, :mgga_x, :mix)
const ENERGY_KEYS = ("energy_per_particle", "energy_per_volume")
const SPIN_ENERGY_KEYS = ("spin_energy", "spin_enhancement_x", "spin_enhancement_k")
# A potential without an energy: per spin, and one for both spins from total inputs.
const SPIN_POTENTIAL_KEY = "spin_potential"
const TOTAL_POTENTIAL_KEY = "potential"
const EXCHANGE_KINDS = ("erf", "erfgau", "yukawa")
const NONLOCAL_KINDS = ("vv10", "rvv10")
const CALLS_1 = (
    :sqrt, :cbrt, :exp, :expm1, :log, :log1p, :sin, :cos, :tan, :asin, :acos, :atan, :sinh, :cosh, :tanh,
    :asinh, :acosh, :atanh, :abs, :erf, :erfc, :erfcx, :expint_e1, :expint_e1x, :lambertw,
    :airyai, :airyaiprime, :airybi, :airybiprime, :besseli0, :besseli1, :besselk0, :besselk1, :dilog,
)
const OPERATORS = (:+, :-, :*, :/, :^)
const COMPARISONS = (:<, :<=, :>, :>=, :(==))
const RESERVED = (
    :pi, :inf, :poly, :poly2, :legendre, :legendre2, :sum, :root, :integral, :ifelse, :min, :max,
    :of, :libxc, :id, :doi, :checked, CALLS_1...,
)
# The inputs a component may replace, the stems of the one-channel inputs, and the total inputs.
const RAW_INPUTS = (:n_a, :n_b, :sigma_a, :sigma_ab, :sigma_b, :lapl_a, :lapl_b, :tau_a, :tau_b)
const CHANNEL_STEMS = (:n, :sigma, :lapl, :tau, :x, :s, :u, :q, :y, :ex, :tau_tf, :tau_w, :alpha, :z)
const CHANNEL_NOT_1D = (:s, :q, :ex, :tau_tf, :alpha)
const TOTAL_INPUTS = (:n, :zeta, :rs, :sigma_ab, :sigma, :lapl, :tau, :x, :s, :q, :phi, :t, :tau_w, :tau_tf)
const TOTAL_ONLY_3D = (:x, :s, :q, :phi, :t)
const DECIMAL = r"^[+-]?[0-9]+(\.[0-9]+)?([eE][+-]?[0-9]+)?$"
const INTEGER = r"^[+-]?[0-9]+$"
const IDENTIFIER = r"^[A-Za-z][A-Za-z0-9_]*$"
const LOWER_NAME = r"^[a-z][a-z0-9_]*$"
const HEADER = r"^\[([A-Za-z][A-Za-z0-9_]*(?:\.[A-Za-z][A-Za-z0-9_]*)?)\]$"
const ASSIGNMENT = r"^([A-Za-z][A-Za-z0-9_]*)\s*=\s*(.*)$"
const STRING_LITERAL = r"\"((?:[^\"\\]|\\.)*)\""
const ROW = r"\[[^\[\]]*\]"

# The names `<stem>_a` and `<stem>_b` of the name `<stem>_s`.
function both_channels(name::Symbol)::Vector{Symbol}
    stem = chop(String(name); tail = 2)
    return [Symbol(stem, :_a), Symbol(stem, :_b)]
end

# The one-channel inputs, with names ending in `_s`, which `[spin]` sees.
function channel_inputs(frame::Symbol, dimension::Int)::Vector{Symbol}
    out = Symbol[]
    frame === :general || return out
    for stem in CHANNEL_STEMS
        dimension == 1 && stem in CHANNEL_NOT_1D && continue
        push!(out, Symbol(stem, :_s))
    end
    return out
end

# The inputs that `[define]` and `[result]` see.
function total_inputs(frame::Symbol, dimension::Int)::Vector{Symbol}
    frame === :lda_x && return [:n]
    frame === :lda_c && return [:rs, :zeta]
    (frame === :gga_x || frame === :gga_k) && return [:s, :x_s]
    frame === :gga_c && return [:rs, :zeta, :t]
    frame === :mgga_x && return [:s, :alpha, :x_s, :y_s, :z_s]
    out = Symbol[]
    frame === :general || return out
    for name in TOTAL_INPUTS
        dimension != 3 && name in TOTAL_ONLY_3D && continue
        dimension == 1 && name === :tau_tf && continue
        push!(out, name)
    end
    for name in channel_inputs(frame, dimension)
        append!(out, both_channels(name))
    end
    return out
end

# The lowest and the highest dimension of a frame.
frame_dimensions(frame::Symbol)::Tuple{Int, Int} =
    frame === :gga_c ? (3, 3) : (frame === :gga_x || frame === :gga_k || frame === :mgga_x) ? (2, 3) : (1, 3)

# One value of a file: a string, an integer, an array of strings or an array of such arrays (`rows`).
struct Item
    kind::Symbol
    text::String
    number::Int
    list::Vector{String}
    rows::Vector{Vector{String}}
end
Item(kind::Symbol, text::String, number::Int, list::Vector{String}) = Item(kind, text, number, list, Vector{String}[])

const Table = Dict{String, Item}
const Doc = Dict{String, Table}

# The names an expression may use: values, arrays with their shapes (0 rows for a one-dimensional
# array), and components that may be called.
struct Scope
    values::Set{Symbol}
    arrays::Dict{Symbol, Tuple{Int, Int}}
    callable::Set{Symbol}
end
Scope(values::Set{Symbol}) = Scope(values, Dict{Symbol, Tuple{Int, Int}}(), Set{Symbol}())

# The digits of an integer literal beyond the range of `Int`, which the parser gives as a macro call on them; "" for any
# other node.
function wide_integer(@nospecialize(a))::String
    a isa Expr && a.head === :macrocall && length(a.args) == 3 || return ""
    digits_ = a.args[3]
    return digits_ isa String && occursin(INTEGER, digits_) ? digits_ : ""
end
_unsigned_literal(@nospecialize(a)) = a isa Integer || !isempty(wide_integer(a))
_integer_literal(@nospecialize(a)) = _unsigned_literal(a) || (a isa Expr && a.head === :call && length(a.args) == 2 && a.args[1] === :- && _unsigned_literal(a.args[2]))
_infinite(@nospecialize(a)) = a === :inf || (a isa Expr && a.head === :call && length(a.args) == 2 && a.args[1] === :- && a.args[2] === :inf)

# Checks the arguments of the call `x` from the `from`-th on, each as an expression of its own.
function walk_arguments!(errs::Vector{String}, refs::Vector{Symbol}, x::Expr, where_::String, scope::Scope, from::Int)::Nothing
    for i in (from + 1):length(x.args)
        walk!(errs, refs, x.args[i], where_, scope, false)
    end
    return nothing
end

# Checks that `a` names an array with rows (`matrix`) or a one-dimensional one.
function check_array!(errs::Vector{String}, @nospecialize(a), where_::String, scope::Scope, f::Symbol, matrix::Bool)::Nothing
    if !(a isa Symbol && haskey(scope.arrays, a))
        push!(errs, "$where_: `$f` takes the name of an array of [params.arrays]")
    elseif (scope.arrays[a][1] > 0) != matrix
        shape = matrix ? "an array of rows" : "a one-dimensional array"
        push!(errs, "$where_: `$f` takes $shape")
    end
    return nothing
end

# sum(expr, A, B, ...): inside `expr` the listed arrays are values.
function walk_sum!(errs::Vector{String}, refs::Vector{Symbol}, x::Expr, where_::String, scope::Scope)::Nothing
    if length(x.args) < 3
        push!(errs, "$where_: `sum` takes an expression and at least one array")
        return nothing
    end
    values = copy(scope.values)
    arrays = copy(scope.arrays)
    len = -1
    for i in 3:length(x.args)
        a = x.args[i]
        check_array!(errs, a, where_, scope, :sum, false)
        if a isa Symbol && haskey(scope.arrays, a)
            n = scope.arrays[a][2]
            len == -1 || n == len || push!(errs, "$where_: the arrays of `sum` differ in length")
            len = n
            push!(values, a)
            delete!(arrays, a)
        end
    end
    inner = Symbol[]
    walk!(errs, inner, x.args[2], where_, Scope(values, arrays, scope.callable), false)
    for r in inner
        haskey(scope.arrays, r) || push!(refs, r)
    end
    return nothing
end

# root(v, lo, hi, expr) and integral(v, lo, hi, expr): `v` is a value inside `expr` only.
function walk_bound!(errs::Vector{String}, refs::Vector{Symbol}, x::Expr, where_::String, scope::Scope, f::Symbol)::Nothing
    if length(x.args) != 5
        push!(errs, "$where_: `$f` takes an unknown, two bounds and an expression")
        return nothing
    end
    v = x.args[2]
    if !(v isa Symbol)
        push!(errs, "$where_: the first argument of `$f` is a new name")
        return nothing
    end
    if v in RESERVED || v in scope.values || haskey(scope.arrays, v) || v in scope.callable
        push!(errs, "$where_: the unknown `$v` of `$f` is already a name")
    end
    for i in 3:4
        _infinite(x.args[i]) || walk!(errs, refs, x.args[i], where_, scope, false)
    end
    values = copy(scope.values)
    push!(values, v)
    inner = Symbol[]
    walk!(errs, inner, x.args[5], where_, Scope(values, scope.arrays, scope.callable), false)
    v in inner || push!(errs, "$where_: the expression of `$f` does not contain `$v`")
    for r in inner
        r === v || push!(refs, r)
    end
    return nothing
end

# Records every problem of the expression tree `x` (at position `where_`) in `errs` and every value
# name and called component it uses in `refs`. `condition` is true where a comparison is the condition
# of an `ifelse`.
function walk!(errs::Vector{String}, refs::Vector{Symbol}, @nospecialize(x), where_::String, scope::Scope, condition::Bool)::Nothing
    if (x isa Integer && !(x isa Bool)) || !isempty(wide_integer(x))
        return nothing
    elseif x isa Symbol
        if x === :pi
            return nothing
        elseif haskey(scope.arrays, x)
            push!(errs, "$where_: the array `$x` is allowed only as an argument of an array function")
        elseif x in scope.values
            push!(refs, x)
        else
            push!(errs, "$where_: undefined name `$x`")
        end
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
    if !(f isa Symbol)
        push!(errs, "$where_: call `$f` is not allowed")
        return nothing
    end
    n = length(x.args) - 1
    if f === :(//)
        (n == 2 && _integer_literal(x.args[2]) && _integer_literal(x.args[3])) || push!(errs, "$where_: `//` takes two integer literals")
    elseif f in OPERATORS
        # The parser joins a chain of `+` or of `*` into one call.
        ok = n == 2 || (n > 2 && (f === :+ || f === :*)) || (n == 1 && (f === :+ || f === :-))
        ok || push!(errs, "$where_: wrong number of arguments to `$f`")
        walk_arguments!(errs, refs, x, where_, scope, 1)
    elseif f in CALLS_1
        n == 1 || push!(errs, "$where_: `$f` takes one argument")
        walk_arguments!(errs, refs, x, where_, scope, 1)
    elseif f === :min || f === :max
        n == 2 || push!(errs, "$where_: `$f` takes two arguments")
        walk_arguments!(errs, refs, x, where_, scope, 1)
    elseif f === :ifelse
        if n == 3
            walk!(errs, refs, x.args[2], where_, scope, true)
            walk_arguments!(errs, refs, x, where_, scope, 2)
        else
            push!(errs, "$where_: `ifelse` takes three arguments")
        end
    elseif f === :poly
        a = n == 2 ? x.args[3] : nothing
        if a isa Symbol && haskey(scope.arrays, a)
            walk!(errs, refs, x.args[2], where_, scope, false)
            check_array!(errs, a, where_, scope, f, false)
        else
            n >= 2 || push!(errs, "$where_: `poly` takes a variable and at least one coefficient")
            walk_arguments!(errs, refs, x, where_, scope, 1)
        end
    elseif f === :legendre
        if n == 2
            walk!(errs, refs, x.args[2], where_, scope, false)
            check_array!(errs, x.args[3], where_, scope, f, false)
        else
            push!(errs, "$where_: `$f` takes a variable and an array")
        end
    elseif f === :poly2 || f === :legendre2
        if n == 3
            walk!(errs, refs, x.args[2], where_, scope, false)
            walk!(errs, refs, x.args[3], where_, scope, false)
            check_array!(errs, x.args[4], where_, scope, f, true)
        else
            push!(errs, "$where_: `$f` takes two variables and an array")
        end
    elseif f === :sum
        walk_sum!(errs, refs, x, where_, scope)
    elseif f === :root || f === :integral
        walk_bound!(errs, refs, x, where_, scope, f)
    elseif f in COMPARISONS
        condition || push!(errs, "$where_: a comparison is allowed only as the condition of `ifelse`")
        n == 2 || push!(errs, "$where_: wrong number of arguments to `$f`")
        walk_arguments!(errs, refs, x, where_, scope, 1)
    elseif f in scope.callable
        1 <= n <= 3 || push!(errs, "$where_: the component `$f` takes one to three arguments")
        push!(refs, f)
        walk_arguments!(errs, refs, x, where_, scope, 1)
    else
        push!(errs, "$where_: call `$f` is not allowed")
    end
    return nothing
end

# Checks an integer, a decimal literal (where `decimal_ok`) or an expression string that uses only
# the names of `scope`. Returns the names the expression uses.
function check_value!(errs::Vector{String}, value::String, where_::String, scope::Scope, decimal_ok::Bool)::Vector{Symbol}
    refs = Symbol[]
    if occursin(DECIMAL, value)
        decimal_ok || occursin(INTEGER, value) || push!(errs, "$where_: a decimal literal is not allowed here")
        return refs
    end
    ex = try
        Meta.parse(value)::Union{Expr, Symbol, Int, Float64, String, Bool, Char, Nothing}
    catch
        push!(errs, "$where_: `$value` does not parse")
        return refs
    end
    if isnothing(ex) || (ex isa Expr && (ex.head === :incomplete || ex.head === :error))
        push!(errs, "$where_: `$value` does not parse")
        return refs
    end
    walk!(errs, refs, ex, where_, scope, false)
    return refs
end

# The value text of a basic string literal, or `nothing` with an escape this format does not use.
function unescape(s::AbstractString)::Union{String, Nothing}
    occursin(r"\\[^\"\\]", s) && return nothing
    return replace(s, "\\\"" => "\"", "\\\\" => "\\")
end

# The strings of the text between the brackets of an array, or `nothing` where it holds anything else.
function parse_strings(inner::AbstractString)::Union{Vector{String}, Nothing}
    out = String[]
    for lit in eachmatch(STRING_LITERAL, inner)
        s = unescape(lit.captures[1]::SubString{String})
        isnothing(s) && return nothing
        push!(out, s)
    end
    isempty(strip(replace(inner, STRING_LITERAL => "", "," => ""))) || return nothing
    return out
end

# The item written as `text`, or `nothing` where it is not a string, an integer, an array of strings
# or an array of arrays of strings.
function parse_item(text::AbstractString)::Union{Item, Nothing}
    m = match(r"^\"((?:[^\"\\]|\\.)*)\"$", text)
    if !isnothing(m)
        s = unescape(m[1]::SubString{String})
        return isnothing(s) ? nothing : Item(:string, s, 0, String[])
    end
    n = tryparse(Int, text)
    isnothing(n) || return Item(:integer, "", n, String[])
    (startswith(text, '[') && endswith(text, ']') && length(text) >= 2) || return nothing
    inner = String(strip(chop(text; head = 1, tail = 1)))
    if startswith(inner, '[')
        rows = Vector{String}[]
        for r in eachmatch(ROW, inner)
            row = parse_strings(String(chop(r.match; head = 1, tail = 1)))
            isnothing(row) && return nothing
            push!(rows, row)
        end
        isempty(strip(replace(inner, ROW => "", "," => ""))) || return nothing
        return Item(:rows, "", 0, String[], rows)
    end
    list = parse_strings(inner)
    return isnothing(list) ? nothing : Item(:strings, "", 0, list)
end

# The number of brackets `text` leaves open, those inside strings not counted.
function open_brackets(text::String)::Int
    bare = replace(text, STRING_LITERAL => "")
    return count(==('['), bare) - count(==(']'), bare)
end

# The file's tables, by name ("" for the top level, "result.weights", "variant.<name>"), with the
# problems of lines outside the format's subset recorded in `errs`. An array may span lines.
function read_doc!(errs::Vector{String}, text::String)::Doc
    doc = Doc("" => Table())
    current = ""
    lines = split(text, '\n')
    no = firstindex(lines)
    while no <= lastindex(lines)
        start = no
        line = String(strip(lines[no]))
        no += 1
        isempty(line) && continue
        if startswith(line, '[')
            h = match(HEADER, line)
            if isnothing(h)
                push!(errs, "line $start: unsupported table header")
                current = "<unreadable>"
            else
                current = String(h[1]::SubString{String})
            end
            get!(doc, current, Table())
            continue
        end
        while occursin(ASSIGNMENT, line) && open_brackets(line) > 0 && no <= lastindex(lines)
            line = string(line, ' ', strip(lines[no]))
            no += 1
        end
        m = match(ASSIGNMENT, line)
        if isnothing(m)
            push!(errs, "line $start: not a `key = value` line of the format")
            continue
        end
        item = parse_item(strip(m[2]::SubString{String}))
        if isnothing(item)
            push!(errs, "line $start: the value of `$(m[1])` is not a string, an integer or an array of strings")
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

# The shape (rows, columns) of the array `item`, with 0 rows for a one-dimensional array, after
# checking its entries; `nothing` where it is not a non-empty array of values.
function check_entries!(errs::Vector{String}, item::Item, where_::String)::Union{Tuple{Int, Int}, Nothing}
    none = Scope(Set{Symbol}())
    if item.kind === :strings && !isempty(item.list)
        for v in item.list
            check_value!(errs, v, where_, none, true)
        end
        return (0, length(item.list))
    elseif item.kind === :rows
        columns = length(first(item.rows))
        for row in item.rows
            length(row) == columns || push!(errs, "$where_: the rows differ in length")
            for v in row
                check_value!(errs, v, where_, none, true)
            end
        end
        return (length(item.rows), columns)
    end
    push!(errs, "$where_: must be a non-empty array of strings or of rows of strings")
    return nothing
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
            push!(errs, "`$s` depends on itself")
            break
        end
    end
    return nothing
end

# The keys `doi` and `checked` of `[source]` (`required`) or of a variant.
function check_source!(errs::Vector{String}, t::Table, where_::String, required::Bool)::Nothing
    required || haskey(t, "doi") || haskey(t, "checked") || return nothing
    (haskey(t, "doi") && haskey(t, "checked")) || push!(errs, "$where_: needs both `doi` and `checked`")
    doi = strings_at!(errs, t, "doi")
    checked = string_at!(errs, t, "checked")
    checked == "paper" || checked == "libxc" || push!(errs, "$where_: `checked` must be `paper` or `libxc`")
    checked == "paper" && isempty(doi) && push!(errs, "$where_: a file checked against the paper needs its DOI")
    for d in doi
        (startswith(d, "10.") && occursin('/', d)) || push!(errs, "$where_: `$d` is not a DOI")
    end
    return nothing
end

function check_variant!(errs::Vector{String}, vn::String, vt::Table, params::Dict{String, String}, arrays::Dict{Symbol, Tuple{Int, Int}})::Nothing
    none = Scope(Set{Symbol}())
    for k in sort!(collect(keys(vt)))
        v = vt[k]
        if k == "libxc"
            v.kind === :string || push!(errs, "[variant.$vn].libxc must be a string")
        elseif k == "id"
            v.kind === :integer || push!(errs, "[variant.$vn].id must be an integer")
        elseif k == "doi" || k == "checked"
            continue
        elseif haskey(params, k)
            if v.kind === :string
                check_value!(errs, v.text, "[variant.$vn].$k", none, true)
            else
                push!(errs, "[variant.$vn].$k must be a string")
            end
        elseif haskey(arrays, Symbol(k))
            shape = check_entries!(errs, v, "[variant.$vn].$k")
            isnothing(shape) || shape == arrays[Symbol(k)] || push!(errs, "[variant.$vn].$k: the shape differs from that in [params.arrays]")
        else
            push!(errs, "[variant.$vn]: `$k` is neither libxc, id nor a parameter")
        end
    end
    (haskey(vt, "libxc") && haskey(vt, "id")) || push!(errs, "[variant.$vn]: needs libxc and id")
    check_source!(errs, vt, "[variant.$vn]", false)
    return nothing
end

# Checks that each of `names` is a name not yet in `seen`, and adds it there.
function check_names!(errs::Vector{String}, seen::Set{Symbol}, table::String, names::Vector{String})::Nothing
    for k in names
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
            (name == "spin" && frame === :general) || (name == "result.weights" && frame === :mix) ||
            startswith(name, "component.") || startswith(name, "exact_exchange.") ||
            (startswith(name, "variant.") && occursin(LOWER_NAME, name[9:end]))
        known || push!(errs, "unknown table `$name`")
    end
    return nothing
end

# One key `k` of [exact_exchange] or [nonlocal]: `known` says whether it is a number of the table; its
# value uses the names of `scope`.
function check_term_key!(errs::Vector{String}, k::String, v::String, table::String, known::Bool, kind_ok::Bool, scope::Scope)::Nothing
    if k == "kind"
        kind_ok || push!(errs, "[$table].kind: `$v` is not a kind of the format")
    elseif known
        check_value!(errs, v, "[$table].$k", scope, true)
    else
        push!(errs, "[$table]: unknown key `$k`")
    end
    return nothing
end

function check_terms!(errs::Vector{String}, doc::Doc, scope::Scope)::Nothing
    for name in sort!(collect(keys(doc)))
        t = doc[name]
        if name == "nonlocal"
            for (k, v) in strings_of!(errs, t, name)
                check_term_key!(errs, k, v, name, k == "b" || k == "C", v in NONLOCAL_KINDS, scope)
            end
            (haskey(t, "kind") && haskey(t, "b") && haskey(t, "C")) || push!(errs, "[nonlocal]: needs kind, b and C")
        elseif name == "exact_exchange" || startswith(name, "exact_exchange.")
            for (k, v) in strings_of!(errs, t, name)
                check_term_key!(errs, k, v, name, k == "alpha" || k == "beta" || k == "omega", v in EXCHANGE_KINDS, scope)
            end
            (haskey(t, "alpha") || haskey(t, "beta")) || push!(errs, "[$name]: needs alpha or beta")
            haskey(t, "beta") && !(haskey(t, "kind") && haskey(t, "omega")) && push!(errs, "[$name]: beta needs kind and omega")
        end
    end
    return nothing
end

# The aliases of the [component.<alias>] tables.
function component_aliases!(errs::Vector{String}, doc::Doc)::Vector{String}
    out = String[]
    for name in sort!(collect(keys(doc)))
        startswith(name, "component.") || continue
        alias = name[11:end]
        push!(out, alias)
        (endswith(alias, "_s") || endswith(alias, "_a") || endswith(alias, "_b")) &&
            push!(errs, "[$name]: an alias does not end in _s, _a or _b")
    end
    return out
end

# The keys of [component.<alias>]. Returns the names on which the replaced inputs depend.
function check_component!(errs::Vector{String}, t::Table, table::String, frame::Symbol, numbers::Scope, total::Scope)::Vector{Symbol}
    refs = Symbol[]
    haskey(t, "of") || push!(errs, "[$table]: needs `of`")
    for (k, v) in strings_of!(errs, t, table)
        if k == "of"
            occursin(LOWER_NAME, v) || push!(errs, "[$table].of: `$v` is not a name")
        elseif Symbol(k) in RAW_INPUTS
            frame === :general || push!(errs, "[$table].$k: only the frame `general` replaces inputs")
            append!(refs, check_value!(errs, v, "[$table].$k", total, false))
        else
            check_value!(errs, v, "[$table].$k", numbers, true)
        end
    end
    return refs
end

function check_weights!(errs::Vector{String}, doc::Doc, components::Vector{String}, numbers::Scope)::Nothing
    isempty(components) && push!(errs, "frame `mix` needs a component")
    isempty(get(doc, "result", Table())) || push!(errs, "[result]: frame `mix` has only [result.weights]")
    haskey(doc, "result.weights") || push!(errs, "frame `mix` needs [result.weights]")
    weights = strings_of!(errs, get(doc, "result.weights", Table()), "result.weights")
    for (k, v) in weights
        k in components || push!(errs, "[result.weights]: `$k` is neither in `use` nor an alias")
        check_value!(errs, v, "[result.weights].$k", numbers, true)
    end
    for c in components
        haskey(weights, c) || push!(errs, "[result.weights]: no weight for `$c`")
    end
    return nothing
end

# [result] of every frame but `mix`: the keys of the sums over spin and the potential see the names
# of [spin] (`channel`), the others those of [define] (`total`).
function check_result!(errs::Vector{String}, doc::Doc, frame::Symbol, channel::Scope, total::Scope)::Nothing
    result = strings_of!(errs, get(doc, "result", Table()), "result")
    single = (frame === :lda_x || frame === :lda_c || frame === :gga_c) ? "energy_per_particle" : "enhancement"
    for k in sort!(collect(keys(result)))
        spin = frame === :general && (k in SPIN_ENERGY_KEYS || k == SPIN_POTENTIAL_KEY)
        known = frame === :general ? (spin || k in ENERGY_KEYS || k == TOTAL_POTENTIAL_KEY) : k == single
        known || push!(errs, "[result]: unknown key `$k` for frame `$frame`")
        check_value!(errs, result[k], "[result].$k", spin ? channel : total, false)
    end
    if frame === :general
        isempty(result) && push!(errs, "[result]: frame `general` needs an energy or a potential")
        for k in (SPIN_POTENTIAL_KEY, TOTAL_POTENTIAL_KEY)
            haskey(result, k) && length(result) > 1 && push!(errs, "[result]: `$k` stands alone")
        end
    else
        haskey(result, single) || push!(errs, "[result]: missing key `$single` required by frame `$frame`")
    end
    return nothing
end

function check_top!(errs::Vector{String}, top::Table, file::String)::Nothing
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
    return nothing
end

# The dimension of the file, 3 where it is absent.
function dimension!(errs::Vector{String}, top::Table, frame::Symbol)::Int
    haskey(top, "dimension") || return 3
    d = integer_at(top, "dimension")
    if isnothing(d)
        push!(errs, "dimension must be an integer")
        return 3
    end
    low, high = frame_dimensions(frame)
    low <= d <= high || push!(errs, "frame `$frame` does not exist in dimension $d")
    return d
end

# The expression tables, components, results and variants of a file with a known frame. A name
# `<stem>_s` of [spin] and the channel value `c_s` of a component `c` are `_a` and `_b` outside [spin].
function check_formula!(errs::Vector{String}, doc::Doc, frame::Symbol, dimension::Int, use::Vector{String}, external::Vector{String})::Nothing
    constants = strings_of!(errs, get(doc, "constants", Table()), "constants")
    params = strings_of!(errs, get(doc, "params", Table()), "params")
    spin = strings_of!(errs, get(doc, "spin", Table()), "spin")
    define = strings_of!(errs, get(doc, "define", Table()), "define")
    thresholds = strings_of!(errs, get(doc, "thresholds", Table()), "thresholds")
    array_items = get(doc, "params.arrays", Table())
    components = vcat(use, component_aliases!(errs, doc))

    channel_names = Set{Symbol}(channel_inputs(frame, dimension))
    total_names = Set{Symbol}(total_inputs(frame, dimension))
    seen = union(channel_names, total_names, RAW_INPUTS)
    check_names!(errs, seen, "component", components)
    check_names!(errs, seen, "constants", sort!(collect(keys(constants))))
    check_names!(errs, seen, "params", sort!(collect(keys(params))))
    check_names!(errs, seen, "params.arrays", sort!(collect(keys(array_items))))
    check_names!(errs, seen, "spin", sort!(collect(keys(spin))))

    deps = Dict{Symbol, Vector{Symbol}}()
    constant_scope = Scope(Set{Symbol}(Symbol.(keys(constants))))
    for (k, v) in constants
        deps[Symbol(k)] = check_value!(errs, v, "[constants].$k", constant_scope, true)
    end
    none = Scope(Set{Symbol}())
    for (k, v) in params
        check_value!(errs, v, "[params].$k", none, true)
    end
    for (k, v) in thresholds
        occursin(DECIMAL, v) || push!(errs, "[thresholds].$k: must be a decimal string")
    end
    for k in external
        haskey(params, k) || push!(errs, "external: `$k` is not in [params]")
    end
    arrays = Dict{Symbol, Tuple{Int, Int}}()
    for (k, item) in array_items
        shape = check_entries!(errs, item, "[params.arrays].$k")
        arrays[Symbol(k)] = isnothing(shape) ? (0, 0) : shape
    end

    number_names = union(constant_scope.values, Set{Symbol}(Symbol.(keys(params))))
    callable = Set{Symbol}(Symbol.(components))
    union!(channel_names, number_names)
    union!(total_names, number_names, callable)
    outside = Dict{Symbol, Symbol}()
    for k in sort!(collect(keys(spin)))
        if endswith(k, "_s")
            outside[Symbol(k)] = Symbol(k)
        else
            push!(errs, "[spin]: `$k` does not end in _s")
        end
    end
    if frame === :general
        for c in components
            haskey(outside, Symbol(c, :_s)) && push!(errs, "[spin]: `$(c)_s` is the channel value of the component `$c`")
            outside[Symbol(c, :_s)] = Symbol(c)
        end
    end
    for (own, origin) in outside
        push!(channel_names, own)
        own === origin || (deps[own] = [origin])
        for s in both_channels(own)
            s in seen && push!(errs, "[spin]: the name `$s` made from `$own` is taken")
            push!(seen, s)
            push!(total_names, s)
            deps[s] = [origin]
        end
    end
    check_names!(errs, seen, "define", sort!(collect(keys(define))))
    check_names!(errs, seen, "thresholds", sort!(collect(keys(thresholds))))
    union!(total_names, Symbol.(keys(define)))

    numbers = Scope(number_names)
    channel = Scope(channel_names, arrays, callable)
    total = Scope(total_names, arrays, callable)
    for (k, v) in spin
        deps[Symbol(k)] = check_value!(errs, v, "[spin].$k", channel, false)
    end
    for (k, v) in define
        deps[Symbol(k)] = check_value!(errs, v, "[define].$k", total, false)
    end
    for name in sort!(collect(keys(doc)))
        startswith(name, "component.") || continue
        deps[Symbol(name[11:end])] = check_component!(errs, doc[name], name, frame, numbers, total)
    end
    check_acyclic!(errs, deps)

    if frame === :mix
        check_weights!(errs, doc, components, numbers)
    else
        check_result!(errs, doc, frame, channel, total)
    end
    check_terms!(errs, doc, numbers)
    for name in sort!(collect(keys(doc)))
        startswith(name, "variant.") && check_variant!(errs, name[9:end], doc[name], params, arrays)
    end
    return nothing
end

function check_doc!(errs::Vector{String}, doc::Doc, file::String)::Nothing
    top = doc[""]
    check_top!(errs, top, file)
    use = strings_at!(errs, top, "use")
    external = strings_at!(errs, top, "external")
    frame = Symbol(string_at!(errs, top, "frame"))
    if !(frame in FRAMES)
        push!(errs, "frame must be one of $(join(FRAMES, ", "))")
        return nothing
    end
    dimension = dimension!(errs, top, frame)
    check_tables!(errs, doc, frame)
    haskey(doc, "source") || push!(errs, "missing table [source]")
    source = get(doc, "source", Table())
    for k in sort!(collect(keys(source)))
        k == "doi" || k == "checked" || push!(errs, "[source]: unknown key `$k`")
    end
    check_source!(errs, source, "[source]", true)
    check_formula!(errs, doc, frame, dimension, use, external)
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

abspath(PROGRAM_FILE) == @__FILE__() && exit(CheckMath.main(copy(ARGS)))
