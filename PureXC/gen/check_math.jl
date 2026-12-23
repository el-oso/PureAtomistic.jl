# Checker of the math files of `PureXC/math/` (format: `PureXC/math/FORMAT.md`). A file that
# passes holds numbers, equations and our own names only: no comment, no unknown key, no node
# outside the whitelist and no undefined name. Standard library only.
#
#     julia PureXC/gen/check_math.jl FILE...      # exit status 1 if any file has a problem
#
# The file is read by a reader of the format's subset of TOML (`read_doc!`) into concretely typed tables, and an
# expression by `read_tree` into a tree, so that no `Any`-valued container enters the checks. Whether a component exists and has the parameters a file sets is not
# checked: the file may be written before the component.
module CheckMath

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
    # The elements of an array, each written as `s`, between commas; the last may be followed by one.
    const LIST = r"^\s*(s(\s*,\s*s)*\s*,?)?\s*$"

    # --- text --------------------------------------------------------------------------------------------

    # The text of a part of a message or of generated code: one method per type, so that every conversion is resolved
    # at compile time.
    part(x::String)::String = x
    part(x::SubString{String})::String = String(x)
    part(x::Symbol)::String = String(x)
    part(x::Char)::String = String([x])
    part(x::Bool)::String = x ? "true" : "false"
    part(x::Int)::String = string(x)

    function joined(xs::Vector{String}, separator::String)::String
        io = IOBuffer()
        for i in eachindex(xs)
            i == firstindex(xs) || write(io, separator)
            write(io, xs[i])
        end
        return String(take!(io))
    end
    joined(xs::Vector{Symbol}, separator::String)::String = joined(String[String(x) for x in xs], separator)
    joined(xs::Vector{Int}, separator::String)::String = joined(String[string(x) for x in xs], separator)
    # The parts one after the other as a string, and as a name.
    @inline concat(xs::Vararg{Any, N}) where {N} = joined(String[map(part, xs)...], "")
    @inline symbol(xs::Vararg{Any, N}) where {N} = Symbol(concat(xs...))
    # The elements of `a` and then those of `b`. Base's `vcat` boxes: it reads its arguments from a tuple at a run-time index.
    appended(a::Vector{T}, b::Vector{T}) where {T} = append!(copy(a), b)
    # A path below `dir`, and the last name of a path.
    path_to(dir::String, name::String)::String = concat(dir, "/", name)
    function last_part(path::String)::String
        i = findlast(c -> c == '/' || c == '\\', path)
        return isnothing(i) ? path : String(SubString(path, nextind(path, i)))
    end
    print_line(text::String)::Nothing = println(Core.stdout, text)

    # --- expressions ---------------------------------------------------------------------------------------

    # An expression as a tree. `kind` is :integer or :decimal (a number, its digits in `text`), :name (`name`), :call
    # (the function or operator `name` of `args`) or :none for a text that is no expression of the format. A chain of `+` or of `*` is one call, as in Julia.
    struct Tree
        kind::Symbol
        name::Symbol
        text::String
        args::Vector{Tree}
    end
    name_tree(name::Symbol)::Tree = Tree(:name, name, "", Tree[])
    call_tree(name::Symbol, args::Vector{Tree})::Tree = Tree(:call, name, "", args)
    is_call(x::Tree, f::Symbol, n::Int)::Bool = x.kind === :call && x.name === f && length(x.args) == n

    # The place in the text of an expression up to which it is read; `failed` once it has no tree.
    mutable struct Reader
        const text::String
        at::Int
        failed::Bool
    end

    const NUMBER_TOKEN = r"\G[0-9]+(\.[0-9]*)?([eE][+-]?[0-9]+)?"
    const NAME_TOKEN = r"\G[A-Za-z_][A-Za-z0-9_]*"
    const COMPARISON_TOKENS = (("<=", :<=), (">=", :>=), ("==", :(==)), ("<", :<), (">", :>))

    # The byte at which the next token begins; 0x00 at the end.
    function peek_byte!(r::Reader)::UInt8
        while r.at <= ncodeunits(r.text) && codeunit(r.text, r.at) in (0x20, 0x09, 0x0a)
            r.at += 1
        end
        return r.at <= ncodeunits(r.text) ? codeunit(r.text, r.at) : 0x00
    end
    # Whether the next token is `token`, which is then read.
    function accept!(r::Reader, token::String)::Bool
        peek_byte!(r)
        startswith(SubString(r.text, min(r.at, ncodeunits(r.text) + 1)), token) || return false
        r.at += ncodeunits(token)
        return true
    end
    function failure!(r::Reader)::Tree
        r.failed = true
        r.at = ncodeunits(r.text) + 1
        return Tree(:none, :none, "", Tree[])
    end

    function comparison!(r::Reader)::Tree
        x = sum!(r)
        for (token, op) in COMPARISON_TOKENS
            accept!(r, token) && return call_tree(op, [x, sum!(r)])
        end
        return x
    end
    # Terms or factors from left to right; those that one `chained` operator joins are the arguments of one call.
    function sum!(r::Reader)::Tree
        x, open_ = product!(r), false
        while true
            if accept!(r, "+")
                y = product!(r)
                open_ ? push!(x.args, y) : (x = call_tree(:+, [x, y]))
                open_ = true
            elseif accept!(r, "-")
                x, open_ = call_tree(:-, [x, product!(r)]), false
            else
                return x
            end
        end
        return
    end
    function product!(r::Reader)::Tree
        x, open_ = rational!(r), false
        while true
            if accept!(r, "*")
                y = rational!(r)
                open_ ? push!(x.args, y) : (x = call_tree(:*, [x, y]))
                open_ = true
            elseif accept!(r, "/")
                x, open_ = call_tree(:/, [x, rational!(r)]), false
            else
                return x
            end
        end
        return
    end
    function rational!(r::Reader)::Tree
        x = signed!(r)
        while accept!(r, "//")
            x = call_tree(:(//), [x, signed!(r)])
        end
        return x
    end
    # A sign binds less tightly than a power and more tightly than a product.
    function signed!(r::Reader)::Tree
        accept!(r, "-") && return call_tree(:-, [signed!(r)])
        accept!(r, "+") && return call_tree(:+, [signed!(r)])
        x = atom!(r)
        return accept!(r, "^") ? call_tree(:^, [x, signed!(r)]) : x
    end
    function atom!(r::Reader)::Tree
        b = peek_byte!(r)
        if b == UInt8('(')
            r.at += 1
            x = comparison!(r)
            return accept!(r, ")") ? x : failure!(r)
        elseif UInt8('0') <= b <= UInt8('9')
            text = token!(r, NUMBER_TOKEN)
            return Tree(occursin(INTEGER, text) ? :integer : :decimal, :none, text, Tree[])
        end
        name = token!(r, NAME_TOKEN)
        isempty(name) && return failure!(r)
        (r.at <= ncodeunits(r.text) && codeunit(r.text, r.at) == UInt8('(')) || return name_tree(Symbol(name))
        r.at += 1
        args = Tree[]
        accept!(r, ")") && return call_tree(Symbol(name), args)
        while true
            push!(args, comparison!(r))
            accept!(r, ")") && return call_tree(Symbol(name), args)
            accept!(r, ",") || return failure!(r)
        end
        return
    end
    # The text that `token` matches at the place reached, which is then read; "" where it does not.
    function token!(r::Reader, token::Regex)::String
        m = findnext(token, r.text, r.at)
        isnothing(m) && return ""
        r.at = last(m) + 1
        return String(SubString(r.text, first(m), last(m)))
    end

    # The tree of the expression `text`, of the kind :none where it is not one of the format: names, numbers, operators,
    # comparisons, calls and parentheses, with the precedence they have in Julia.
    function read_tree(text::String)::Tree
        r = Reader(text, 1, false)
        x = comparison!(r)
        peek_byte!(r)
        return r.failed || r.at <= ncodeunits(text) ? Tree(:none, :none, "", Tree[]) : x
    end

    # The names `<stem>_a` and `<stem>_b` of the name `<stem>_s`.
    function both_channels(name::Symbol)::Vector{Symbol}
        stem = chop(String(name); tail = 2)
        return [symbol(stem, :_a), symbol(stem, :_b)]
    end

    # The one-channel inputs, with names ending in `_s`, which `[spin]` sees.
    function channel_inputs(frame::Symbol, dimension::Int)::Vector{Symbol}
        out = Symbol[]
        frame === :general || return out
        for stem in CHANNEL_STEMS
            dimension == 1 && stem in CHANNEL_NOT_1D && continue
            push!(out, symbol(stem, :_s))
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

    # Whether `x` is an integer literal, with a sign or without, and whether it is an infinite end of an interval.
    _integer_literal(x::Tree)::Bool = x.kind === :integer || (is_call(x, :-, 1) && x.args[1].kind === :integer)
    _is_inf(x::Tree)::Bool = x.kind === :name && x.name === :inf
    _infinite(x::Tree)::Bool = _is_inf(x) || (is_call(x, :-, 1) && _is_inf(x.args[1]))

    # Checks the arguments of the call `x` from the `from`-th on, each as an expression of its own.
    function walk_arguments!(errs::Vector{String}, refs::Vector{Symbol}, x::Tree, where_::String, scope::Scope, from::Int)::Nothing
        for i in from:length(x.args)
            walk!(errs, refs, x.args[i], where_, scope, false)
        end
        return nothing
    end

    _is_array(a::Tree, scope::Scope)::Bool = a.kind === :name && haskey(scope.arrays, a.name)
    # Checks that `a` names an array with rows (`matrix`) or a one-dimensional one.
    function check_array!(errs::Vector{String}, a::Tree, where_::String, scope::Scope, f::Symbol, matrix::Bool)::Nothing
        if !_is_array(a, scope)
            push!(errs, concat(where_, ": `", f, "` takes the name of an array of [params.arrays]"))
        elseif (scope.arrays[a.name][1] > 0) != matrix
            shape = matrix ? "an array of rows" : "a one-dimensional array"
            push!(errs, concat(where_, ": `", f, "` takes ", shape))
        end
        return nothing
    end

    # sum(expr, A, B, ...): inside `expr` the listed arrays are values.
    function walk_sum!(errs::Vector{String}, refs::Vector{Symbol}, x::Tree, where_::String, scope::Scope)::Nothing
        if length(x.args) < 2
            push!(errs, concat(where_, ": `sum` takes an expression and at least one array"))
            return nothing
        end
        values = copy(scope.values)
        arrays = copy(scope.arrays)
        len = -1
        for i in 2:length(x.args)
            a = x.args[i]
            check_array!(errs, a, where_, scope, :sum, false)
            if _is_array(a, scope)
                n = scope.arrays[a.name][2]
                len == -1 || n == len || push!(errs, concat(where_, ": the arrays of `sum` differ in length"))
                len = n
                push!(values, a.name)
                delete!(arrays, a.name)
            end
        end
        inner = Symbol[]
        walk!(errs, inner, x.args[1], where_, Scope(values, arrays, scope.callable), false)
        for r in inner
            haskey(scope.arrays, r) || push!(refs, r)
        end
        return nothing
    end

    # root(v, lo, hi, expr) and integral(v, lo, hi, expr): `v` is a value inside `expr` only. A `root` may go on with
    # a start value and the numbers of Newton steps from it in Float64 and in Float32.
    function walk_bound!(errs::Vector{String}, refs::Vector{Symbol}, x::Tree, where_::String, scope::Scope, f::Symbol)::Nothing
        started = f === :root && length(x.args) == 7
        if started
            walk!(errs, refs, x.args[5], where_, scope, false)
            for i in 6:7
                x.args[i].kind === :integer || push!(errs, concat(where_, ": the step counts of `root` are integer literals"))
            end
        elseif length(x.args) != 4
            push!(errs, concat(where_, ": `", f, "` takes an unknown, two bounds and an expression"))
            return nothing
        end
        if x.args[1].kind !== :name
            push!(errs, concat(where_, ": the first argument of `", f, "` is a new name"))
            return nothing
        end
        v = x.args[1].name
        if v in RESERVED || v in scope.values || haskey(scope.arrays, v) || v in scope.callable
            push!(errs, concat(where_, ": the unknown `", v, "` of `", f, "` is already a name"))
        end
        for i in 2:3
            _infinite(x.args[i]) || walk!(errs, refs, x.args[i], where_, scope, false)
        end
        values = copy(scope.values)
        push!(values, v)
        inner = Symbol[]
        walk!(errs, inner, x.args[4], where_, Scope(values, scope.arrays, scope.callable), false)
        v in inner || push!(errs, concat(where_, ": the expression of `", f, "` does not contain `", v, "`"))
        for r in inner
            r === v || push!(refs, r)
        end
        return nothing
    end

    # Records every problem of the expression tree `x` (at position `where_`) in `errs` and every value
    # name and called component it uses in `refs`. `condition` is true where a comparison is the condition
    # of an `ifelse`.
    function walk!(errs::Vector{String}, refs::Vector{Symbol}, x::Tree, where_::String, scope::Scope, condition::Bool)::Nothing
        if x.kind === :integer
            return nothing
        elseif x.kind === :decimal
            push!(errs, concat(where_, ": the decimal literal is not allowed (write a number as a decimal string in [constants] or [params])"))
            return nothing
        elseif x.kind === :name
            if x.name === :pi
                return nothing
            elseif haskey(scope.arrays, x.name)
                push!(errs, concat(where_, ": the array `", x.name, "` is allowed only as an argument of an array function"))
            elseif x.name in scope.values
                push!(refs, x.name)
            else
                push!(errs, concat(where_, ": undefined name `", x.name, "`"))
            end
            return nothing
        end
        f = x.name
        n = length(x.args)
        if f === :(//)
            (n == 2 && _integer_literal(x.args[1]) && _integer_literal(x.args[2])) || push!(errs, concat(where_, ": `//` takes two integer literals"))
        elseif f in OPERATORS
            # The reader joins a chain of `+` or of `*` into one call.
            ok = n == 2 || (n > 2 && (f === :+ || f === :*)) || (n == 1 && (f === :+ || f === :-))
            ok || push!(errs, concat(where_, ": wrong number of arguments to `", f, "`"))
            walk_arguments!(errs, refs, x, where_, scope, 1)
        elseif f in CALLS_1
            n == 1 || push!(errs, concat(where_, ": `", f, "` takes one argument"))
            walk_arguments!(errs, refs, x, where_, scope, 1)
        elseif f === :min || f === :max
            n == 2 || push!(errs, concat(where_, ": `", f, "` takes two arguments"))
            walk_arguments!(errs, refs, x, where_, scope, 1)
        elseif f === :ifelse
            if n == 3
                walk!(errs, refs, x.args[1], where_, scope, true)
                walk_arguments!(errs, refs, x, where_, scope, 2)
            else
                push!(errs, concat(where_, ": `ifelse` takes three arguments"))
            end
        elseif f === :poly
            if n == 2 && _is_array(x.args[2], scope)
                walk!(errs, refs, x.args[1], where_, scope, false)
                check_array!(errs, x.args[2], where_, scope, f, false)
            else
                n >= 2 || push!(errs, concat(where_, ": `poly` takes a variable and at least one coefficient"))
                walk_arguments!(errs, refs, x, where_, scope, 1)
            end
        elseif f === :legendre
            if n == 2
                walk!(errs, refs, x.args[1], where_, scope, false)
                check_array!(errs, x.args[2], where_, scope, f, false)
            else
                push!(errs, concat(where_, ": `", f, "` takes a variable and an array"))
            end
        elseif f === :poly2 || f === :legendre2
            if n == 3
                walk!(errs, refs, x.args[1], where_, scope, false)
                walk!(errs, refs, x.args[2], where_, scope, false)
                check_array!(errs, x.args[3], where_, scope, f, true)
            else
                push!(errs, concat(where_, ": `", f, "` takes two variables and an array"))
            end
        elseif f === :sum
            walk_sum!(errs, refs, x, where_, scope)
        elseif f === :root || f === :integral
            walk_bound!(errs, refs, x, where_, scope, f)
        elseif f in COMPARISONS
            condition || push!(errs, concat(where_, ": a comparison is allowed only as the condition of `ifelse`"))
            n == 2 || push!(errs, concat(where_, ": wrong number of arguments to `", f, "`"))
            walk_arguments!(errs, refs, x, where_, scope, 1)
        elseif f in scope.callable
            1 <= n <= 3 || push!(errs, concat(where_, ": the component `", f, "` takes one to three arguments"))
            push!(refs, f)
            walk_arguments!(errs, refs, x, where_, scope, 1)
        else
            push!(errs, concat(where_, ": call `", f, "` is not allowed"))
        end
        return nothing
    end

    # Checks an integer, a decimal literal (where `decimal_ok`) or an expression string that uses only
    # the names of `scope`. Returns the names the expression uses.
    function check_value!(errs::Vector{String}, value::String, where_::String, scope::Scope, decimal_ok::Bool)::Vector{Symbol}
        refs = Symbol[]
        if occursin(DECIMAL, value)
            decimal_ok || occursin(INTEGER, value) || push!(errs, concat(where_, ": a decimal literal is not allowed here"))
            return refs
        end
        ex = read_tree(value)
        if ex.kind === :none
            push!(errs, concat(where_, ": `", value, "` does not parse"))
            return refs
        end
        walk!(errs, refs, ex, where_, scope, false)
        return refs
    end

    # Whether the text of a basic string literal has an escape this format does not use, and its value.
    has_other_escape(s::String)::Bool = occursin(r"\\[^\"\\]", s)
    unescape(s::String)::String = replace(s, "\\\"" => "\"", "\\\\" => "\\")

    # The strings of the text between the brackets of an array; false where it holds anything else.
    function parse_strings(inner::String)::Tuple{Bool, Vector{String}}
        out = String[]
        for lit in eachmatch(STRING_LITERAL, inner)
            s = String(lit.captures[1]::SubString{String})
            has_other_escape(s) && return (false, out)
            push!(out, unescape(s))
        end
        return (occursin(LIST, replace(inner, STRING_LITERAL => "s")), out)
    end

    # The item written as `text`, of the kind :none where it is not a string, an integer, an array of strings
    # or an array of arrays of strings.
    function parse_item(text::String)::Item
        none = Item(:none, "", 0, String[])
        m = match(r"^\"((?:[^\"\\]|\\.)*)\"$", text)
        if !isnothing(m)
            s = String(m[1]::SubString{String})
            return has_other_escape(s) ? none : Item(:string, unescape(s), 0, String[])
        end
        n = tryparse(Int, text)
        isnothing(n) || return Item(:integer, "", n, String[])
        (startswith(text, '[') && endswith(text, ']') && length(text) >= 2) || return none
        inner = String(strip(chop(text; head = 1, tail = 1)))
        if startswith(inner, '[')
            rows = Vector{String}[]
            for r in eachmatch(ROW, inner)
                ok, row = parse_strings(String(chop(r.match; head = 1, tail = 1)))
                ok || return none
                push!(rows, row)
            end
            return occursin(LIST, replace(inner, ROW => "s")) ? Item(:rows, "", 0, String[], rows) : none
        end
        ok, list = parse_strings(inner)
        return ok ? Item(:strings, "", 0, list) : none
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
                    push!(errs, concat("line ", start, ": unsupported table header"))
                    current = "<unreadable>"
                else
                    current = String(h[1]::SubString{String})
                    haskey(doc, current) && push!(errs, concat("line ", start, ": the table [", current, "] is given twice"))
                end
                get!(doc, current, Table())
                continue
            end
            while occursin(ASSIGNMENT, line) && open_brackets(line) > 0 && no <= lastindex(lines)
                line = concat(line, ' ', strip(lines[no]))
                no += 1
            end
            m = match(ASSIGNMENT, line)
            if isnothing(m)
                push!(errs, concat("line ", start, ": not a `key = value` line of the format"))
                continue
            end
            key = String(m[1]::SubString{String})
            haskey(doc[current], key) && push!(errs, concat("line ", start, ": `", key, "` is given twice"))
            item = parse_item(String(strip(m[2]::SubString{String})))
            if item.kind === :none
                push!(errs, concat("line ", start, ": the value of `", key, "` is not a string, an integer or an array of strings"))
                continue
            end
            doc[current][key] = item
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
                push!(errs, concat("[", table, "].", k, ": must be a string"))
            end
        end
        return out
    end

    # The string at key `k` of `t`, "" where absent or not a string.
    function string_at!(errs::Vector{String}, t::Table, k::String)::String
        v = get(t, k, nothing)
        isnothing(v) && return ""
        v.kind === :string && return v.text
        push!(errs, concat(k, " must be a string"))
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
        push!(errs, concat(k, " must be an array of strings"))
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
                length(row) == columns || push!(errs, concat(where_, ": the rows differ in length"))
                for v in row
                    check_value!(errs, v, where_, none, true)
                end
            end
            return (length(item.rows), columns)
        end
        push!(errs, concat(where_, ": must be a non-empty array of strings or of rows of strings"))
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
                push!(errs, concat("`", s, "` depends on itself"))
                break
            end
        end
        return nothing
    end

    # The keys `doi` and `checked` of `[source]` (`required`) or of a variant.
    function check_source!(errs::Vector{String}, t::Table, where_::String, required::Bool)::Nothing
        required || haskey(t, "doi") || haskey(t, "checked") || return nothing
        (haskey(t, "doi") && haskey(t, "checked")) || push!(errs, concat(where_, ": needs both `doi` and `checked`"))
        doi = strings_at!(errs, t, "doi")
        checked = string_at!(errs, t, "checked")
        checked == "paper" || checked == "libxc" || push!(errs, concat(where_, ": `checked` must be `paper` or `libxc`"))
        checked == "paper" && isempty(doi) && push!(errs, concat(where_, ": a file checked against the paper needs its DOI"))
        for d in doi
            (startswith(d, "10.") && occursin('/', d)) || push!(errs, concat(where_, ": `", d, "` is not a DOI"))
        end
        return nothing
    end

    function check_variant!(errs::Vector{String}, vn::String, vt::Table, params::Dict{String, String}, arrays::Dict{Symbol, Tuple{Int, Int}})::Nothing
        none = Scope(Set{Symbol}())
        for k in sort!(collect(keys(vt)))
            v = vt[k]
            if k == "libxc"
                v.kind === :string || push!(errs, concat("[variant.", vn, "].libxc must be a string"))
            elseif k == "id"
                v.kind === :integer || push!(errs, concat("[variant.", vn, "].id must be an integer"))
            elseif k == "doi" || k == "checked"
                continue
            elseif haskey(params, k)
                if v.kind === :string
                    check_value!(errs, v.text, concat("[variant.", vn, "].", k), none, true)
                else
                    push!(errs, concat("[variant.", vn, "].", k, " must be a string"))
                end
            elseif haskey(arrays, Symbol(k))
                shape = check_entries!(errs, v, concat("[variant.", vn, "].", k))
                isnothing(shape) || shape == arrays[Symbol(k)] || push!(errs, concat("[variant.", vn, "].", k, ": the shape differs from that in [params.arrays]"))
            else
                push!(errs, concat("[variant.", vn, "]: `", k, "` is neither libxc, id nor a parameter"))
            end
        end
        (haskey(vt, "libxc") && haskey(vt, "id")) || push!(errs, concat("[variant.", vn, "]: needs libxc and id"))
        check_source!(errs, vt, concat("[variant.", vn, "]"), false)
        return nothing
    end

    # Checks that each of `names` is a name not yet in `seen`, and adds it there.
    function check_names!(errs::Vector{String}, seen::Set{Symbol}, table::String, names::Vector{String})::Nothing
        for k in names
            occursin(IDENTIFIER, k) || (push!(errs, concat("[", table, "]: `", k, "` is not a name")); continue)
            s = Symbol(k)
            s in RESERVED && push!(errs, concat("[", table, "]: `", k, "` is a reserved name"))
            s in seen && push!(errs, concat("[", table, "]: `", k, "` is defined twice or is an input or used name"))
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
            known || push!(errs, concat("unknown table `", name, "`"))
        end
        return nothing
    end

    # One key `k` of [exact_exchange] or [nonlocal]: `known` says whether it is a number of the table; its
    # value uses the names of `scope`.
    function check_term_key!(errs::Vector{String}, k::String, v::String, table::String, known::Bool, kind_ok::Bool, scope::Scope)::Nothing
        if k == "kind"
            kind_ok || push!(errs, concat("[", table, "].kind: `", v, "` is not a kind of the format"))
        elseif known
            check_value!(errs, v, concat("[", table, "].", k), scope, true)
        else
            push!(errs, concat("[", table, "]: unknown key `", k, "`"))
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
                (haskey(t, "alpha") || haskey(t, "beta")) || push!(errs, concat("[", name, "]: needs alpha or beta"))
                haskey(t, "beta") && !(haskey(t, "kind") && haskey(t, "omega")) && push!(errs, concat("[", name, "]: beta needs kind and omega"))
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
                push!(errs, concat("[", name, "]: an alias does not end in _s, _a or _b"))
        end
        return out
    end

    # The keys of [component.<alias>]. Returns the names on which the replaced inputs depend.
    function check_component!(errs::Vector{String}, t::Table, table::String, frame::Symbol, numbers::Scope, total::Scope)::Vector{Symbol}
        refs = Symbol[]
        haskey(t, "of") || push!(errs, concat("[", table, "]: needs `of`"))
        for (k, v) in strings_of!(errs, t, table)
            if k == "of"
                occursin(LOWER_NAME, v) || push!(errs, concat("[", table, "].of: `", v, "` is not a name"))
            elseif Symbol(k) in RAW_INPUTS
                frame === :general || push!(errs, concat("[", table, "].", k, ": only the frame `general` replaces inputs"))
                append!(refs, check_value!(errs, v, concat("[", table, "].", k), total, false))
            else
                check_value!(errs, v, concat("[", table, "].", k), numbers, true)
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
            k in components || push!(errs, concat("[result.weights]: `", k, "` is neither in `use` nor an alias"))
            check_value!(errs, v, concat("[result.weights].", k), numbers, true)
        end
        for c in components
            haskey(weights, c) || push!(errs, concat("[result.weights]: no weight for `", c, "`"))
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
            known || push!(errs, concat("[result]: unknown key `", k, "` for frame `", frame, "`"))
            check_value!(errs, result[k], concat("[result].", k), spin ? channel : total, false)
        end
        if frame === :general
            isempty(result) && push!(errs, "[result]: frame `general` needs an energy or a potential")
            for k in (SPIN_POTENTIAL_KEY, TOTAL_POTENTIAL_KEY)
                haskey(result, k) && length(result) > 1 && push!(errs, concat("[result]: `", k, "` stands alone"))
            end
        else
            haskey(result, single) || push!(errs, concat("[result]: missing key `", single, "` required by frame `", frame, "`"))
        end
        return nothing
    end

    function check_top!(errs::Vector{String}, top::Table, file::String)::Nothing
        for k in sort!(collect(keys(top)))
            k in TOP_KEYS || push!(errs, concat("unknown key `", k, "`"))
        end
        for k in REQUIRED_KEYS
            haskey(top, k) || push!(errs, concat("missing key `", k, "`"))
        end
        integer_at(top, "format") == 1 || push!(errs, "format must be 1")
        name = string_at!(errs, top, "name")
        occursin(LOWER_NAME, name) || push!(errs, "name must match [a-z][a-z0-9_]*")
        concat(name, ".toml") == last_part(file) || push!(errs, concat("name `", name, "` is not the file name"))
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
        low <= d <= high || push!(errs, concat("frame `", frame, "` does not exist in dimension ", d))
        return d
    end

    names_of(t::Dict{String, String})::Set{Symbol} = Set{Symbol}(Symbol[Symbol(k) for k in keys(t)])

    # The expression tables, components, results and variants of a file with a known frame. A name
    # `<stem>_s` of [spin] and the channel value `c_s` of a component `c` are `_a` and `_b` outside [spin].
    function check_formula!(errs::Vector{String}, doc::Doc, frame::Symbol, dimension::Int, use::Vector{String}, external::Vector{String})::Nothing
        constants = strings_of!(errs, get(doc, "constants", Table()), "constants")
        params = strings_of!(errs, get(doc, "params", Table()), "params")
        spin = strings_of!(errs, get(doc, "spin", Table()), "spin")
        define = strings_of!(errs, get(doc, "define", Table()), "define")
        thresholds = strings_of!(errs, get(doc, "thresholds", Table()), "thresholds")
        array_items = get(doc, "params.arrays", Table())
        components = appended(use, component_aliases!(errs, doc))

        channel_names = Set{Symbol}(channel_inputs(frame, dimension))
        total_names = Set{Symbol}(total_inputs(frame, dimension))
        seen = union(channel_names, total_names)
        union!(seen, RAW_INPUTS)
        check_names!(errs, seen, "component", components)
        check_names!(errs, seen, "constants", sort!(collect(keys(constants))))
        check_names!(errs, seen, "params", sort!(collect(keys(params))))
        check_names!(errs, seen, "params.arrays", sort!(collect(keys(array_items))))
        check_names!(errs, seen, "spin", sort!(collect(keys(spin))))

        deps = Dict{Symbol, Vector{Symbol}}()
        constant_scope = Scope(names_of(constants))
        for (k, v) in constants
            deps[Symbol(k)] = check_value!(errs, v, concat("[constants].", k), constant_scope, true)
        end
        none = Scope(Set{Symbol}())
        for (k, v) in params
            check_value!(errs, v, concat("[params].", k), none, true)
        end
        for (k, v) in thresholds
            occursin(DECIMAL, v) || push!(errs, concat("[thresholds].", k, ": must be a decimal string"))
        end
        for k in external
            haskey(params, k) || push!(errs, concat("external: `", k, "` is not in [params]"))
        end
        arrays = Dict{Symbol, Tuple{Int, Int}}()
        for (k, item) in array_items
            shape = check_entries!(errs, item, concat("[params.arrays].", k))
            arrays[Symbol(k)] = isnothing(shape) ? (0, 0) : shape
        end

        number_names = union(constant_scope.values, names_of(params))
        callable = Set{Symbol}(Symbol[Symbol(c) for c in components])
        union!(channel_names, number_names)
        union!(total_names, number_names)
        union!(total_names, callable)
        outside = Dict{Symbol, Symbol}()
        for k in sort!(collect(keys(spin)))
            if endswith(k, "_s")
                outside[Symbol(k)] = Symbol(k)
            else
                push!(errs, concat("[spin]: `", k, "` does not end in _s"))
            end
        end
        if frame === :general
            for c in components
                haskey(outside, symbol(c, :_s)) && push!(errs, concat("[spin]: `", c, "_s` is the channel value of the component `", c, "`"))
                outside[symbol(c, :_s)] = Symbol(c)
            end
        end
        for (own, origin) in outside
            push!(channel_names, own)
            own === origin || (deps[own] = [origin])
            for s in both_channels(own)
                s in seen && push!(errs, concat("[spin]: the name `", s, "` made from `", own, "` is taken"))
                push!(seen, s)
                push!(total_names, s)
                deps[s] = [origin]
            end
        end
        check_names!(errs, seen, "define", sort!(collect(keys(define))))
        check_names!(errs, seen, "thresholds", sort!(collect(keys(thresholds))))
        union!(total_names, names_of(define))

        numbers = Scope(number_names)
        channel = Scope(channel_names, arrays, callable)
        total = Scope(total_names, arrays, callable)
        for (k, v) in spin
            deps[Symbol(k)] = check_value!(errs, v, concat("[spin].", k), channel, false)
        end
        for (k, v) in define
            deps[Symbol(k)] = check_value!(errs, v, concat("[define].", k), total, false)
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
            push!(errs, concat("frame must be one of ", joined(collect(Symbol, FRAMES), ", ")))
            return nothing
        end
        dimension = dimension!(errs, top, frame)
        check_tables!(errs, doc, frame)
        haskey(doc, "source") || push!(errs, "missing table [source]")
        source = get(doc, "source", Table())
        for k in sort!(collect(keys(source)))
            k == "doi" || k == "checked" || push!(errs, concat("[source]: unknown key `", k, "`"))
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
        check_doc!(errs, read_doc!(errs, text), path)
        return errs
    end

    function main(args::Vector{String})::Int
        bad = 0
        for f in args
            errs = check_math(f)
            for e in errs
                print_line(concat(f, ": ", e))
            end
            bad += !isempty(errs)
        end
        return iszero(bad) ? 0 : 1
    end

    @strict_policy (:typestable, :noboxing)

end

abspath(PROGRAM_FILE) == @__FILE__() && exit(CheckMath.main(copy(ARGS)))
