# The part of `ConvertMath` that writes Julia text from the graph: expressions, functions, one file per math
# file, and the driver over all files. Names that begin with an underscore are the converter's own; a math file
# cannot define one.

# --- expressions ------------------------------------------------------------------------------------------------

# An expression and how tightly it binds: 4 a name, number or call, 3 a power, 2 a product or quotient, 1 a sum or
# a negation.
struct Text
    s::String
    prec::Int
end
parens(t::Text, least::Int)::String = t.prec >= least ? t.s : concat('(', t.s, ')')

# One function while it is written: `names` holds the nodes that a local variable holds, `used` the names
# referred to since it was last emptied. `low` is true while the values derived from the parameters are written,
# false where such a value is read from the functional. `variables` and `outputs` say which nodes are evaluated as
# functions of one variable (see "functions of one variable"); `series` is the name of that variable inside such a
# function, :none outside.
struct Emitter
    st::State
    c::Context
    names::Dict{Int, Symbol}
    used::Vector{Symbol}
    low::Bool
    count::Base.RefValue{Int}
    variables::Dict{Int, Int}
    outputs::Dict{Int, Vector{Int}}
    series::Symbol
end
Emitter(st::State, c::Context, low::Bool) =
    Emitter(st, c, Dict{Int, Symbol}(), Symbol[], low, Ref(0), Dict{Int, Int}(), Dict{Int, Vector{Int}}(), :none)
# One for the body of a function inside the function that `e` writes, in which `names` are known.
inner_emitter(e::Emitter, names::Dict{Int, Symbol}, series::Symbol) =
    Emitter(e.st, e.c, names, Symbol[], e.low, e.count, Dict{Int, Int}(), Dict{Int, Vector{Int}}(), series)

struct Statement
    name::Symbol
    text::String
    uses::Vector{Symbol}
end

function use!(e::Emitter, name::Symbol)::Text
    name in e.used || push!(e.used, name)
    return Text(String(name), 4)
end

# The name under which the constants table holds the number i.
function constant_name!(st::State, i::Int)::Symbol
    i in st.used_constants || push!(st.used_constants, i)
    haskey(st.constant_names, i) && return st.constant_names[i]
    n = st.g.nodes[i]
    name = n.q > 0 ? symbol("_r", n.p < 0 ? "m" : "", abs(n.p), '_', n.q) : symbol("_c", count(j -> iszero(st.g.nodes[j].q), st.used_constants))
    st.constant_names[i] = name
    return name
end

# The name of the value i of parameters alone in the functional's `params`.
function derived_name!(st::State, i::Int)::Symbol
    i in st.derived || push!(st.derived, i)
    haskey(st.low_names, i) && return st.low_names[i]
    name = symbol("_q", length(st.derived))
    st.low_names[i] = name
    return name
end

function number_text(e::Emitter, i::Int)::Text
    n = e.st.g.nodes[i]
    isone(n.q) && return Text(concat(n.p), n.p < 0 ? 1 : 4)
    return use!(e, constant_name!(e.st, i))
end

# The text that refers to the node i.
function ref(e::Emitter, i::Int)::Text
    haskey(e.names, i) && return use!(e, e.names[i])
    g = e.st.g
    n = g.nodes[i]
    n.op === :const && return number_text(e, i)
    if n.op === :param
        n.name === :_inf && return (use!(e, :_R); Text("typemax(_R)", 4))
        n.name === :_minus_inf && return (use!(e, :_R); Text("-typemax(_R)", 1))
        return use!(e, n.name)
    end
    n.op === :array && return use!(e, n.name)
    is_low(g, i) && !e.low && return use!(e, derived_name!(e.st, i))
    if n.op === :leaf
        n.name === :nothing && return Text("nothing", 4)
        return use!(e, n.name)
    end
    n.op === :bound && return use!(e, n.name)
    return node_text(e, i)
end
# As an argument of a function that takes numbers of one type: an integer is converted.
function argument(e::Emitter, i::Int)::String
    t = ref(e, i)
    is_number(e.st.g, i) && isone(e.st.g.nodes[i].q) || return t.s
    use!(e, :_R)
    return concat("convert(_R, ", t.s, ")")
end

# Whether the coefficient c of parameters alone has a negative number as a factor.
function is_negative(g::Graph, c::Int)::Bool
    n = g.nodes[c]
    is_number(g, c) && return g.values[c] < 0
    return n.op === :mul && is_number(g, n.args[1]) && g.values[n.args[1]] < 0
end

# The term i of a sum: whether it is subtracted, and its text without that sign.
function signed_term(e::Emitter, i::Int)::Tuple{Bool, Text}
    g = e.st.g
    n = g.nodes[i]
    haskey(e.names, i) && return (false, ref(e, i))
    minus = number!(g, -1, 1)
    if n.op === :scaled && is_negative(g, n.args[1])
        return (true, ref(e, scaled!(g, low_multiply!(g, minus, n.args[1]), n.args[2])))
    elseif is_low(g, i) && is_negative(g, i)
        return (true, ref(e, low_multiply!(g, minus, i)))
    end
    return (false, ref(e, i))
end

function sum_text(e::Emitter, args::Vector{Int})::Text
    io = IOBuffer()
    for (k, i) in pairs(args)
        minus, t = signed_term(e, i)
        if isone(k)
            write(io, concat(minus ? "-" : "", minus ? parens(t, 2) : t.s))
        else
            write(io, concat(minus ? " - " : " + ", parens(t, 2)))
        end
    end
    return Text(String(take!(io)), 1)
end

product_text(a::Text, b::Text)::Text = Text(concat(parens(a, 3), " * ", parens(b, 3)), 2)
# a over the node j: by `fast_div` where the node holds a series.
quotient_text(e::Emitter, a::Text, j::Int)::Text = e.low || is_low(e.st.g, j) ? Text(concat(parens(a, 2), " / ", parens(ref(e, j), 3)), 2) : call_text("fast_div", [a.s, ref(e, j).s])
# The layout of a call, a closure and a tuple is that of Runic.
function call_text(f::String, args::Vector{String})::Text
    s = joined(args, ", ")
    return Text('\n' in s ? concat(f, "(\n    ", indented(s), "\n)") : concat(f, '(', s, ')'), 4)
end
function tuple_text(items::Vector{String})::String
    s = joined(items, ", ")
    return '\n' in s ? concat("(\n    ", indented(s), ",\n)") : concat('(', s, isone(length(items)) ? ",)" : ")")
end
fields_text(items::Vector{<:Union{String, Symbol}})::String = isempty(items) ? "(;)" : concat("(; ", joined(items, ", "), ')')

function power_text(e::Emitter, i::Int)::Text
    g = e.st.g
    n = g.nodes[i]
    x = ref(e, n.args[1])
    positive = node_sign(g, n.args[1]) == 2
    p, q = n.p, n.q
    if e.low
        isone(q) && return Text(concat(parens(x, 4), '^', p < 0 ? concat("(", p, ")") : concat(p)), 3)
        p == 1 && q == 2 && return call_text("sqrt", [x.s])
        p == 1 && q == 3 && return call_text("cbrt", [x.s])
        return call_text("_math_low_power", [x.s, concat(p), concat(q)])
    elseif isone(q)
        p == -1 && return call_text("fast_inv", [x.s])
        w = abs(p) > 3 ? call_text("_math_ipow", [x.s, concat("Val(", abs(p), ")")]) : Text(concat(parens(x, 4), '^', abs(p)), 3)
        p > 0 && return w
        return positive ? call_text("_math_rpow", [x.s, concat("Val(", p, ")"), "Val(1)"]) : call_text("fast_inv", [w.s])
    elseif q == 2 && p == 1
        return call_text("fast_sqrt", [x.s])
    elseif q == 3 && p == 1
        return call_text(positive ? "fast_cbrt" : "_math_cbrt", [x.s])
    elseif q == 3 && p == -1 && positive
        return call_text("fast_invcbrt", [x.s])
    end
    return call_text(positive || p < 0 ? "_math_rpow" : "_math_rpow0", [x.s, concat("Val(", p, ")"), concat("Val(", q, ")")])
end

# The Julia function for the function `f` of the format at the node x.
function function_name(e::Emitter, f::Symbol, x::Int)::String
    f === :number && return "_math_number"
    f in (:expint_e2x, :expint_e4x, :expint_e72x, :expint_regular, :expint_entire, :expint_tail, :besselk_tail, :lambertw1p, :lb94_integral, :lb94_start, :besseli0) && return concat("_math_", f)
    f in HINT_CALLS && return String(f)
    f === :asinh_ratio && return "_b88_h"
    e.low && return String(f)
    s = node_sign(e.st.g, x)
    f === :log && return s == 2 ? "fast_log" : "_math_log"
    f === :log1p && return s >= 1 ? "fast_log1p" : "_math_log1p"
    f === :tanh && return "_math_tanh"
    f === :erfcx && return s >= 1 ? "_math_erfcx" : "erfcx"
    f in (:exp, :expm1, :abs, :max, :min, :erf, :erfc, :expint_e1x, :sin) && return concat("_math_", f)
    f in (:atan, :asinh) && return concat("fast_", f)
    f in (:airyai, :airyaiprime, :airybi, :airybiprime) && return fail(e.st, concat("the function `", f, "` has no implementation"))
    return String(f)
end

function node_text(e::Emitter, i::Int)::Text
    g = e.st.g
    n = g.nodes[i]
    op = n.op
    if op === :scaled
        x = g.nodes[n.args[2]]
        is_exact(g, n.args[1], -1) && return Text(concat('-', parens(ref(e, n.args[2]), 2)), 1)
        c = ref(e, n.args[1])
        if x.op === :pow && x.p == -1 && isone(x.q) && !haskey(e.names, n.args[2])
            return quotient_text(e, c, x.args[1])
        end
        return product_text(c, ref(e, n.args[2]))
    elseif op === :add
        return sum_text(e, n.args)
    elseif op === :mul
        is_exact(g, n.args[1], -1) && return Text(concat('-', parens(ref(e, n.args[2]), 2)), 1)
        a = ref(e, n.args[1])
        return product_text(a, ref(e, n.args[2]))
    elseif op === :div
        a = ref(e, n.args[1])
        d = g.nodes[n.args[2]]
        if d.op === :channel && isempty(d.args) && !haskey(e.names, n.args[2])
            return component_text(e, d, a)
        end
        return quotient_text(e, a, n.args[2])
    elseif op === :pow
        return power_text(e, i)
    elseif op === :gpow
        x = ref(e, n.args[1])
        b = ref(e, n.args[2])
        e.low && return Text(concat(parens(x, 4), '^', parens(b, 4)), 3)
        return call_text(node_sign(g, n.args[1]) == 2 ? "_math_pow" : "_math_pow0", [x.s, b.s])
    elseif op === :ipow
        x = ref(e, n.args[1])
        return call_text("_math_ipow", [x.s, ref(e, n.args[2]).s])
    elseif op === :call
        n.name === :zeta_of && return call_text("_math_zeta", [argument(e, n.args[1]), ref(e, n.args[2]).s])
        n.p > 0 && return call_text(concat("_math_", n.name, "_from"), appended([concat("Val(", n.p, ')')], String[ref(e, a).s for a in n.args]))
        return call_text(function_name(e, n.name, n.args[1]), String[ref(e, a).s for a in n.args])
    elseif op === :select
        is_branch(e, i) && return branch_text(e, n)
        c = comparison_text(e, n)
        return call_text("_math_select", [c.s, ref(e, n.args[3]).s, ref(e, n.args[4]).s])
    elseif op === :poly || op === :poly2 || op === :legendre || op === :legendre2
        return call_text(concat("_math_", op), String[ref(e, a).s for a in n.args])
    elseif op === :horner
        x = ref(e, n.args[1])
        cs = tuple_text(String[ref(e, a).s for a in n.args[2:end]])
        return all(a -> is_low(g, a), n.args[2:end]) ? call_text("_math_poly", [x.s, cs]) : call_text("_m06_poly", [cs, x.s])
    elseif op === :sum || op === :root || op === :integral
        return bound_text(e, i)
    end
    return component_text(e, n)
end

# The value of the component node n; `over` divided by it where that text is given, for the energy of a channel.
function component_text(e::Emitter, n::Node, over::Union{Text, Nothing} = nothing)::Text
    if n.op === :channel && !isempty(n.args)
        use!(e, :_s)
        return call_text("_component_channel_of", ["_s", ref(e, n.args[1]).s])
    end
    n.name in e.st.used_components || push!(e.st.used_components, n.name)
    use!(e, :_c)
    c = concat("_c.", n.name)
    if n.op === :channel
        use!(e, :_s)
        isnothing(over) || return call_text("_component_over_channel", [over.s, c, "_s"])
        return call_text("_component_channel", [c, "_s"])
    elseif n.op === :same
        return call_text("_component_same", [c, ref(e, n.args[1]).s])
    elseif n.op === :value
        return call_text("_component_value", appended([c], String[argument(e, a) for a in n.args]))
    end
    use!(e, :_p)
    n.op === :energy && return call_text("_component_energy", [c, "_p"])
    if n.op === :opposite || n.op === :major
        return call_text(n.op === :major ? "_component_major_difference" : "_component_opposite", appended([c, "_p"], String[ref(e, a).s for a in n.args]))
    elseif isempty(n.args)
        return call_text("_component_per_particle", [c, "_p"])
    end
    p = call_text("_math_replaced", appended(["_p"], String[argument(e, a) for a in n.args]))
    return call_text("_component_per_particle", [c, p.s])
end

# --- shared values and bound variables ---------------------------------------------------------------------------

is_closed(op::Symbol)::Bool = op === :sum || op === :root || op === :integral
# The variables that the node n binds.
own_bound(g::Graph, n::Node)::Vector{Int} = setdiff(g.nodes[n.args[1]].bound, n.bound)

# The nodes that the text of the node i refers to, without values of parameters alone: for a sum, root or integral
# those that do not depend on its variables, in the order in which they are met.
function children(g::Graph, i::Int)::Vector{Int}
    n = g.nodes[i]
    is_closed(n.op) || return Int[a for a in n.args if !is_low(g, a)]
    out = Int[]
    free_nodes!(out, g, n.args[1], own_bound(g, n))
    if n.op !== :sum
        for a in (is_started(n) ? Int[n.args[5]] : Int[n.args[2], n.args[3]])
            is_low(g, a) || a in out || push!(out, a)
        end
    end
    return out
end
function free_nodes!(out::Vector{Int}, g::Graph, i::Int, ids::Vector{Int})::Nothing
    is_low(g, i) && return nothing
    if isdisjoint(g.nodes[i].bound, ids)
        i in out || push!(out, i)
    else
        for a in children(g, i)
            free_nodes!(out, g, a, ids)
        end
    end
    return nothing
end

# --- functions of one variable -----------------------------------------------------------------------------------

# A function of one variable u, however many operations it has, is evaluated on the series of u alone and composed
# into the inputs of the energy once (`_math_through`). The variable of a node is the deepest quantity through which
# every path from the node to the inputs leads: an input, a quantity formed from several inputs (x², α, t²), or ζ, whose
# leaves are the fields of one `MathZeta`.
const ZETA = -1
const ZETA_LEAVES = (:zeta, :_up, :_um, :_upf, :_umf, :_z)

# The variable of the node i: a node, ZETA, or 0 for a node without inputs. A node whose arguments have different
# variables is its own.
function variable!(e::Emitter, i::Int)::Int
    haskey(e.variables, i) && return e.variables[i]
    g = e.st.g
    n = g.nodes[i]
    v = if is_low(g, i) || (n.op === :leaf && (n.name === :_eps || n.name === :nothing))
        0
    elseif n.op === :leaf && n.name in ZETA_LEAVES
        # At ζ = 0, `_z` holds no series.
        is_restricted(e.c) ? 0 : ZETA
    elseif n.op in (:leaf, :bound, :particle, :energy, :channel, :opposite, :major)
        i
    else
        common_variable!(e, i)
    end
    e.variables[i] = v
    return v
end
function common_variable!(e::Emitter, i::Int)::Int
    v = 0
    for a in children(e.st.g, i)
        w = variable!(e, a)
        (iszero(w) || w == v) && continue
        iszero(v) || return i
        v = w
    end
    return v
end

# Whether the node i is its one argument times and plus values without inputs, or the ζ of a call: no operation on
# series is saved by taking it into a function of one variable.
function is_linear(e::Emitter, i::Int)::Bool
    n = e.st.g.nodes[i]
    n.op === :add && return isone(count(a -> !iszero(variable!(e, a)), n.args))
    return n.op === :scaled || (n.op === :call && n.name === :zeta_of)
end

# The operations of a node that cost a product of series or more; a function with a loop or many terms counts more.
function series_operations(n::Node)::Int
    n.op in (:leaf, :add, :scaled, :select) && return 0
    n.op === :call && n.name in (:abs, :max, :min, :zeta_of, :number) && return 0
    return n.op in (:value, :same, :sum, :root, :integral) || is_loop(n) ? 8 : 1
end
# The nodes below i, itself included, down to the variable v.
function nodes_above!(out::Vector{Int}, g::Graph, i::Int, v::Int)::Nothing
    (i == v || i in out || is_low(g, i)) && return nothing
    push!(out, i)
    for a in children(g, i)
        nodes_above!(out, g, a, v)
    end
    return nothing
end
function nodes_above(e::Emitter, outputs::Vector{Int}, v::Int)::Vector{Int}
    out = Int[]
    for i in outputs
        nodes_above!(out, e.st.g, i, v)
    end
    return out
end

# Fills `e.outputs`: for each variable the largest functions of it that the values `roots` need. A variable whose
# functions have no more operations than there are results to compose is left out.
function find_series!(e::Emitter, roots::Vector{Int})::Nothing
    seen = Set{Int}()
    for i in roots
        find_series!(e, seen, i)
    end
    for v in collect(keys(e.outputs))
        operations = 0
        for i in nodes_above(e, e.outputs[v], v)
            operations += series_operations(e.st.g.nodes[i])
        end
        operations > length(e.outputs[v]) || delete!(e.outputs, v)
    end
    return nothing
end
function find_series!(e::Emitter, seen::Set{Int}, i::Int)::Nothing
    g = e.st.g
    (i in seen || is_low(g, i)) && return nothing
    push!(seen, i)
    v = variable!(e, i)
    if !iszero(v) && v != i && g.nodes[i].op !== :leaf && !is_linear(e, i)
        push!(get!(e.outputs, v, Int[]), i)
        v == ZETA || find_series!(e, seen, v)
        return nothing
    end
    for a in children(g, i)
        find_series!(e, seen, a)
    end
    return nothing
end
# The variable of which the node i is written as a function, 0 where it is written as an expression.
function series_variable(e::Emitter, i::Int)::Int
    v = get(e.variables, i, 0)
    return haskey(e.outputs, v) && i in e.outputs[v] ? v : 0
end

# The statements for the functions of the variable v: one evaluation gives all of them.
function series_statements!(e::Emitter, v::Int)::Vector{Statement}
    g = e.st.g
    outputs = e.outputs[v]
    empty!(e.used)
    e.count[] += 1
    u = symbol("_u", e.count[])
    names = Dict{Int, Symbol}()
    head = Statement[]
    if v == ZETA
        for i in nodes_above(e, outputs, v)
            name = g.nodes[i].name
            (g.nodes[i].op === :leaf && name in ZETA_LEAVES) || continue
            names[i] = name === :_z ? u : symbol(u, '_', lstrip(String(name), '_'))
            name === :_z || push!(head, Statement(names[i], concat(u, '.', lstrip(String(name), '_')), [u]))
        end
        x, type = use!(e, :_z), concat("_math_type(", u, ".threshold)")
    else
        names[v] = u
        x, type = ref(e, v), concat("_math_type(", u, ')')
    end
    f = lambda_text(e, inner_emitter(e, names, v == ZETA ? :none : u), outputs, [u], head, type)
    text = call_text("_math_through", [f, x.s]).s
    uses = copy(e.used)
    isone(length(outputs)) && return [Statement(statement_name!(e, outputs[1]), text, uses)]
    e.count[] += 1
    all_ = symbol("_v", e.count[])
    out = [Statement(all_, text, uses)]
    for (k, i) in pairs(outputs)
        push!(out, Statement(statement_name!(e, i), concat(all_, '[', k, ']'), [all_]))
    end
    return out
end

# The variable that holds the node i from here on: its name in the math file, or a new one.
function statement_name!(e::Emitter, i::Int)::Symbol
    haskey(e.c.labels, i) || (e.count[] += 1)
    # Not `_t`: `_t2` is the argument t² of `_math_value` in the frame `gga_c`.
    name = haskey(e.c.labels, i) ? e.c.labels[i] : symbol("_v", e.count[])
    e.names[i] = name
    return name
end

# The functions of PureTaylor and the closed nodes whose evaluation has a loop or a branch on its data: a loop over
# points that holds one does not vectorize.
const LOOP_CALLS = (:expint_e1, :lambertw, :dilog, :besseli0, :besseli1, :besselk0, :besselk1)
# A root with a start value: a fixed number of Newton steps, no loop.
is_started(n::Node)::Bool = n.op === :root && length(n.args) == 5
is_loop(n::Node)::Bool = (n.op === :root && !is_started(n)) || n.op === :integral || (n.op === :call && n.name in LOOP_CALLS)
function has_loop(g::Graph, i::Int)::Bool
    is_loop(g.nodes[i]) && return true
    for a in g.nodes[i].args
        has_loop(g, a) && return true
    end
    return false
end

# Whether the selection i is written as a branch, which evaluates one side: inside a function of one variable, where
# both sides have the type of the variable, if a side has a loop. Elsewhere both sides are evaluated and the loop over
# points stays free of branches.
function is_branch(e::Emitter, i::Int)::Bool
    n = e.st.g.nodes[i]
    return e.series !== :none && n.op === :select && isempty(n.bound) && (has_loop(e.st.g, n.args[3]) || has_loop(e.st.g, n.args[4]))
end
# The comparison of the selection n.
function comparison_text(e::Emitter, n::Node)::Text
    sides = String[ref(e, n.args[1]).s, ref(e, n.args[2]).s]
    n.p > 0 && return call_text(concat(n.name, "_from"), appended([concat("Val(", n.p, ')')], sides))
    return call_text(String(n.name), sides)
end
function branch_text(e::Emitter, n::Node)::Text
    c = comparison_text(e, n)
    sides = String[lambda_text(e, inner_emitter(e, copy(e.names), e.series), [i], Symbol[], Statement[], concat("_math_type(", e.series, ')')) for i in n.args[3:4]]
    return call_text("_math_branch", [c.s, sides[1], sides[2], concat("zero(", use!(e, e.series).s, ')')])
end
# The nodes that the statement of the node i refers to.
children(e::Emitter, i::Int)::Vector{Int} =
    is_branch(e, i) ? Int[a for a in e.st.g.nodes[i].args[1:2] if !is_low(e.st.g, a)] : children(e.st.g, i)

# --- statements ----------------------------------------------------------------------------------------------------

# The nodes below `roots` that no variable holds yet: how often each is referred to, in an order in which every
# node follows those it refers to, those that must be held by a variable, and the variables of the functions of one
# variable met.
struct Region
    count::Dict{Int, Int}
    order::Vector{Int}
    forced::Set{Int}
    variables::Set{Int}
end
function visit!(r::Region, e::Emitter, i::Int)::Nothing
    g = e.st.g
    n = g.nodes[i]
    (haskey(e.names, i) || n.op === :leaf || n.op === :bound || (is_low(g, i) && !e.low)) && return nothing
    seen = get(r.count, i, 0)
    r.count[i] = seen + 1
    seen > 0 && return nothing
    v = series_variable(e, i)
    if !iszero(v)
        # The functions of one variable are one statement, which refers to the variable once.
        v in r.variables || v == ZETA || visit!(r, e, v)
        push!(r.variables, v)
        push!(r.order, i)
        return nothing
    end
    for a in children(e, i)
        visit!(r, e, a)
        is_closed(n.op) && push!(r.forced, a)
    end
    push!(r.order, i)
    return nothing
end

# The statements that compute what the nodes `roots` need: a variable for every node that is referred to more than
# once, has a name in the math file or would make an expression long.
function statements!(e::Emitter, roots::Vector{Int})::Vector{Statement}
    g = e.st.g
    r = Region(Dict{Int, Int}(), Int[], Set{Int}(), Set{Int}())
    for i in roots
        is_low(g, i) || visit!(r, e, i)
    end
    out = Statement[]
    sizes = Dict{Int, Int}()
    outer = copy(e.used)
    for i in r.order
        # A function of a variable of which another function came first is already written.
        haskey(e.names, i) && continue
        v = series_variable(e, i)
        if !iszero(v)
            append!(out, series_statements!(e, v))
            continue
        end
        n = g.nodes[i]
        s = 1
        for a in children(e, i)
            s += get(sizes, a, 0)
        end
        if r.count[i] > 1 || i in r.forced || is_closed(n.op) || haskey(e.c.labels, i) || s > 9
            empty!(e.used)
            t = node_text(e, i)
            push!(out, Statement(statement_name!(e, i), t.s, copy(e.used)))
        else
            sizes[i] = s
        end
    end
    empty!(e.used)
    append!(e.used, outer)
    return out
end

indented(text::String)::String = replace(text, "\n" => "\n    ")

# The values `inner` as a function of `params`, written with the emitter `f`, after the statements `head`; the names it
# takes from outside are added to those `e` uses. `type` is the text of its number type, "" where it takes that from
# outside: a type taken from outside would be a field of the closure and no constant. Its variables are declared local,
# since an outer function can hold the same entry under the same name.
function lambda_text(e::Emitter, f::Emitter, inner::Vector{Int}, params::Vector{Symbol}, head::Vector{Statement}, type::String)::String
    body = appended(head, statements!(f, inner))
    values = String[ref(f, i).s for i in inner]
    r = isone(length(values)) ? values[1] : tuple_text(values)
    local_names = Set{Symbol}(params)
    for s in body
        union!(f.used, s.uses)
        push!(local_names, s.name)
    end
    if :_R in f.used && !isempty(type)
        pushfirst!(body, Statement(:_R, type, Symbol[]))
        push!(local_names, :_R)
        f.series === :none || f.series in f.used || push!(f.used, f.series)
    end
    for u in f.used
        u in local_names || use!(e, u)
    end
    signature = concat('(', joined(params, ", "), ')')
    isempty(body) && return concat("@inline(", signature, " -> ", r, ')')
    io = IOBuffer()
    write(io, concat("function ", signature, '\n'))
    for s in body
        write(io, concat("    local ", s.name, " = ", indented(s.text), '\n'))
    end
    write(io, concat("    return ", indented(r), "\nend"))
    return concat("@inline(\n    ", indented(String(take!(io))), "\n)")
end

# The exponents of `is_fixed_exponents` as a tuple of `Val`s: a power whose exponent is known at compile time has no loop.
fixed_exponents_text(st::State, name::Symbol)::String =
    tuple_text(String[concat("Val(", Int(number_value(st, text)), ')') for text in first(array_lists(st.file, String(name)))])

function bound_text(e::Emitter, i::Int)::Text
    g = e.st.g
    n = g.nodes[i]
    if n.op === :sum
        arrays = Symbol[g.nodes[a].name for a in n.args[2:end]]
        f = lambda_text(e, inner_emitter(e, copy(e.names), :none), [n.args[1]], arrays, Statement[], "")
        return call_text("_math_sum", appended([f], String[is_fixed_exponents(e.st, a) ? fixed_exponents_text(e.st, a) : use!(e, a).s for a in arrays]))
    end
    v = g.nodes[n.args[4]].name
    n.op === :integral && return call_text("_math_integral", [lambda_text(e, inner_emitter(e, copy(e.names), :none), [n.args[1]], [v], Statement[], concat("_math_type(", v, ')')), argument(e, n.args[2]), argument(e, n.args[3])])
    # The zero is found for the numbers behind the series, so the inputs of the expression are arguments.
    free = Int[]
    free_nodes!(free, g, n.args[1], own_bound(g, n))
    names = Symbol[Symbol(ref(e, a).s) for a in free]
    f = lambda_text(e, inner_emitter(e, copy(e.names), :none), [n.args[1]], appended([v], names), Statement[], concat("_math_type(", v, ')'))
    is_started(n) && return call_text("_math_newton", appended([f, argument(e, n.args[5]), concat("Val(", n.p, ")"), concat("Val(", n.q, ")")], String[String(a) for a in names]))
    return call_text("_math_root", appended([f, argument(e, n.args[2]), argument(e, n.args[3])], String[String(a) for a in names]))
end

# --- functions ----------------------------------------------------------------------------------------------------

# Where a leaf of the function `c` is read from; "" for one that is an argument.
function leaf_source(st::State, c::Context, name::Symbol)::String
    s = String(name)
    z = is_value(c) ? "_z" : "_p.z"
    name === :_z && return is_value(c) ? "" : "_p.z"
    name === :_eps && return c.kind === :channel ? "_math_epsilon(_f.thresholds, _s.n)" : concat(z, ".threshold")
    name === :zeta && return concat(z, ".zeta")
    name in (:_up, :_um, :_upf, :_umf) && return concat(z, '.', s[2:end])
    is_value(c) && return ""
    # An export of the channel, `_same_…` among them.
    c.kind !== :channel && suffix_of(name) !== :none && stem_of(name) in st.exports && return concat(suffix_of(name), '.', stem_of(name))
    raw = Symbol(lstrip(s, '_'))
    c.kind === :channel && return concat("_s.", stem_of(raw))
    raw in (:n, :sigma, :sigma_ab, :lapl, :tau) && return concat("_p.", raw)
    stem, tail = stem_of(raw), suffix_of(raw)
    raw in CheckMath.RAW_INPUTS && return concat("_p.", String(tail)[2:end], '.', stem)
    return concat(tail, '.', stem)
end

# The number type of a function, from its first argument.
type_source(st::State, c::Context)::String =
    c.kind === :channel ? "_math_type(_s.n)" : is_point(c) ? "_math_type(_p.n)" : concat("_math_type(", first(value_arguments(st)), ')')

# The names of the arguments of the function `_math_value` of the file.
function value_arguments(st::State)::Vector{Symbol}
    frame = st.file.frame
    shown(name::Symbol) = name in st.visible ? name : symbol('_', name)
    frame === :lda_x && return [shown(:n)]
    (frame === :gga_x || frame === :gga_k) && return [shown(:s2)]
    frame === :mgga_x && return [shown(:s2), shown(:alpha)]
    frame === :gga_c && return [shown(:rs), :_z, shown(:t2)]
    return [shown(:rs), :_z]
end

constant_symbols(st::State)::Set{Symbol} = Set{Symbol}(Symbol[st.constant_names[i] for i in st.used_constants])
function parameter_symbols(st::State)::Set{Symbol}
    out = Set{Symbol}(Symbol[Symbol(k) for k in keys(st.params)])
    union!(out, Symbol[Symbol(k) for k in keys(table(st.file.doc, "params.arrays"))])
    return union!(out, Symbol[st.low_names[i] for i in st.derived])
end

destructure(names::Vector{Symbol}, source::String)::String = concat(fields_text(names), " = ", source)

# The statements that read the names `uses` at the head of a function: the number type (`type`), the constants, the
# parameters from `params` and the inputs.
function prelude(st::State, c::Context, uses::Vector{Symbol}, type::String, params::String)::Vector{String}
    out = String[]
    constants, parameters = constant_symbols(st), parameter_symbols(st)
    names = sort(uses)
    ks = Symbol[u for u in names if u in constants]
    ps = Symbol[u for u in names if u in parameters && !(u in constants)]
    :_c in names && push!(out, "_c = _f.components")
    (:_R in names || !isempty(ks)) && push!(out, concat("_R = ", type))
    isempty(ks) || push!(out, destructure(ks, concat("_math_constants(Val(:", st.file.name, "), _R)")))
    isempty(ps) || push!(out, destructure(ps, params))
    for u in names
        (u in constants || u in parameters || u in (:_c, :_R, :_p, :_s, :_f)) && continue
        s = leaf_source(st, c, u)
        isempty(s) || push!(out, concat(u, " = ", s))
    end
    return out
end

# A function longer than this is written as several, each inlined into it.
const PART_LENGTH = 24

# The text of the function `signature` that computes `body` and returns `result`, which uses the names
# `result_uses`; `base` names its parts.
function function_text(st::State, c::Context, signature::String, body::Vector{Statement}, result::String, result_uses::Vector{Symbol}, base::String)::String
    defined = Set{Symbol}(Symbol[s.name for s in body])
    uses = Symbol[]
    for s in body, u in s.uses
        u in defined || u in uses || push!(uses, u)
    end
    for u in result_uses
        u in defined || u in uses || push!(uses, u)
    end
    lines = prelude(st, c, uses, type_source(st, c), "_f.params")
    parts = IOBuffer()
    if length(body) <= PART_LENGTH
        for s in body
            push!(lines, concat(s.name, " = ", s.text))
        end
    else
        # The parts call `_R` as a type argument; it is read in the head even where only a part uses it.
        for (k, first_) in enumerate(1:PART_LENGTH:length(body))
            part = body[first_:min(first_ + PART_LENGTH - 1, length(body))]
            later = Set{Symbol}(result_uses)
            for s in body[(first_ + length(part)):end]
                union!(later, s.uses)
            end
            push!(lines, part_text!(parts, part, later, concat(base, "_part", k)))
        end
    end
    io = IOBuffer()
    write(io, take!(parts))
    write(io, concat("@inline function ", signature, '\n'))
    for l in lines
        write(io, concat("    ", indented(l), '\n'))
    end
    write(io, concat("    return ", indented(result), "\nend\n"))
    return String(take!(io))
end

# Writes the function `name` with the statements `part`, which returns those of its values that are used `later`;
# returns the statement that calls it.
function part_text!(io::IOBuffer, part::Vector{Statement}, later::Set{Symbol}, name::String)::String
    defined = Set{Symbol}(Symbol[s.name for s in part])
    args = Symbol[]
    for s in part, u in s.uses
        u in defined || u in args || u === :_R || push!(args, u)
    end
    typed = any(s -> :_R in s.uses, part)
    out = Symbol[s.name for s in part if s.name in later]
    write(io, concat("@inline function ", name, '(', joined(appended(String[String(a) for a in args], typed ? ["::Type{_R}"] : String[]), ", "), ')', typed ? " where {_R}" : "", '\n'))
    for s in part
        write(io, concat("    ", s.name, " = ", indented(s.text), '\n'))
    end
    values = isone(length(out)) ? String(out[1]) : concat('(', joined(out, ", "), ')')
    write(io, concat("    return ", values, "\nend\n"))
    return concat(values, " = ", name, '(', joined(appended(String[String(a) for a in args], typed ? ["_R"] : String[]), ", "), ')')
end

# --- a file -----------------------------------------------------------------------------------------------------------

# The lowered results of the parts of a file, 0 for one the file does not have.
struct Parts
    channel::Int
    polarized::Int
    restricted::Int
    value::Int
    value_restricted::Int
end

# The sum of result · factor over the keys of [result] given with an input as the factor (:none for 1).
function result_sum!(st::State, c::Context, keys::Vector{Tuple{String, Symbol}})::Int
    terms = Int[]
    for (key, factor) in keys
        haskey(st.result, key) || continue
        x = lower_text!(st, c, st.result[key], true)
        push!(terms, factor === :none ? x : multiply!(st.g, input!(st, c, factor), x))
    end
    return isempty(terms) ? 0 : add!(st.g, terms)
end

# The energy per volume of one channel, and of the total part.
function channel_energy!(st::State)::Int
    frame = st.file.frame
    if frame === :lda_x
        # E(2n_s)/2 where a hint gives the energy per volume E(n) of the unpolarized gas.
        whole = result_sum!(st, st.channel, [("energy_per_volume", :none)])
        return whole > 0 ? multiply!(st.g, number!(st.g, 1, 2), whole) : result_sum!(st, st.channel, [("energy_per_particle", :n_s)])
    end
    (frame === :gga_x || frame === :mgga_x) && return result_sum!(st, st.channel, [("enhancement", :ex_s)])
    frame === :gga_k && return result_sum!(st, st.channel, [("enhancement", :tau_tf_s)])
    frame === :general || return 0
    return result_sum!(st, st.channel, [("spin_energy", :none), ("spin_enhancement_x", :ex_s), ("spin_enhancement_k", :tau_tf_s)])
end
function total_energy!(st::State, c::Context)::Int
    frame = st.file.frame
    if frame === :mix
        weights = texts(st.file.doc, "result.weights")
        terms = Int[]
        for k in st.file.components
            w = lower_text!(st, c, weights[String(k.alias)], true)
            # Energies per volume: division by n and multiplication with it leave a rounding error of the size of the largest
            # component in the derivatives of the sum, also in those another component alone has.
            push!(terms, multiply!(st.g, w, component_energy!(st, c, k.alias)))
        end
        return add!(st.g, terms)
    end
    (frame === :lda_c || frame === :gga_c || frame === :general) || return 0
    return result_sum!(st, c, [("energy_per_particle", :n), ("energy_per_volume", :none)])
end

# Whether the result of a mix is a sum of its components (`MathMix`): all are LDAs and GGAs or all meta-GGAs, none
# takes the Laplacian, and the nonlocal term, if any, is one PureXC has.
function is_sum(st::State)::Bool
    st.file.frame === :mix || return false
    needs = Int[component_info(st, k).needs for k in st.file.components]
    any(n -> has_input(n, LAPL), needs) && return false
    get(texts(st.file.doc, "nonlocal"), "kind", "vv10") == "vv10" || return false
    return all(n -> has_input(n, TAU), needs) || !any(n -> has_input(n, TAU), needs)
end

struct_name(needs::Int)::String = has_input(needs, LAPL) ? "MathLaplacian" : has_input(needs, TAU) ? "MathMGGA" : has_input(needs, SIGMA) ? "MathGGA" : "MathLDA"
inputs_name(needs::Int)::String = has_input(needs, LAPL) ? (has_input(needs, TAU) ? "laplacian_tau" : "laplacian") : has_input(needs, TAU) ? "mgga" : has_input(needs, SIGMA) ? "gga" : "lda"

# `:exchange`, `:correlation`, `:exchange_correlation` or `:kinetic`, from the public name.
function kind_name(st::State)::String
    libxc = top_text(st.file.doc, "libxc")
    occursin(r"(?:lda|gga)_x(_|$)", libxc) && return "exchange"
    occursin(r"(?:lda|gga)_c(_|$)", libxc) && return "correlation"
    return occursin(r"(?:lda|gga)_k(_|$)", libxc) ? "kinetic" : "exchange_correlation"
end

# The text of the function `signature` whose value is the node `root`; a value without inputs is made one of the
# type of the density `n`.
function value_function(st::State, c::Context, signature::String, root::Int, n::String)::String
    e = Emitter(st, c, false)
    find_series!(e, [root])
    body = statements!(e, [root])
    r = ref(e, root)
    low = is_low(st.g, root)
    return function_text(st, c, signature, body, low ? concat("zero(", n, ") + ", parens(r, 2)) : r.s, copy(e.used), concat('_', st.file.name, '_', c.kind))
end

function channel_function(st::State, energy::Int, type::String)::String
    c = st.channel
    exported = Int[name!(st, c, symbol(s, :_s)) for s in st.exports]
    :energy in st.exports && return fail(st, "an entry of [spin] is named `energy_s`")
    roots = energy > 0 ? appended([energy], exported) : exported
    e = Emitter(st, c, false)
    find_series!(e, roots)
    body = statements!(e, roots)
    fields = String[concat("energy = ", energy > 0 ? ref(e, energy).s : "nothing")]
    for (s, i) in zip(st.exports, exported)
        push!(fields, concat(s, " = ", ref(e, i).s))
    end
    return function_text(st, c, concat("_math_channel(_f::", type, "{:", st.file.name, "}, _s::MathChannel)"), body, fields_text(fields), copy(e.used), concat('_', st.file.name, "_channel"))
end

# The exact-exchange terms of the file as a tuple of `AttenuatedExchange`.
function exchange_text(st::State, e::Emitter)::String
    c = Context(:numbers)
    out = String[]
    for name in sorted_keys(st.file.doc)
        (name == "exact_exchange" || startswith(name, "exact_exchange.")) || continue
        t = texts(st.file.doc, name)
        x = String[ref(e, lower_text!(st, c, get(t, k, "0"), true)).s for k in ("alpha", "beta", "omega")]
        push!(out, concat("AttenuatedExchange{:", get(t, "kind", "erf"), ", _T}(", joined(x, ", "), ')'))
    end
    return tuple_text(out)
end

function nonlocal_text(st::State, e::Emitter)::String
    t = texts(st.file.doc, "nonlocal")
    isempty(t) && return ""
    t["kind"] == "vv10" || return "_throw_no_rvv10()"
    c = Context(:numbers)
    b = ref(e, lower_text!(st, c, t["b"], true)).s
    return concat("VV10Correlation{_T}(", b, ", ", ref(e, lower_text!(st, c, t["C"], true)).s, ", 1.0e-15)")
end

# A method of `f` for the functional, whose value `text` uses the names `uses` of parameters and constants.
function trait_function(st::State, f::String, type::String, text::String, uses::Vector{Symbol})::String
    lines = prelude(st, Context(:numbers), uses, "_P", "_f.params")
    return concat("@inline function ", f, "(_f::", type, "{:", st.file.name, ", _T, _P}) where {_T, _P}\n", joined(String[concat("    ", l, "\n") for l in lines], ""), "    return ", text, "\nend\n")
end

# The component k as an expression in the number type `T`, `_T` or `_P` of `_math_construct`; its numbers are in `_P`.
function component_constructor(st::State, e::Emitter, k::Component, T::String)::String
    kernel = kernel_of(st.file, k)
    isempty(kernel) || return concat(kernel, '(', T, ')')
    isempty(k.params) && return concat("_math_build(Val(:", k.of, "), ", T, ", _P)")
    c = Context(:numbers)
    owner = st.library.files[st.library.owner[k.of]]
    out = String[]
    for (name, text) in k.params
        haskey(texts(owner.doc, "params"), String(name)) || return fail(st, concat("the component `", k.of, "` has no parameter `", name, "`"))
        push!(out, concat(name, " = ", argument(e, lower_text!(st, c, text, true))))
    end
    return concat("_math_build(Val(:", k.of, "), ", T, ", _P, ", fields_text(out), ")")
end

# `_math_construct` of the file: the values derived from the parameters, the components, and the functional.
function construct_function(st::State, type::String, sum::Bool)::String
    e = Emitter(st, Context(:numbers), true)
    lines = String[]
    derived = Symbol[]
    for i in sort(st.derived)
        name = st.low_names[i]
        push!(lines, concat(name, " = ", ref(e, i).s))
        e.names[i] = name
        push!(derived, name)
    end
    result = if sum
        weights = texts(st.file.doc, "result.weights")
        terms = String[]
        for k in st.file.components
            w = argument(e, lower_text!(st, e.c, weights[String(k.alias)], true))
            push!(terms, concat('(', w, ", _math_semilocal(", component_constructor(st, e, k, "_T"), "))"))
        end
        n = nonlocal_text(st, e)
        # The exact exchange and the nonlocal term are those of this file; the sum holds the semilocal parts alone.
        concat("MathMix(XC(", tuple_text(terms), "), ", exchange_text(st, e), ", ", isempty(n) ? "nothing" : n, ')')
    else
        components = String[concat(k.alias, " = ", component_constructor(st, e, k, "_P")) for k in st.file.components if k.alias in st.used_components]
        q = isempty(derived) ? "_q" : concat("(; _q..., ", joined(derived, ", "), ')')
        tau = type == "MathLDA" || type == "MathGGA" ? "" : ", _math_tau_default(_T)"
        haskey(st.library.plain, st.file.name) && push!(components, concat("plain = _math_construct(Val(:", st.file.name, "_plain), _P, _P, _q, _d)"))
        concat(type, "{:", st.file.name, ", _T, _P}(", q, ", ", fields_text(components), ", _math_thresholds(_T, _d)", tau, ')')
    end
    head = prelude(st, Context(:numbers), Symbol[u for u in e.used if !(u in derived)], "_P", "_q")
    io = IOBuffer()
    write(io, concat("@inline function _math_construct(::Val{:", st.file.name, "}, ::Type{_T}, ::Type{_P}, _q::NamedTuple, _d::Float64) where {_T, _P}\n"))
    for l in appended(head, lines)
        write(io, concat("    ", indented(l), '\n'))
    end
    write(io, concat("    return ", result, "\nend\n"))
    return String(take!(io))
end

# The number types of the generated tables, and a number as a literal of one: the nearest Float64 or Float32, rounded once,
# and for BigFloat the decimals of the math file (`text`) or all digits of 256 bits.
const TABLE_TYPES = (:Float64, :Float32, :BigFloat)
function number_literal(v::BigFloat, text::String, type::Symbol)::String
    type === :Float64 && return repr(Float64(v))
    type === :Float32 && return repr(Float32(v))
    # The literal big"1" is a BigInt, big"1.0" a BigFloat.
    return concat("big\"", isempty(text) ? decimal_text(BigFloat(v; precision = 256)) : text, occursin(CheckMath.INTEGER, text) ? ".0" : "", '"')
end

function literal(st::State, text::String, type::Symbol, exponent::Bool)::String
    v = number_value(st, text)
    exponent && return concat(Int(v))
    return number_literal(v, occursin(CheckMath.DECIMAL, text) ? text : "", type)
end
function array_literal(st::State, item::Item, type::Symbol, exponent::Bool)::String
    row(l::Vector{String}) = tuple_text(String[literal(st, t, type, exponent) for t in l])
    return item.kind === :rows ? tuple_text(String[row(l) for l in item.rows]) : row(item.list)
end

# The parameters and arrays of the variant `name` (the file itself for its own name).
function defaults_text(st::State, name::String, type::Symbol)::String
    own = name == st.file.name ? Table() : table(st.file.doc, concat("variant.", name))
    out = String[]
    for k in sorted_keys(st.params)
        push!(out, concat(k, " = ", literal(st, haskey(own, k) ? own[k].text : st.params[k], type, false)))
    end
    arrays = table(st.file.doc, "params.arrays")
    for k in sorted_keys(arrays)
        exponent = arrays[k].kind === :strings && is_exponent_array(st, Symbol(k))
        push!(out, concat(k, " = ", array_literal(st, get(own, k, arrays[k]), type, exponent)))
    end
    return fields_text(out)
end

function constants_text(st::State, type::Symbol)::String
    out = String[]
    for i in st.used_constants
        push!(out, concat(st.constant_names[i], " = ", number_literal(st.g.values[i], get(st.constant_texts, i, ""), type)))
    end
    return fields_text(out)
end

# The methods that hold the numbers of the file: per variant the parameters, and the constants of the formulas.
function numbers_text(st::State)::String
    io = IOBuffer()
    external = top_list(st.file.doc, "external")
    names = appended([st.file.name], st.file.variants)
    for v in names
        write(io, concat("_math_file(::Val{:", v, "}) = Val(:", st.file.name, ")\n"))
        haskey(st.library.densities, v) && write(io, concat("_math_density(::Val{:", v, "}) = ", repr(parse(Float64, st.library.densities[v])), "\n"))
        write(io, concat("_math_external(::Val{:", v, "}) = ", tuple_text(String[concat(':', k) for k in external]), '\n'))
        for T in TABLE_TYPES
            write(io, concat("_math_defaults(::Val{:", v, "}, ::Type{", T, "}) = ", defaults_text(st, v, T), '\n'))
        end
    end
    if !isempty(st.used_constants)
        for T in TABLE_TYPES
            write(io, concat("_math_constants(::Val{:", st.file.name, "}, ::Type{", T, "}) = ", constants_text(st, T), '\n'))
        end
    end
    return String(take!(io))
end

function potential_text!(st::State)::String
    out = if haskey(st.result, "spin_potential")
        root = lower_text!(st, st.channel, st.result["spin_potential"], true)
        value_function(st, st.channel, concat("_math_potential(_f::MathPotential{:", st.file.name, "}, _s::MathChannel)"), root, "_s.n")
    else
        text = ""
        for (kind, type) in ((:polarized, "MathPoint"), (:restricted, "_MathRestricted"))
            c = Context(kind)
            root = lower_text!(st, c, st.result["potential"], true)
            text = concat(text, value_function(st, c, concat("_math_potential_of(_f::MathPotential{:", st.file.name, "}, _p::", type, ", _s::MathChannel)"), root, "_p.n"))
        end
        isempty(st.exports) || return fail(st, "a potential from total inputs uses entries of [spin]")
        text
    end
    n = st.needs[]
    return concat(out, "_math_potential_inputs(::MathPotential{:", st.file.name, "}) = (", has_input(n, SIGMA), ", ", has_input(n, LAPL), ", ", has_input(n, TAU), ")\n")
end

# The generated file of `file`, and what other files need to know of it.
function convert_file(file::MathFile, library::Library)::Tuple{String, Info}
    st = State(file, library)
    isempty(table(file.doc, "thresholds")) || return fail(st, "[thresholds] is not used: the threshold rules are those of src/frames.jl")
    name = file.name
    io = IOBuffer()
    write(io, concat("# Written by gen/convert.jl from math/", file.path, ".toml. Not to be edited: change the math file or its hints and\n# run the converter.\n\n"))
    if haskey(st.result, "spin_potential") || haskey(st.result, "potential")
        body = potential_text!(st)
        construct = construct_function(st, "MathPotential", false)
        write(io, concat(numbers_text(st), '\n', construct, '\n', body))
        return String(take!(io)), Info(st.needs[], :potential, false)
    end
    if is_sum(st)
        for k in file.components
            st.needs[] |= component_info(st, k).needs
        end
        construct = construct_function(st, "", true)
        write(io, concat(numbers_text(st), '\n', construct))
        return String(take!(io)), Info(st.needs[], :sum, false)
    end
    energy = channel_energy!(st)
    polarized, restricted = Context(:polarized), Context(:restricted)
    total = total_energy!(st, polarized)
    # The inputs of the entries that the total part takes from the channels are met when they are lowered.
    total_restricted = total_energy!(st, restricted)
    type = struct_name(st.needs[])
    functions = String[]
    has_channel = energy > 0 || !isempty(st.exports)
    has_channel && push!(functions, channel_function(st, energy, type))
    if total > 0
        push!(functions, value_function(st, polarized, concat("_math_total(_f::", type, "{:", name, "}, _p::MathPoint, _a, _b)"), total, "_p.n"))
        push!(functions, value_function(st, restricted, concat("_math_total(_f::", type, "{:", name, "}, _p::_MathRestricted, _a, _b)"), total_restricted, "_p.n"))
    end
    name in library.called && append!(functions, value_functions(st, type))
    # With both ∇²n and τ the bound σ ≤ 8nτ of each channel keeps the inputs apart.
    reduced = !has_channel && !st.joint[] && !(has_input(st.needs[], LAPL) && has_input(st.needs[], TAU))
    # An LDA whose total part takes nothing from its point but n.
    density = type == "MathLDA" && !has_channel && total > 0 && !occursin(r"\b_p(?!\.n\b|::)", functions[1])
    shape = iszero(total) ? "_ChannelSum" : has_channel ? "_ChannelsAndTotal" : reduced && st.needs[] > 0 ? "_ReducedTotal" : density ? "_DensityTotal" : "_JointTotal"
    push!(functions, concat("_math_shape(::", type, "{:", name, "}) = ", shape, "()\nkind(::", type, "{:", name, "}) = :", kind_name(st), "\n"))
    if type == "MathLaplacian"
        tau = has_input(st.needs[], TAU)
        note = tau ? "" : "# The formula takes the Laplacian and no τ: the τ of the caller is ignored completely, σ is not bounded by 8nτ.\n"
        push!(functions, concat(note, "_math_uses_tau(::MathLaplacian{:", name, "}) = Val(", tau, ")\n"))
    end
    e = Emitter(st, Context(:numbers), false)
    x = exchange_text(st, e)
    x == "()" || push!(functions, trait_function(st, "_math_exchange_terms", type, x, copy(e.used)))
    empty!(e.used)
    n = nonlocal_text(st, e)
    isempty(n) || push!(functions, trait_function(st, "nonlocal_term", type, n, copy(e.used)))
    construct = construct_function(st, type, false)
    write(io, concat(numbers_text(st), '\n', construct))
    for f in functions
        write(io, concat('\n', f))
    end
    return String(take!(io)), Info(st.needs[], :functional, reduced)
end

# The methods of `file`, the math file of the functional `name` without its hints, that evaluate a restricted point: the numbers, the constructor, the
# channel and the total part. The functional carries it as the component `plain`.
function plain_text(file::MathFile, library::Library, name::String)::String
    st = State(file, library)
    energy, restricted = channel_energy!(st), Context(:restricted)
    total = total_energy!(st, restricted)
    type = struct_name(st.needs[])
    (type == "MathMGGA" && total > 0 && !isempty(st.exports)) || return fail(st, "the form without hints at restricted points is generated for meta-GGAs of channels and total")
    functions = String[
        # A channel alone without the floor of 1 - ζ, which the hints do not have either.
        replace(channel_function(st, energy, type), "_component_channel(" => "_component_alone("),
        value_function(st, restricted, concat("_math_total(_f::", type, "{:", file.name, "}, _p::_MathRestricted, _a, _b)"), total, "_p.n"),
        concat("_math_shape(::", type, "{:", file.name, "}) = _ChannelsAndTotal()\n@inline _math_form(f::", type, "{:", name, "}, p::_MathRestricted) = _math_plain_form(f, p)\n"),
    ]
    io = IOBuffer()
    write(io, concat("\n# The formula without the hints, at restricted points (`_math_plain_form`).\n"))
    for T in TABLE_TYPES
        write(io, concat("_math_constants(::Val{:", file.name, "}, ::Type{", T, "}) = ", constants_text(st, T), '\n'))
    end
    write(io, concat('\n', construct_function(st, type, false)))
    for f in functions
        write(io, concat('\n', f))
    end
    return String(take!(io))
end

# `_math_value` of a file: the result of its frame at given arguments, for a correlation also at ζ = 0.
function value_functions(st::State, type::String)::Vector{String}
    frame = st.file.frame
    key = frame in (:gga_x, :gga_k, :mgga_x) ? "enhancement" : "energy_per_particle"
    haskey(st.result, key) || return fail(st, "another file calls this functional, whose result is not one value per particle")
    args = value_arguments(st)
    out = String[]
    kinds = Tuple{Symbol, String}[(:value, "MathZeta")]
    :_z in args && push!(kinds, (:value_restricted, "MathUnpolarized"))
    for (kind, zeta) in kinds
        c = Context(kind)
        root = lower_text!(st, c, st.result[key], true)
        names = String[a === :_z ? concat("_z::", zeta) : String(a) for a in args]
        push!(out, value_function(st, c, concat("_math_value(_f::", type, "{:", st.file.name, "}, ", joined(names, ", "), ')'), root, String(args[1])))
    end
    return out
end

# --- all files ---------------------------------------------------------------------------------------------------------

const FAMILIES = ("gga", "hyb", "lda", "mgga")

# Whether the file refers to its component k in an expression or, in a mix, by its weight.
is_used(f::MathFile, k::Component)::Bool =
    f.frame === :mix || any(e -> occursin(Regex(concat("(^|[^A-Za-z0-9_])", k.alias, "(_[sab])?([^A-Za-z0-9_]|\$)")), e), all_texts(f))

# The files whose `_math_value` another file calls: directly, or as a component of a file whose own value is called.
function find_called!(library::Library)::Nothing
    queue = String[]
    for name in sorted_keys(library.files), k in library.files[name].components
        isempty(kernel_of(library.files[name], k)) && haskey(library.owner, k.of) || continue
        any(e -> has_call(e, k.alias), all_texts(library.files[name])) && push!(queue, library.owner[k.of])
    end
    while !isempty(queue)
        name = pop!(queue)
        name in library.called && continue
        push!(library.called, name)
        f = library.files[name]
        for k in f.components
            is_used(f, k) && isempty(kernel_of(f, k)) && haskey(library.owner, k.of) && push!(queue, library.owner[k.of])
        end
    end
    return nothing
end

# f(args...), and the message of the `NotGenerated` it throws, "" where it throws none.
function attempt(f::F, args::Vararg{Any, N})::String where {F, N}
    try
        f(args...)
        return ""
    catch err
        err isa NotGenerated || rethrow()
        return concat(err.path, ": ", err.msg)
    end
end

# Reads the file `path` into the library.
function add_file!(library::Library, root::String, hints::String, path::String)::Nothing
    f = read_file(root, hints, path)
    names = appended([f.name], f.variants)
    for name in names
        haskey(library.owner, name) && throw(NotGenerated(f.path, concat("the name `", name, "` is also that of a functional of `", library.owner[name], "`")))
    end
    library.files[f.name] = f
    if haskey(f.doc[""], "plain")
        p = read_file(root, "", path)
        library.plain[f.name] = MathFile(concat(f.name, "_plain"), path, p.frame, p.dimension, p.doc, p.limits, p.components, String[])
    end
    for name in names
        library.owner[name] = f.name
    end
    return nothing
end
function add_generated!(out::Dict{String, String}, library::Library, f::MathFile)::Nothing
    text, info = convert_file(f, library)
    library.infos[f.name] = info
    haskey(library.plain, f.name) && (text = concat(text, plain_text(library.plain[f.name], library, f.name)))
    out[concat(f.path, ".jl")] = text
    return nothing
end

"""
    read_library(root, hints) -> (library, failures)

Every math file below `root` with its hints from the directory `hints`, and the messages of those that cannot be
read.
"""
function read_library(root::String, hints::String)::Tuple{Library, Vector{String}}
    library = Library(Dict{String, MathFile}(), Dict{String, String}(), Dict{String, Info}(), Set{String}(), Dict{String, String}(), Dict{String, MathFile}())
    failures = String[]
    for family in FAMILIES
        dir = path_to(root, family)
        isdir(dir) || continue
        for file in sort!(readdir(dir))
            endswith(file, ".toml") || continue
            message = attempt(add_file!, library, root, hints, concat(family, '/', chop(file; tail = 5)))
            isempty(message) || push!(failures, message)
        end
    end
    find_called!(library)
    return library, failures
end

# Converts the file `name` after those of its components. `active` holds the files whose conversion has begun.
function convert_one!(out::Dict{String, String}, failures::Vector{String}, library::Library, name::String, active::Set{String})::Nothing
    name in active && return nothing
    push!(active, name)
    f = library.files[name]
    for g in (haskey(library.plain, name) ? MathFile[f, library.plain[name]] : MathFile[f]), k in g.components
        is_used(g, k) && isempty(kernel_of(g, k)) && haskey(library.owner, k.of) && convert_one!(out, failures, library, library.owner[k.of], active)
    end
    message = attempt(add_generated!, out, library, f)
    isempty(message) || push!(failures, message)
    return nothing
end

# The functions of PureTaylor that only generated files use.
const IMPORTED_CALLS = (:besseli0, :besseli1, :besselk0, :besselk1, :dilog, :erf, :erfc, :erfcx, :expint_e1, :expint_e1x, :fast_asinh, :lambertw)

# The 64-bit FNV-1a digest of `text`, continued from `h`.
function digest(h::UInt64, text::String)::UInt64
    for b in codeunits(text)
        h = (h ⊻ b) * 0x00000100000001b3
    end
    return h
end
const DIGEST_START = 0xcbf29ce484222325
hex(h::UInt64)::String = string(h; base = 16, pad = 16)

"""
    input_digest(package) -> String

The digest of all that the generated files of the folder `package` depend on: the math files, the names of the reference rows, the
hints, the list of the speed gate and the converter. `generated.jl` holds it, so that a test finds generated files older
than their inputs without converting.
"""
function input_digest(package::String)::String
    h = DIGEST_START
    for family in FAMILIES, file in sort!(readdir(path_to(package, concat("math/", family))))
        h = digest(digest(h, file), read(path_to(package, concat("math/", family, "/", file)), String))
    end
    for file in sort!(readdir(path_to(package, "math/rows")))
        h = digest(h, file)
    end
    for file in sort!(readdir(path_to(package, "gen/hints")))
        h = digest(digest(h, file), read(path_to(package, concat("gen/hints/", file)), String))
    end
    for file in ("status.txt", "density_thresholds.txt", "check_math.jl", "convert.jl", "emit.jl")
        h = digest(h, read(path_to(package, concat("gen/", file)), String))
    end
    return hex(h)
end
# The digest of the generated files `out` by their relative paths, without `generated.jl`.
function output_digest(out::Dict{String, String})::String
    h = DIGEST_START
    for p in sorted_keys(out)
        p == "generated.jl" || (h = digest(digest(h, p), out[p]))
    end
    return hex(h)
end

status_of(name::String, rows::Set{String}, statuses::Dict{String, String})::String =
    get(statuses, name, name in rows ? "values_checked" : "formula_checked")

# The file `generated.jl`: the imports the generated files `out` need, their includes, and the table of the
# functionals. `rows` are the names that have stored reference values, `statuses` the statuses set by hand and `inputs`
# is the digest of what the converter reads (`input_digest`).
function index_text(library::Library, out::Dict{String, String}, rows::Set{String}, statuses::Dict{String, String}, inputs::String)::String
    io = IOBuffer()
    write(io, concat("# Written by gen/convert.jl: the generated functionals, one file per math file, and their table. Not to be edited.\n# Digest of the inputs: ", inputs, "\n# Digest of the other files: ", output_digest(out), "\n\n"))
    imports = String[String(f) for f in IMPORTED_CALLS if any(p -> has_call(out[p], f), sorted_keys(out))]
    isempty(imports) || write(io, concat("using PureTaylor: ", joined(imports, ", "), "\n\n"))
    paths = sort!(String[library.files[n].path for n in keys(library.infos)])
    for p in paths
        write(io, concat("include(\"", p, ".jl\")\n"))
    end
    write(io, concat("\n\"\"\"\n    MATH_FUNCTIONALS\n\nThe functionals generated from `PureXC/math/`: the `name` that [`math_functional`](@ref) takes, the public Libxc\nname and number, the math `file`, the `inputs` and the `status`. The `inputs` are\n`:lda`, `:gga`, `:mgga`; `:laplacian_tau` for (ρ, σ, lapl, τ);\n`:laplacian` for the same call where the formula has no τ, so that the τ given is ignored completely; or `:potential`\nfor one evaluated by [`xc_potential`](@ref).\n\nThe `status` says what has been checked:\n\n- `:values_checked`: values checked against stored Libxc values and 256-bit arithmetic;\n- `:formula_checked`: Libxc has no stored values for it, so values checked against 256-bit arithmetic only;\n- `:values_off`: agrees with 256-bit arithmetic, but differs from stored Libxc values for a reason not known;\n- `:speed_checked`: values checked, and the speed gate of the hand-written functionals passed.\n\"\"\"\n"))
    write(io, concat("const MATH_FUNCTIONALS = NamedTuple{(:name, :libxc, :id, :file, :inputs, :status), Tuple{Symbol, String, Int, Symbol, Symbol, Symbol}}[\n"))
    for p in paths
        f = library.files[last_part(p)]
        info = library.infos[f.name]
        kind_of_inputs = info.form === :potential ? "potential" : inputs_name(info.needs)
        for name in appended([f.name], f.variants)
            t = name == f.name ? f.doc[""] : table(f.doc, concat("variant.", name))
            write(io, concat("    (name = :", name, ", libxc = \"", t["libxc"].text, "\", id = ", t["id"].number, ", file = :", f.name, ", inputs = :", kind_of_inputs, ", status = :", status_of(name, rows, statuses), "),\n"))
        end
    end
    write(io, concat("]\n"))
    return String(take!(io))
end

"""
    convert_all(root, hints, names = String[]) -> (files, failures)

The generated files of the math files below `root`, by their paths relative to `src/generated/`, and one message
per math file that is not generated. `names`, where given, are the files or variants to generate, with the files they
refer to; `statuses` are the statuses set by hand (`status.txt`), `inputs` is the digest to record (`input_digest`)
and `densities` holds the density thresholds other than 1e-15 (`density_thresholds.txt`).
"""
function convert_all(root::String, hints::String, names::Vector{String} = String[], statuses::Dict{String, String} = Dict{String, String}(), inputs::String = "", densities::Dict{String, String} = Dict{String, String}())::Tuple{Dict{String, String}, Vector{String}}
    before = precision(BigFloat)
    setprecision(BigFloat, 512)
    try
        precision(BigFloat) == 512 || throw(ArgumentError("convert: the precision of BigFloat is set by the caller"))
        return convert_files(root, hints, names, statuses, inputs, densities)
    finally
        setprecision(BigFloat, before)
    end
end
function convert_files(root::String, hints::String, names::Vector{String}, statuses::Dict{String, String}, inputs::String, densities::Dict{String, String})::Tuple{Dict{String, String}, Vector{String}}
    library, failures = read_library(root, hints)
    merge!(library.densities, densities)
    out = Dict{String, String}()
    active = Set{String}()
    for name in (isempty(names) ? sorted_keys(library.files) : names)
        if haskey(library.owner, name)
            convert_one!(out, failures, library, library.owner[name], active)
        else
            push!(failures, concat(name, ": no math file or variant has this name"))
        end
    end
    folder = path_to(root, "rows")
    rows = Set{String}(isdir(folder) ? String[String(chop(f; tail = 5)) for f in readdir(folder)] : String[])
    out["generated.jl"] = index_text(library, out, rows, statuses, inputs)
    return out, sort!(failures)
end

"""
    result_value(library, name, key, inputs) -> BigFloat

The entry `key` of [result] of the math file `name` at the numbers `inputs` of its raw inputs (for a key of one channel
those ending in _s), or of the arguments of its short frame, evaluated from the expressions in the precision in force:
a check of the generated code, and of hints against the file without them. The k-th component of the file is
represented by the number −1/(20 + k), or 1/(20 + k) for an enhancement factor, so the value of a file with
components serves only the comparison of two forms of one formula. Files that use `poly2`, `legendre` or `legendre2` have no value.
"""
function result_value(library::Library, name::String, key::String, inputs::Dict{Symbol, BigFloat})::BigFloat
    st = State(library.files[name], library)
    c = Context(:numbers)
    for k in sort!(collect(keys(inputs)))
        c.inputs[k] = number!(st.g, inputs[k])
    end
    for k in sorted_keys(st.params)
        c.names[Symbol(k)] = number!(st.g, number_value(st, st.params[k]))
    end
    for (k, comp) in pairs(st.file.components), tail in ("", "_s", "_a", "_b")
        c.names[symbol(comp.alias, tail)] = number!(st.g, -1, 20 + k)
    end
    id = lower_text!(st, c, st.result[key], true)
    is_number(st.g, id) || return fail(st, "the result is not a number")
    return st.g.values[id]
end

# The generated files present below `dir`, by their relative paths.
function present_files(dir::String)::Vector{String}
    out = String[]
    isfile(path_to(dir, "generated.jl")) && push!(out, "generated.jl")
    for family in FAMILIES
        isdir(path_to(dir, family)) || continue
        for file in sort!(readdir(path_to(dir, family)))
            endswith(file, ".jl") && push!(out, concat(family, '/', file))
        end
    end
    return out
end

# The lines `name status` of the file `path`; those with `#` are comments.
function read_statuses(path::String)::Dict{String, String}
    out = Dict{String, String}()
    for l in split(read(path, String), '\n')
        isempty(strip(l)) || startswith(l, '#') || setindex!(out, String(last(split(l))), String(first(split(l))))
    end
    return out
end

function main(args::Vector{String})::Int
    check = length(args) == 1 && args[1] == "--check"
    names = check ? String[] : args
    any(a -> startswith(a, "-"), names) && (print_line("usage: convert.jl [--check | NAME...]"); return 2)
    dir = path_to(@__DIR__, "../src/generated")
    statuses = read_statuses(path_to(@__DIR__, "status.txt"))
    files, failures = convert_all(path_to(@__DIR__, "../math"), path_to(@__DIR__, "hints"), names, statuses, input_digest(path_to(@__DIR__, "..")), read_statuses(path_to(@__DIR__, "density_thresholds.txt")))
    for f in failures
        print_line(f)
    end
    if check
        differing = String[p for p in sorted_keys(files) if !isfile(path_to(dir, p)) || read(path_to(dir, p), String) != files[p]]
        append!(differing, String[p for p in present_files(dir) if !haskey(files, p)])
        for p in differing
            print_line(concat("differs from its math file: src/generated/", p))
        end
        return isempty(differing) && isempty(failures) ? 0 : 1
    end
    # With names given, the table holds these alone and the other files stay unused.
    stale = isempty(names) ? String[p for p in present_files(dir) if !haskey(files, p)] : String[]
    for p in stale
        print_line(concat("has no math file, delete it: src/generated/", p))
    end
    for family in FAMILIES
        mkpath(path_to(dir, family))
    end
    for p in sorted_keys(files)
        write(path_to(dir, p), files[p])
    end
    print_line(concat(length(files) - 1, " files written, ", length(failures), " not converted"))
    return isempty(failures) && isempty(stale) ? 0 : 1
end
