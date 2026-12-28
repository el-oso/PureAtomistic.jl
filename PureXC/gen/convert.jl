# Converter of the math files of `PureXC/math/` (format: `PureXC/math/FORMAT.md`) into the Julia functionals of
# `PureXC/src/generated/`. `gen/DESIGN.md` describes what it generates and why.
#
#     julia --project=PureXC/test PureXC/gen/convert.jl            # writes src/generated/
#     julia --project=PureXC/test PureXC/gen/convert.jl --check    # writes nothing
#     julia --project=PureXC/test PureXC/gen/convert.jl NAME...    # only these files and those they refer to
#
# The exit status is 1 if a file is not converted, or with --check if src/generated/ differs.
#
# Every file passes the checker (`check_math.jl`), with its hints merged, before it is read here. An
# expression is turned into a graph in which equal subexpressions are one node, constants are folded in
# 512-bit arithmetic and factors that depend on parameters alone are separated from those that depend on the
# inputs; the Julia text is written from the graph (`emit.jl`). Nothing is evaluated as code. The output
# depends on the files alone: names, order and digits are the same on every run.
module ConvertMath

    using PureTaylor: besseli0, besseli1, besselk0, besselk1, dilog, erf, erfc, erfcx, expint_e1, expint_e1x, lambertw
    using StrictMode: @strict_policy

    include("check_math.jl")
    using .CheckMath: Doc, Table, Item, Tree, appended, concat, is_call, joined, last_part, path_to, print_line, read_tree, symbol
    import .CheckMath: part

    export convert_all, NotGenerated

    """
        NotGenerated(path, msg)

    The math file `path` cannot be converted, and why.
    """
    struct NotGenerated <: Exception
        path::String
        msg::String
    end
    Base.showerror(io::Base.IO, e::NotGenerated) = write(io, concat("convert: ", e.path, ": ", e.msg))

    # --- files ----------------------------------------------------------------------------------------

    # A hint's expansion of an entry where `variable` is below (or above) `switch`, for derivatives of order `from` and above.
    struct Limit
        variable::Symbol
        switch::String
        series::String
        above::Bool
        from::Int
    end

    # A component: the functional `of`, its changed parameters and replaced inputs, as (name, expression).
    struct Component
        alias::Symbol
        of::String
        params::Vector{Tuple{Symbol, String}}
        inputs::Vector{Tuple{Symbol, String}}
    end

    struct MathFile
        name::String
        path::String                          # "gga/pbe_x"
        frame::Symbol
        dimension::Int
        doc::Doc
        limits::Dict{Symbol, Limit}
        components::Vector{Component}         # `use` in its order, then the aliases sorted
        variants::Vector{String}
    end

    # What other files need to know of a converted file.
    struct Info
        needs::Int                            # the inputs it takes: SIGMA | LAPL | TAU
        form::Symbol                          # :functional, :sum (a `MathMix`) or :potential
        reduced::Bool                         # an energy of n_α, n_β, σ and τ alone
    end
    const SIGMA = 1
    const LAPL = 2
    const TAU = 4
    has_input(needs::Int, bit::Int)::Bool = !iszero(needs & bit)

    # The hand-written functionals by the name the math files give them: the constructor and the inputs.
    const KERNELS = Dict{String, Tuple{String, Int}}(
        "slater_x" => ("lda_x", 0), "lda_x" => ("lda_x", 0), "lda_c_pw" => ("lda_c_pw", 0), "lda_c_pw_mod" => ("lda_c_pw_mod", 0),
        "lda_c_vwn" => ("lda_c_vwn", 0), "lda_c_vwn_rpa" => ("lda_c_vwn_rpa", 0), "lda_c_pz" => ("lda_c_pz", 0),
        "pbe_x" => ("pbe_x", SIGMA), "pbe_c" => ("pbe_c", SIGMA), "b88_x" => ("b88_x", SIGMA), "lyp_c" => ("lyp_c", SIGMA),
        "p86_c" => ("p86_c", SIGMA), "mpw91_x" => ("mpw91_x", SIGMA), "wb97x_d" => ("wb97x_d", SIGMA), "b3lyp" => ("b3lyp", SIGMA),
        "tpss_x" => ("tpss_x", SIGMA | TAU), "tpss_c" => ("tpss_c", SIGMA | TAU), "scan_x" => ("scan_x", SIGMA | TAU),
        "scan_c" => ("scan_c", SIGMA | TAU), "m06l_x" => ("m06l_x", SIGMA | TAU), "m06l_c" => ("m06l_c", SIGMA | TAU),
        "m062x_x" => ("m062x_x", SIGMA | TAU), "m062x_c" => ("m062x_c", SIGMA | TAU), "wb97m_v" => ("wb97m_v", SIGMA | TAU),
    )
    # Those that are a function of r_s and ζ and can be called with them.
    const ZETA_KERNELS = ("lda_c_pw", "lda_c_pw_mod", "lda_c_vwn", "lda_c_vwn_rpa", "lda_c_pz")
    # Those whose opposite-spin part has a form without cancellation (`_component_opposite`), from the energies per
    # particle of the two channels, each the fully polarized gas (`_component_same`).
    const OPPOSITE_KERNELS = ("lda_c_pw", "lda_c_pw_mod", "lda_c_vwn")
    # Those of them whose difference from the energy per particle of the larger channel has such a form too
    # (`_component_major_difference`).
    const MAJOR_KERNELS = ("lda_c_pw", "lda_c_pw_mod")
    # Those without an energy at a polarized point, only derivatives: they serve as terms of a sum (`MathMix`) alone.
    const TERM_KERNELS = ("scan_c", "m06l_c", "m062x_c")
    # The functions of `src/attenuation.jl`, those of the exponential integral, `lambertw1p` and the integral of LB94 in `src/special.jl`, and `number(x)`, the
    # value of x with no derivative: only hints may call them.
    const HINT_CALLS = (:attenuation_erf, :attenuation_yukawa, :attenuation_j2, :attenuation_j3, :expint_e2x, :expint_e4x, :expint_e72x, :expint_regular, :expint_entire, :expint_tail, :besselk_tail, :lambertw1p, :lb94_integral, :lb94_start, :number, :attenuation_erf_scaled, :attenuation_yukawa_scaled)

    table(doc::Doc, name::String)::Table = get(doc, name, Table())
    texts(doc::Doc, name::String)::Dict{String, String} = Dict{String, String}(k => v.text for (k, v) in table(doc, name) if v.kind === :string)
    sorted_keys(d::Dict{String, T}) where {T} = sort!(collect(keys(d)))
    top_text(doc::Doc, k::String)::String = haskey(doc[""], k) ? doc[""][k].text : ""
    top_list(doc::Doc, k::String)::Vector{String} = haskey(doc[""], k) ? doc[""][k].list : String[]

    function read_components(doc::Doc)::Vector{Component}
        out = Component[]
        for name in top_list(doc, "use")
            push!(out, Component(Symbol(name), name, Tuple{Symbol, String}[], Tuple{Symbol, String}[]))
        end
        for t in sorted_keys(doc)
            startswith(t, "component.") || continue
            entries = texts(doc, t)
            c = Component(Symbol(t[11:end]), entries["of"], Tuple{Symbol, String}[], Tuple{Symbol, String}[])
            for k in sorted_keys(entries)
                k == "of" && continue
                push!(Symbol(k) in CheckMath.RAW_INPUTS ? c.inputs : c.params, (Symbol(k), entries[k]))
            end
            push!(out, c)
        end
        return out
    end

    # The tables of the hints file `path` laid over `doc`: an entry replaces the one of its name or is new. Returns
    # the [limit.<name>] tables.
    function merge_hints!(doc::Doc, path::String)::Dict{Symbol, Limit}
        limits = Dict{Symbol, Limit}()
        isfile(path) || return limits
        errs = String[]
        hints = CheckMath.read_doc!(errs, read(path, String))
        isempty(errs) || throw(NotGenerated(path, joined(errs, "; ")))
        for t in sorted_keys(hints)
            if isempty(t)
                # A hint may use further components.
                more = top_list(hints, "use")
                isempty(more) || (doc[""]["use"] = Item(:strings, "", 0, appended(top_list(doc, "use"), more)))
                # `plain = "restricted"`: see `plain_text`.
                if haskey(hints[t], "plain")
                    hints[t]["plain"].text == "restricted" || throw(NotGenerated(path, "`plain` is `restricted`"))
                    doc[""]["plain"] = hints[t]["plain"]
                end
            elseif t in ("constants", "spin", "define", "result")
                # The energy of a hint takes the place of the file's, whichever of the two keys each uses: both together are a sum.
                energies = ("energy_per_particle", "energy_per_volume")
                if t == "result" && any(k -> haskey(hints[t], k), energies)
                    foreach(k -> delete!(doc[t], k), energies)
                end
                merge!(get!(doc, t, Table()), hints[t])
            elseif startswith(t, "limit.")
                e = texts(hints, t)
                all(k -> haskey(e, k), ("variable", "switch", "series")) || throw(NotGenerated(path, concat("[", t, "] needs variable, switch and series")))
                side = get(e, "side", "below")
                side == "below" || side == "above" || throw(NotGenerated(path, concat("[", t, "].side is `below` or `above`")))
                limits[Symbol(t[7:end])] = Limit(Symbol(e["variable"]), e["switch"], e["series"], side == "above", parse(Int, get(e, "from", "0")))
            else
                throw(NotGenerated(path, concat("a hints file has no table [", t, "]")))
            end
        end
        return limits
    end

    # The math file `path` ("gga/pbe_x") below `root`, checked, with the hints of `hints`/<name>.toml.
    function read_file(root::String, hints::String, path::String)::MathFile
        file = path_to(root, concat(path, ".toml"))
        errs = CheckMath.check_math(file)
        isempty(errs) || throw(NotGenerated(path, joined(errs, "; ")))
        doc = CheckMath.read_doc!(errs, read(file, String))
        hint = path_to(hints, concat(last_part(path), ".toml"))
        limits = merge_hints!(doc, hint)
        if isfile(hint)
            # The checker knows no hint calls: they pass as components.
            extended = copy(doc)
            extended[""] = copy(doc[""])
            delete!(extended[""], "plain")
            extended[""]["use"] = Item(:strings, "", 0, appended(top_list(doc, "use"), String[String(h) for h in HINT_CALLS]))
            volume = Symbol(top_text(doc, "frame")) === :lda_x && haskey(doc["result"], "energy_per_volume")
            if volume
                # The checker knows this key in the frame `general` alone; the names in its scope are those of the other key.
                extended["result"] = Table("energy_per_particle" => doc["result"]["energy_per_volume"])
            end
            CheckMath.check_doc!(errs, extended, file)
            isempty(errs) || throw(NotGenerated(path, concat("with its hints: ", joined(errs, "; "))))
        end
        d = haskey(doc[""], "dimension") ? doc[""]["dimension"].number : 3
        variants = String[t[9:end] for t in sorted_keys(doc) if startswith(t, "variant.")]
        return MathFile(top_text(doc, "name"), path, Symbol(top_text(doc, "frame")), d, doc, limits, read_components(doc), variants)
    end

    # Every expression of a file, of its result, its entries and its replaced inputs.
    function all_texts(f::MathFile)::Vector{String}
        out = String[]
        for t in ("spin", "define", "result")
            e = texts(f.doc, t)
            for k in sorted_keys(e)
                push!(out, e[k])
            end
        end
        for c in f.components, (_, e) in c.inputs
            push!(out, e)
        end
        for name in sort!(collect(keys(f.limits)))
            push!(out, f.limits[name].series)
        end
        return out
    end
    # Whether the expression `text` calls the function or component `f`.
    has_call(text::String, f::Symbol)::Bool = occursin(Regex(concat("(^|[^A-Za-z0-9_])", f, "\\(")), text)
    # Whether `text` has the value of the component `f` in the gas of one channel.
    has_channel(text::String, f::Symbol)::Bool = occursin(Regex(concat("(^|[^A-Za-z0-9_])", f, "_[sab]([^A-Za-z0-9_]|\$)")), text)

    # --- the graph ------------------------------------------------------------------------------------

    # A number with all its digits: d.ddd…e±xx without trailing zeros.
    function decimal_text(v::BigFloat)::String
        s = Base.MPFR.string_mpfr(v, "%Re")
        i = findfirst('e', s)
        isnothing(i) && return s
        return joined([String(rstrip(rstrip(s[1:prevind(s, i)], '0'), '.')), s[i:end]], "")
    end
    part(x::BigFloat)::String = decimal_text(x)

    # A node of the expression graph. `op` is one of
    #   :const     a number (`Graph.values`), with p/q its exact value where q > 0
    #   :param     a parameter; :array, an array of parameters
    #   :leaf      an input; :bound, the variable of a sum, root or integral (p = 1: an element of an integer array)
    #   :scaled    args = (coefficient of parameters alone, factor that depends on the inputs)
    #   :add :mul :div    sum of the args, product and quotient of two
    #   :pow       args[1]^(p/q); :gpow, args[1]^args[2]; :ipow, args[1]^args[2] with an integer array element
    #   :call      the function `name` of the args; p > 0: a bound that holds only for derivatives of order p and above
    #   :select    `name`(args[1], args[2]) ? args[3] : args[4]; p > 0: args[4] at every point below order p
    #   :poly :horner :poly2 :legendre :legendre2    the array functions; :horner has its coefficients in args[2:end]
    #   :sum       args = (summand, arrays...); :root, :integral, args = (expression, lower end, upper end, variable)
    #   :particle :energy :channel :value :opposite :major   the forms of the component `name`
    #   :same      the energy per particle of the component `name` in the gas of one spin, args = (its density,)
    # `level` is 0 for a number, 1 where only parameters enter, 2 where an input does. `sign` is ±2 for a node known to
    # be positive or negative, ±1 where it may also be zero, 0 where nothing is known. `bound` holds the bound
    # variables the node contains free.
    struct Node
        op::Symbol
        name::Symbol
        args::Vector{Int}
        p::Int
        q::Int
        level::Int
        sign::Int
        bound::Vector{Int}
    end

    struct Graph
        nodes::Vector{Node}
        values::Vector{BigFloat}
        index::Dict{String, Int}
    end
    Graph() = Graph(Node[], BigFloat[], Dict{String, Int}())

    is_low(g::Graph, i::Int)::Bool = g.nodes[i].level <= 1 && isempty(g.nodes[i].bound)
    is_number(g::Graph, i::Int)::Bool = g.nodes[i].op === :const
    is_exact(g::Graph, i::Int, p::Int)::Bool = is_number(g, i) && isone(g.nodes[i].q) && g.nodes[i].p == p
    node_sign(g::Graph, i::Int)::Int = g.nodes[i].sign

    # The node `n` with the value `v`, or the one already stored under `key`.
    function intern!(g::Graph, key::String, n::Node, v::BigFloat)::Int
        haskey(g.index, key) && return g.index[key]
        push!(g.nodes, n)
        push!(g.values, v)
        g.index[key] = length(g.nodes)
        return length(g.nodes)
    end

    sign_of(v::BigFloat)::Int = v > 0 ? 2 : v < 0 ? -2 : 1
    # In BigInt: the overflow message of the `gcd` of two `Int` boxes.
    common_divisor(p::Int, q::Int)::Int = Int(gcd(big(p), big(q)))

    function number!(g::Graph, v::BigFloat)::Int
        isinteger(v) && abs(v) < 10^9 && return number!(g, Int(v), 1)
        return intern!(g, concat("c:", v), Node(:const, :none, Int[], 0, 0, 0, sign_of(v), Int[]), v)
    end
    function number!(g::Graph, p::Int, q::Int)::Int
        d = common_divisor(p, q) * (q < 0 ? -1 : 1)
        a, b = p ÷ d, q ÷ d
        v = BigFloat(a) / b
        return intern!(g, concat("r:", a, "/", b), Node(:const, :none, Int[], a, b, 0, sign_of(v), Int[]), v)
    end
    # The exact rational a/b where it is small enough to be kept as one, else the number v.
    function rational!(g::Graph, a::BigInt, b::BigInt, v::BigFloat)::Int
        iszero(b) && return number!(g, v)
        d = gcd(a, b)
        x, y = a ÷ d, b ÷ d
        return abs(x) < 10^9 && abs(y) < 10^9 ? number!(g, Int(x), Int(y)) : number!(g, v)
    end
    both_exact(g::Graph, a::Int, b::Int)::Bool = g.nodes[a].q > 0 && g.nodes[b].q > 0

    function node!(g::Graph, op::Symbol, name::Symbol, args::Vector{Int}, p::Int, q::Int, level::Int, sign::Int, bound::Vector{Int})::Int
        key = concat(op, ':', name, ':', p, '/', q, ':', sign, ':', joined(args, ","))
        return intern!(g, key, Node(op, name, args, p, q, level, sign, bound), BigFloat(0))
    end
    # A node whose level and bound variables are those of its arguments, the level at least `least`.
    function node!(g::Graph, op::Symbol, name::Symbol, args::Vector{Int}, sign::Int; p::Int = 0, q::Int = 0, least::Int = 1)::Int
        level = least
        bound = Int[]
        for a in args
            level = max(level, g.nodes[a].level)
            union!(bound, g.nodes[a].bound)
        end
        return node!(g, op, name, args, p, q, level, sign, sort!(bound))
    end
    leaf!(g::Graph, op::Symbol, name::Symbol, level::Int, sign::Int; p::Int = 0)::Int = node!(g, op, name, Int[], p, 0, level, sign, Int[])
    function bound!(g::Graph, name::Symbol, sign::Int, kind::Int)::Int
        key = concat("bound:", name, ':', sign, ':', kind)
        haskey(g.index, key) && return g.index[key]
        return intern!(g, key, Node(:bound, name, Int[], kind, 0, 1, sign, [length(g.nodes) + 1]), BigFloat(0))
    end

    one!(g::Graph)::Int = number!(g, 1, 1)
    zero!(g::Graph)::Int = number!(g, 0, 1)

    # The sign of a product.
    sign_product(a::Int, b::Int)::Int = sign(a) * sign(b) * min(abs(a), abs(b))

    # x = (coefficient of parameters alone) · (factor of the inputs): the pair of nodes, 1 where one is absent.
    function split_scaled(g::Graph, i::Int)::Tuple{Int, Int}
        n = g.nodes[i]
        n.op === :scaled && return (n.args[1], n.args[2])
        return is_low(g, i) ? (i, one!(g)) : (one!(g), i)
    end
    function scaled!(g::Graph, c::Int, x::Int)::Int
        is_exact(g, x, 1) && return c
        is_exact(g, c, 1) && return x
        is_exact(g, c, 0) && return c
        return node!(g, :scaled, :none, [c, x], sign_product(node_sign(g, c), node_sign(g, x)))
    end

    # Product and quotient of two nodes of parameters alone.
    function low_multiply!(g::Graph, a::Int, b::Int)::Int
        is_exact(g, a, 1) && return b
        is_exact(g, b, 1) && return a
        (is_exact(g, a, 0) || is_exact(g, b, 0)) && return zero!(g)
        if is_number(g, a) && is_number(g, b)
            v = g.values[a] * g.values[b]
            both_exact(g, a, b) || return number!(g, v)
            na, nb = g.nodes[a], g.nodes[b]
            return rational!(g, big(na.p) * nb.p, big(na.q) * nb.q, v)
        end
        is_number(g, b) && return low_multiply!(g, b, a)
        m = g.nodes[b]
        # A number stands first in a product, so two of them meet here.
        is_number(g, a) && m.op === :mul && is_number(g, m.args[1]) && return low_multiply!(g, low_multiply!(g, a, m.args[1]), m.args[2])
        return node!(g, :mul, :none, [a, b], sign_product(node_sign(g, a), node_sign(g, b)))
    end
    function low_divide!(g::Graph, a::Int, b::Int)::Int
        is_exact(g, b, 1) && return a
        is_exact(g, a, 0) && return a
        if is_number(g, a) && is_number(g, b)
            v = g.values[a] / g.values[b]
            both_exact(g, a, b) || return number!(g, v)
            na, nb = g.nodes[a], g.nodes[b]
            return rational!(g, big(na.p) * nb.q, big(na.q) * nb.p, v)
        end
        return node!(g, :div, :none, [a, b], sign_product(node_sign(g, a), node_sign(g, b)))
    end

    # The base and the exponent p/q of a node that is a power, or of the node itself.
    function base_power(g::Graph, i::Int)::Tuple{Int, Int, Int}
        n = g.nodes[i]
        return n.op === :pow ? (n.args[1], n.p, n.q) : (i, 1, 1)
    end

    # x·y (s = 1) or x/y (s = −1) of two powers of one base as one power, 0 where they are not or where that is no
    # identity: it is one for a positive base, and for integer powers whose product or quotient has no pole.
    function join_powers!(g::Graph, x::Int, y::Int, s::Int)::Int
        bx, px, qx = base_power(g, x)
        by, py, qy = base_power(g, y)
        bx == by || return 0
        integer = isone(qx) && isone(qy) && px > 0 && s * py > 0
        integer || node_sign(g, bx) == 2 || return 0
        return power!(g, bx, px * qy + s * py * qx, qx * qy)
    end
    function core_multiply!(g::Graph, x::Int, y::Int)::Int
        is_exact(g, x, 1) && return y
        is_exact(g, y, 1) && return x
        joined = join_powers!(g, x, y, 1)
        joined > 0 && return joined
        m = g.nodes[y]
        if m.op === :mul
            # x·(a·b) with x and a powers of one base: √w·(√w·f(w)) = w·f(w).
            first_ = join_powers!(g, x, m.args[1], 1)
            first_ > 0 && return core_multiply!(g, first_, m.args[2])
        end
        return node!(g, :mul, :none, [x, y], sign_product(node_sign(g, x), node_sign(g, y)))
    end
    function core_divide!(g::Graph, x::Int, y::Int)::Int
        is_exact(g, y, 1) && return x
        is_exact(g, x, 1) && return power!(g, y, -1, 1)
        joined = join_powers!(g, x, y, -1)
        joined > 0 && return joined
        b, p, q = base_power(g, y)
        # One power series of a positive input costs less than the division by it.
        g.nodes[b].op === :leaf && g.nodes[y].op === :pow && node_sign(g, b) == 2 && return core_multiply!(g, x, power!(g, b, -p, q))
        return node!(g, :div, :none, [x, y], sign_product(node_sign(g, x), node_sign(g, y)))
    end

    function multiply!(g::Graph, a::Int, b::Int)::Int
        ca, xa = split_scaled(g, a)
        cb, xb = split_scaled(g, b)
        return scaled!(g, low_multiply!(g, ca, cb), core_multiply!(g, xa, xb))
    end
    function divide!(g::Graph, a::Int, b::Int)::Int
        ca, xa = split_scaled(g, a)
        cb, xb = split_scaled(g, b)
        return scaled!(g, low_divide!(g, ca, cb), core_divide!(g, xa, xb))
    end
    negate!(g::Graph, a::Int)::Int = multiply!(g, number!(g, -1, 1), a)

    # Whether a product or quotient holds a root of even order, which its square removes.
    function has_even_root(g::Graph, i::Int)::Bool
        n = g.nodes[i]
        n.op === :pow && return iseven(n.q)
        (n.op === :mul || n.op === :div) && return has_even_root(g, n.args[1]) || has_even_root(g, n.args[2])
        return false
    end

    # Whether v^(p/q) is a real number.
    has_power(v::BigFloat, p::Int, q::Int)::Bool = v > 0 || (iszero(v) ? p > 0 : isodd(q))
    function number_power(v::BigFloat, p::Int, q::Int)::BigFloat
        isone(q) && return v^p
        v < 0 && isodd(q) && return (isodd(p) ? -1 : 1) * (-v)^(BigFloat(p) / q)
        q == 2 && return sqrt(v)^p
        return v^(BigFloat(p) / q)
    end

    # x^(p/q).
    function power!(g::Graph, x::Int, p0::Int, q0::Int)::Int
        d = common_divisor(p0, q0)
        p, q = p0 ÷ d, q0 ÷ d
        iszero(p) && return one!(g)
        p == q && return x
        n = g.nodes[x]
        if is_number(g, x) && has_power(g.values[x], p, q)
            v = number_power(g.values[x], p, q)
            (n.q > 0 && isone(q) && abs(p) <= 32) || return number!(g, v)
            return p > 0 ? rational!(g, big(n.p)^p, big(n.q)^p, v) : rational!(g, big(n.q)^(-p), big(n.p)^(-p), v)
        end
        if n.op === :scaled && (isone(q) || node_sign(g, n.args[1]) == 2)
            return scaled!(g, power!(g, n.args[1], p, q), power!(g, n.args[2], p, q))
        end
        if n.op === :pow
            # (b^r)^(p/q) = b^(rp/q): for b > 0, for integer powers, where b^r has b ≥ 0 as its domain, and for b ≥ 0
            # without a pole.
            s = node_sign(g, n.args[1])
            (s == 2 || (isone(q) && isone(n.q)) || iseven(n.q) || (isone(s) && p > 0 && n.p > 0)) && return power!(g, n.args[1], p * n.p, q * n.q)
        end
        if isone(q) && p >= 2 && has_even_root(g, x)
            isodd(p) && return multiply!(g, power!(g, x, p - 1, 1), x)
            a, b = power!(g, n.args[1], 2, 1), power!(g, n.args[2], 2, 1)
            return power!(g, n.op === :mul ? multiply!(g, a, b) : divide!(g, a, b), p ÷ 2, 1)
        end
        if n.op === :leaf && (q > 1 || p < 0)
            # Non-integer and negative powers of 1 ± ζ take the factor kept at or above ε_ζ.
            n.name === :_up && return power!(g, leaf!(g, :leaf, :_upf, 2, 2), p, q)
            n.name === :_um && return power!(g, leaf!(g, :leaf, :_umf, 2, 2), p, q)
        end
        s = isone(q) && iseven(p) ? (abs(n.sign) == 2 ? 2 : 1) : iseven(q) ? max(n.sign, 1) : n.sign
        return node!(g, :pow, :none, [x], s; p, q)
    end

    function general_power!(g::Graph, x::Int, b::Int)::Int
        is_exact(g, x, 1) && return x
        nb = g.nodes[b]
        is_number(g, b) && nb.q > 0 && return power!(g, x, nb.p, nb.q)
        is_number(g, x) && is_number(g, b) && g.values[x] > 0 && return number!(g, g.values[x]^g.values[b])
        n = g.nodes[x]
        n.op === :leaf && n.name === :_up && return general_power!(g, leaf!(g, :leaf, :_upf, 2, 2), b)
        n.op === :leaf && n.name === :_um && return general_power!(g, leaf!(g, :leaf, :_umf, 2, 2), b)
        nb.op === :bound && isone(nb.p) && return node!(g, :ipow, :none, [x, b], n.sign >= 1 ? n.sign : 0)
        return node!(g, :gpow, :none, [x, b], max(n.sign, 1))
    end

    # 1 − ζ^m as a product with the factors 1 ± ζ, m even; 0 where no such form is used.
    function one_minus_zeta!(g::Graph, zeta::Int, m::Int)::Int
        pm = multiply!(g, leaf!(g, :leaf, :_up, 2, 1), leaf!(g, :leaf, :_um, 2, 1))
        m == 2 && return pm
        z2 = power!(g, zeta, 2, 1)
        m == 6 && return multiply!(g, pm, add!(g, [one!(g), z2, power!(g, zeta, 4, 1)]))
        m in (4, 8, 12, 16) || return 0
        return multiply!(g, one_minus_zeta!(g, zeta, m ÷ 2), add!(g, [one!(g), power!(g, zeta, m ÷ 2, 1)]))
    end

    # The rewrite of c + x for 1 ± ζ and 1 − ζ^m, which cancel near full polarization; 0 for any other sum.
    function zeta_factor!(g::Graph, c::Int, x::Int)::Int
        is_exact(g, c, 1) || return 0
        f, y = split_scaled(g, x)
        s = is_exact(g, f, 1) ? 1 : is_exact(g, f, -1) ? -1 : 0
        iszero(s) && return 0
        b, p, q = base_power(g, y)
        (g.nodes[b].op === :leaf && g.nodes[b].name === :zeta && isone(q)) || return 0
        isone(p) && return leaf!(g, :leaf, s > 0 ? :_up : :_um, 2, 1)
        return s < 0 && p > 0 && iseven(p) ? one_minus_zeta!(g, b, p) : 0
    end

    add_sign(a::Int, b::Int)::Int = a >= 1 && b >= 1 ? max(a, b) : a <= -1 && b <= -1 ? min(a, b) : 0

    function low_add!(g::Graph, a::Int, b::Int)::Int
        is_exact(g, a, 0) && return b
        is_exact(g, b, 0) && return a
        if is_number(g, a) && is_number(g, b)
            v = g.values[a] + g.values[b]
            both_exact(g, a, b) || return number!(g, v)
            na, nb = g.nodes[a], g.nodes[b]
            return rational!(g, big(na.p) * nb.q + big(nb.p) * na.q, big(na.q) * nb.q, v)
        end
        return node!(g, :add, :none, [a, b], add_sign(node_sign(g, a), node_sign(g, b)))
    end

    # The sum of the nodes `xs`: the terms of parameters alone are one term, the first, and terms that differ by such a factor
    # are one term.
    function add!(g::Graph, xs::Vector{Int})::Int
        low = zero!(g)
        args = Int[]
        for x in xs
            if is_low(g, x)
                low = low_add!(g, low, x)
                continue
            end
            c, y = split_scaled(g, x)
            j = findfirst(a -> split_scaled(g, a)[2] == y, args)
            if isnothing(j)
                push!(args, x)
            else
                c = low_add!(g, split_scaled(g, args[j])[1], c)
                is_exact(g, c, 0) ? deleteat!(args, j) : (args[j] = scaled!(g, c, y))
            end
        end
        isempty(args) && return low
        bare = is_exact(g, low, 0)
        if isone(length(args))
            bare && return args[1]
            f = zeta_factor!(g, low, args[1])
            f > 0 && return f
        end
        bare || pushfirst!(args, low)
        s = node_sign(g, args[1])
        for a in args
            s = add_sign(s, node_sign(g, a))
        end
        return node!(g, :add, :none, args, s)
    end

    # `_math_expint_tail` of `src/special.jl` in the precision in force, by the trapezoidal rule in t with w = exp((π/2)·sinh t).
    function big_tail(u::BigFloat)::BigFloat
        bits = precision(BigFloat)
        h = BigFloat(4) / bits
        s = zero(u)
        for k in -(2 * bits):(2 * bits)
            w = exp(BigFloat(pi) / 2 * sinh(k * h))
            s += exp(-w^2) * atan(w / u) * cosh(k * h) * w
        end
        return BigFloat(pi) * u * h * s + (expint_e1x(u^2) - log1p(4 / u^2)) / 2
    end

    # `_math_besselk_tail` of `src/special.jl` in the precision in force, by the same trapezoidal rule.
    function big_besselk_tail(x::BigFloat)::BigFloat
        l = precision(BigFloat) * log(BigFloat(2))
        h = BigFloat(pi)^2 / (l + x)
        s = BigFloat(1) / 2
        for k in 1:ceil(Int, acosh(1 + l / x) / h)
            c = cosh(k * h)
            s += exp(-x * (c - 1)) / c^2
        end
        return sqrt(x + 1) * h * s
    end

    # ∫₀¹ m(v)/(1 + a·z·asinh z) dv, z = √y·v, with m = -log v or 1, by the trapezoidal rule in t after v = 1/(1 + exp(-π sinh t)).
    function big_lb94(y::BigFloat, a::BigFloat, logarithm::Bool)::BigFloat
        s = BigFloat(0)
        for k in -640:640
            e = exp(-BigFloat(pi) * sinh(BigFloat(k) / 128))
            v = 1 / (1 + e)
            z = sqrt(y) * v
            s += (logarithm ? log1p(e) : BigFloat(1)) * cosh(BigFloat(k) / 128) * e * v^2 / (1 + a * z * asinh(z))
        end
        return s * BigFloat(pi) / 128
    end

    # f(x) in the precision in force; NaN where f has no value at x or no method here. The functions of hints have their
    # closed forms, which 512 bits keep from cancelling.
    function big_call(f::Symbol, x::BigFloat)::BigFloat
        f === :abs && return abs(x)
        f === :number && return x
        f === :exp && return exp(x)
        f === :expm1 && return expm1(x)
        f === :log && return x > 0 ? log(x) : BigFloat(NaN)
        f === :log1p && return x > -1 ? log1p(x) : BigFloat(NaN)
        f === :sin && return sin(x)
        f === :cos && return cos(x)
        f === :tan && return tan(x)
        f === :asin && return abs(x) <= 1 ? asin(x) : BigFloat(NaN)
        f === :acos && return abs(x) <= 1 ? acos(x) : BigFloat(NaN)
        f === :atan && return atan(x)
        f === :sinh && return sinh(x)
        f === :cosh && return cosh(x)
        f === :tanh && return tanh(x)
        f === :asinh && return asinh(x)
        f === :acosh && return x >= 1 ? acosh(x) : BigFloat(NaN)
        f === :atanh && return abs(x) < 1 ? atanh(x) : BigFloat(NaN)
        f === :erf && return erf(x)
        f === :erfc && return erfc(x)
        f === :erfcx && return erfcx(x)
        f === :lambertw && return x >= -exp(BigFloat(-1)) ? lambertw(x) : BigFloat(NaN)
        f === :dilog && return x <= 1 ? dilog(x) : BigFloat(NaN)
        f === :besseli0 && return besseli0(x)
        f === :besseli1 && return besseli1(x)
        x > 0 || return BigFloat(NaN)
        f === :lambertw1p && return 1 + lambertw((x - 1) * exp(BigFloat(-1)))
        f === :lb94_start && return 2 * big_lb94(BigFloat(4), x, false)
        f === :expint_e1 && return expint_e1(x)
        f === :expint_e1x && return expint_e1x(x)
        f === :expint_e2x && return 1 - x * expint_e1x(x)
        f === :expint_e4x && return foldl((g, m) -> (1 - x * g) / m, 1:3; init = expint_e1x(x))
        f === :expint_e72x && return foldl((g, m) -> (1 - x * g) * 2 / m, (1, 3, 5); init = sqrt(BigFloat(pi) / x) * erfcx(sqrt(x)))
        f === :expint_regular && return expint_e1x(x) + exp(x) * log(x)
        f === :besselk_tail && return big_besselk_tail(x)
        f === :expint_tail && return big_tail(x)
        f === :expint_entire && return sqrt(BigFloat(pi)) * exp(x) * erf(sqrt(x)) / sqrt(x)
        f === :besselk0 && return besselk0(x)
        f === :besselk1 && return besselk1(x)
        f === :attenuation_erf_scaled && return 4 * x^2 * big_call(:attenuation_erf, x)
        f === :attenuation_yukawa_scaled && return 4 * x^2 * big_call(:attenuation_yukawa, x)
        f === :attenuation_yukawa && return 1 - 8 * x / 3 * (atan(1 / x) + x / 4 * (1 - (x^2 + 3) * log1p(1 / x^2)))
        r, b = sqrt(BigFloat(pi)) * erf(1 / (2 * x)), exp(-1 / (4 * x^2))
        f === :attenuation_erf && return 1 - 8 * x / 3 * (r + (2 * x - 4 * x^3) * b - 3 * x + 4 * x^3)
        f === :attenuation_j2 && return 1 + 24 * x^2 * ((20 * x^2 - 64 * x^4) * b - 3 - 36 * x^2 + 64 * x^4 + 10 * x * r)
        f === :attenuation_j3 || return BigFloat(NaN)
        p = (-8 * x + 256 * x^3 - 576 * x^5 + 3840 * x^7 - 122880 * x^9) * b + 24 * x^3 * (-35 + 224 * x^2 - 1440 * x^4 + 5120 * x^6)
        return 1 + 8 * x / 7 * (p + 2 * (60 * x^2 - 2) * r)
    end

    # The functions that are positive everywhere, and those that are zero at 0 only and have the sign of x there.
    const POSITIVE_CALLS = (:exp, :cosh, :asinh_ratio, :erfc, :erfcx, :expint_e1, :expint_e1x, :expint_e2x, :expint_e4x, :expint_e72x, :expint_entire, :expint_tail, :besselk_tail, :lambertw1p, :lb94_integral, :lb94_start, :besseli0, :besselk0, :besselk1, :attenuation_erf, :attenuation_yukawa, :attenuation_erf_scaled, :attenuation_yukawa_scaled)
    const ODD_CALLS = (:expm1, :log1p, :atan, :sinh, :tanh, :asinh, :erf, :lambertw, :dilog, :besseli1)

    function call!(g::Graph, f::Symbol, x::Int)::Int
        f === :sqrt && return power!(g, x, 1, 2)
        f === :cbrt && return power!(g, x, 1, 3)
        if is_number(g, x)
            v = big_call(f, g.values[x])
            isfinite(v) && return number!(g, v)
        end
        f === :number && return node!(g, :call, f, [x], node_sign(g, x))
        s = node_sign(g, x)
        if f === :abs
            s >= 1 && return x
            return s <= -1 ? negate!(g, x) : node!(g, :call, :abs, [x], 1)
        end
        if f === :asinh && !is_low(g, x) && has_even_root(g, split_scaled(g, x)[2])
            # asinh(x) = x·h(x²), h(y) = asinh(√y)/√y (`_b88_h`): x·asinh(b·x) is then a function of x², analytic at 0.
            return multiply!(g, x, node!(g, :call, :asinh_ratio, [power!(g, x, 2, 1)], 2))
        end
        n = g.nodes[x]
        if f === :log && n.op === :leaf
            n.name === :_up && return call!(g, f, leaf!(g, :leaf, :_upf, 2, 2))
            n.name === :_um && return call!(g, f, leaf!(g, :leaf, :_umf, 2, 2))
        end
        return node!(g, :call, f, [x], f in POSITIVE_CALLS ? 2 : f in ODD_CALLS ? s : 0)
    end

    # max(a, b) or min(a, b).
    function extreme!(g::Graph, f::Symbol, a::Int, b::Int; from::Int = 0)::Int
        a == b && return a
        if is_number(g, a) && is_number(g, b)
            return (g.values[a] >= g.values[b]) == (f === :max) ? a : b
        end
        sa, sb = node_sign(g, a), node_sign(g, b)
        m = f === :max ? max(sa, sb) : min(sa, sb)
        # One side decides where it has the sign of the result; otherwise both signs must be known.
        decided = f === :max ? m >= 1 : m <= -1
        return node!(g, :call, f, [a, b], decided || !(iszero(sa) || iszero(sb)) ? m : 0; p = from)
    end

    function select!(g::Graph, f::Symbol, a::Int, b::Int, x::Int, y::Int; from::Int = 0)::Int
        f === :> && return select!(g, :<, b, a, x, y; from)
        f === :>= && return select!(g, :<=, b, a, x, y; from)
        x == y && return x
        if is_number(g, a) && is_number(g, b)
            u, v = g.values[a], g.values[b]
            return (f === :< ? u < v : f === :<= ? u <= v : u == v) ? x : y
        end
        merged = from > 0 ? 0 : merge_branches!(g, f, a, b, x, y)
        merged > 0 && return merged
        sx, sy = node_sign(g, x), node_sign(g, y)
        s = sx >= 1 && sy >= 1 ? min(sx, sy) : sx <= -1 && sy <= -1 ? max(sx, sy) : 0
        name = f === :< ? :_math_lt : f === :<= ? :_math_le : :_math_eq
        return node!(g, :select, name, [a, b, x, y], s; p = from)
    end

    # The selection of x or y where both are a coefficient times one factor, one function or one power: the coefficient
    # and the argument are selected and the function is evaluated once. 0 where they are not.
    function merge_branches!(g::Graph, f::Symbol, a::Int, b::Int, x::Int, y::Int)::Int
        cx, fx = split_scaled(g, x)
        cy, fy = split_scaled(g, y)
        core = fx
        if fx != fy
            nx, ny = g.nodes[fx], g.nodes[fy]
            same = nx.op === ny.op && nx.name === ny.name && nx.p == ny.p && nx.q == ny.q && (nx.op === :call || nx.op === :pow) && isone(length(nx.args))
            # Arguments of unlike sign would take the function of the wider domain.
            same && node_sign(g, nx.args[1]) == node_sign(g, ny.args[1]) || return 0
            z = select!(g, f, a, b, nx.args[1], ny.args[1])
            core = nx.op === :call ? call!(g, nx.name, z) : power!(g, z, nx.p, nx.q)
        end
        is_exact(g, core, 1) && return 0
        return multiply!(g, select!(g, f, a, b, cx, cy), core)
    end

    # A node of `op` over the expression args[1], in which the variables `ids` are bound.
    function closed!(g::Graph, op::Symbol, args::Vector{Int}, ids::Vector{Int}, p::Int = 0, q::Int = 0)::Int
        level = 1
        bound = Int[]
        for a in args
            level = max(level, g.nodes[a].level)
            union!(bound, g.nodes[a].bound)
        end
        s = op === :integral && node_sign(g, args[1]) >= 1 ? 1 : 0
        return node!(g, op, :none, args, p, q, level, s, sort!(setdiff!(bound, ids)))
    end

    # --- the inputs of the format -----------------------------------------------------------------------

    # The inputs of `math/FORMAT.md` in terms of the raw inputs, per dimension of space: `@` stands for the suffix
    # of the channel. x and t are square roots of one quantity, so that every power of s, x or t, and with it every
    # function of them, is one of that quantity: an even power has no root, whose series is singular at σ = 0.
    const CHANNEL_FORMULAS = Dict{Int, Dict{Symbol, String}}(
        3 => Dict{Symbol, String}(
            :x => "sqrt(sigma@ * n@^(-8//3))", :s => "x@ / (2 * cbrt(6 * pi^2))", :u => "lapl@ * n@^(-5//3)",
            :q => "u@ / (4 * cbrt(6 * pi^2)^2)", :y => "tau@ * n@^(-5//3)", :ex => "-(3//4) * cbrt(6 / pi) * n@^(4//3)",
            :tau_tf => "(3//10) * cbrt(6 * pi^2)^2 * n@^(5//3)", :tau_w => "sigma@ / (8 * n@)",
            :alpha => "(tau@ - tau_w@) / tau_tf@", :z => "tau_w@ / tau@",
        ),
        2 => Dict{Symbol, String}(
            :x => "sqrt(sigma@ * n@^(-3))", :s => "x@ / (4 * sqrt(pi))", :u => "lapl@ * n@^(-2)", :q => "u@ / (16 * pi)",
            :y => "tau@ * n@^(-2)", :ex => "-8 / (3 * sqrt(pi)) * n@^(3//2)", :tau_tf => "pi * n@^2",
            :tau_w => "sigma@ / (8 * n@)", :alpha => "(tau@ - tau_w@) / tau_tf@", :z => "tau_w@ / tau@",
        ),
        1 => Dict{Symbol, String}(
            :x => "sqrt(sigma@ * n@^(-4))", :u => "lapl@ * n@^(-3)", :y => "tau@ * n@^(-3)", :tau_w => "sigma@ / (8 * n@)",
            :z => "tau_w@ / tau@",
        ),
    )
    const TOTAL_FORMULAS = Dict{Int, Dict{Symbol, String}}(
        3 => Dict{Symbol, String}(
            :rs => "cbrt(3 / (4 * pi)) * n^(-1//3)", :x => "sqrt(sigma * n^(-8//3))", :s => "x / (2 * cbrt(3 * pi^2))",
            :q => "lapl * n^(-5//3) / (4 * cbrt(3 * pi^2)^2)", :phi => "((1 + zeta)^(2//3) + (1 - zeta)^(2//3)) / 2",
            :t => "(pi / 3)^(1//6) / 4 * sqrt(sigma * n^(-7//3) / phi^2)", :tau_w => "sigma / (8 * n)",
            :tau_tf => "(3//10) * cbrt(3 * pi^2)^2 * n^(5//3)",
        ),
        2 => Dict{Symbol, String}(:rs => "n^(-1//2) / sqrt(pi)", :tau_w => "sigma / (8 * n)", :tau_tf => "pi * n^2 / 2"),
        1 => Dict{Symbol, String}(:rs => "1 / (2 * n)", :tau_w => "sigma / (8 * n)"),
    )
    # The raw inputs of one channel of a restricted point.
    const RESTRICTED_FORMULAS = Dict{Symbol, String}(
        :n_a => "n / 2", :n_b => "n / 2", :sigma_a => "sigma / 4", :sigma_b => "sigma / 4", :sigma_ab => "sigma / 4",
        :lapl_a => "lapl / 2", :lapl_b => "lapl / 2", :tau_a => "tau / 2", :tau_b => "tau / 2",
    )
    # The inputs in terms of the arguments of a short frame: n; s2 = s²; s2 and alpha; rs and zeta; and t2 = t².
    const VALUE_FORMULAS = Dict{Int, Dict{Symbol, String}}(
        3 => Dict{Symbol, String}(
            :s => "sqrt(s2)", :x_s => "2 * cbrt(6 * pi^2) * s", :y_s => "(3//10) * cbrt(6 * pi^2)^2 * alpha + x_s^2 / 8",
            :z_s => "x_s^2 / (8 * y_s)", :t => "sqrt(t2)", :n => "3 / (4 * pi * rs^3)",
            :phi => "((1 + zeta)^(2//3) + (1 - zeta)^(2//3)) / 2",
            :n_a => "3 * (1 + zeta) / (8 * pi * rs^3)", :n_b => "3 * (1 - zeta) / (8 * pi * rs^3)",
        ),
        2 => Dict{Symbol, String}(
            :s => "sqrt(s2)", :x_s => "4 * sqrt(pi) * s", :y_s => "pi * alpha + x_s^2 / 8", :z_s => "x_s^2 / (8 * y_s)",
            :n => "1 / (pi * rs^2)", :n_a => "(1 + zeta) / (2 * pi * rs^2)", :n_b => "(1 - zeta) / (2 * pi * rs^2)",
        ),
        1 => Dict{Symbol, String}(:n => "1 / (2 * rs)", :n_a => "(1 + zeta) / (4 * rs)", :n_b => "(1 - zeta) / (4 * rs)"),
    )
    # The signs of the raw inputs after the threshold rules, as in `Node`.
    raw_sign(name::Symbol)::Int = name in (:zeta, :sigma_ab, :lapl, :lapl_s, :lapl_a, :lapl_b, :alpha) ? 0 : 2

    # --- the state of a conversion ------------------------------------------------------------------------

    # One generated function while its expressions are lowered: `kind` is
    #   :channel     the inputs of one channel, names ending in _s
    #   :polarized, :restricted    the inputs of a point; restricted, ζ = 0 and the two channels are equal
    #   :value       the arguments of a short frame; :value_restricted, the same at ζ = 0
    #   :numbers     the raw inputs given as numbers (`result_value`), so that every node is one; for expressions
    #                without inputs too
    struct Context
        kind::Symbol
        names::Dict{Symbol, Int}              # the file's names, lowered
        inputs::Dict{Symbol, Int}             # the inputs, lowered
        bound::Dict{Symbol, Int}              # the bound variables in force
        labels::Dict{Int, Symbol}             # a name for a node: that of the entry it is the value of
        unlimited::Set{Symbol}                # the entries lowered without their limit
    end
    Context(kind::Symbol) = Context(kind, Dict{Symbol, Int}(), Dict{Symbol, Int}(), Dict{Symbol, Int}(), Dict{Int, Symbol}(), Set{Symbol}())
    is_restricted(c::Context)::Bool = c.kind === :restricted || c.kind === :value_restricted
    is_value(c::Context)::Bool = c.kind === :value || c.kind === :value_restricted
    is_point(c::Context)::Bool = c.kind === :polarized || c.kind === :restricted

    # Every file of the tree by its name, the file that defines each functional and variant, what is known of the
    # files converted so far, and the files whose value at given arguments another file uses.
    struct Library
        files::Dict{String, MathFile}
        owner::Dict{String, String}
        infos::Dict{String, Info}
        called::Set{String}
        # The density thresholds of `density_thresholds.txt` by name.
        densities::Dict{String, String}
        # The files without their hints whose form is evaluated at restricted points (`plain_text`), by name.
        plain::Dict{String, MathFile}
    end

    # The state of the conversion of one file.
    struct State
        file::MathFile
        library::Library
        g::Graph
        channel::Context
        constants::Dict{String, String}
        params::Dict{String, String}
        spin::Dict{String, String}
        define::Dict{String, String}
        result::Dict{String, String}
        visible::Set{Symbol}                  # the inputs the file's own expressions see
        constant_names::Dict{Int, Symbol}     # names of numbers
        constant_texts::Dict{Int, String}     # the decimals of numbers given as such
        used_constants::Vector{Int}           # the numbers the functions name
        low_names::Dict{Int, Symbol}          # names of values derived from the parameters
        derived::Vector{Int}                  # those the functions use
        exports::Vector{Symbol}               # the stems of [spin] that the total part uses
        used_components::Vector{Symbol}       # the components the functions refer to
        needs::Base.RefValue{Int}
        joint::Base.RefValue{Bool}            # whether the total part uses an input of a channel besides its density
    end

    function State(file::MathFile, library::Library)
        visible = Set{Symbol}(CheckMath.total_inputs(file.frame, file.dimension))
        union!(visible, CheckMath.channel_inputs(file.frame, file.dimension))
        doc = file.doc
        return State(
            file, library, Graph(), Context(:channel),
            texts(doc, "constants"), texts(doc, "params"), texts(doc, "spin"), texts(doc, "define"), texts(doc, "result"),
            visible, Dict{Int, Symbol}(), Dict{Int, String}(), Int[], Dict{Int, Symbol}(), Int[], Symbol[], Symbol[], Ref(0), Ref(false),
        )
    end

    fail(st::State, msg::String) = throw(NotGenerated(st.file.path, msg))

    # The suffix _s, _a or _b of a name (:none without one), and the name without its last two characters.
    function suffix_of(name::Symbol)::Symbol
        s = String(name)
        return length(s) > 2 && (endswith(s, "_s") || endswith(s, "_a") || endswith(s, "_b")) ? Symbol(s[(end - 1):end]) : :none
    end
    stem_of(name::Symbol)::Symbol = Symbol(chop(String(name); tail = 2))

    # The position of the component `name` in the file, 0 where there is none.
    component(st::State, name::Symbol)::Int = something(findfirst(c -> c.alias === name, st.file.components), 0)

    # --- names ------------------------------------------------------------------------------------------------

    # The node of a string of the file (`own`) or of the tables above.
    function lower_text!(st::State, c::Context, text::String, own::Bool)::Int
        if occursin(CheckMath.DECIMAL, text)
            id = number!(st.g, BigFloat(text))
            iszero(st.g.nodes[id].q) && get!(st.constant_texts, id, text)
            return id
        end
        x = read_tree(text)
        x.kind === :none && return fail(st, concat("`", text, "` does not parse"))
        return lower!(st, c, x, own)
    end

    # The node of the raw input `name`. Its leaf has the input's name where the file's expressions see that input,
    # and one with a leading underscore where they do not and may define the name themselves.
    function raw_input!(st::State, c::Context, name::Symbol)::Int
        is_restricted(c) && name === :zeta && return zero!(st.g)
        c.kind === :restricted && haskey(RESTRICTED_FORMULAS, name) && return lower_text!(st, c, RESTRICTED_FORMULAS[name], false)
        s = String(name)
        if !is_value(c)
            startswith(s, "sigma") && (st.needs[] |= SIGMA)
            startswith(s, "lapl") && (st.needs[] |= LAPL)
            startswith(s, "tau") && (st.needs[] |= TAU)
            c.kind === :polarized && (startswith(s, "sigma_") || startswith(s, "lapl_") || startswith(s, "tau_")) && (st.joint[] = true)
        end
        return leaf!(st.g, :leaf, name === :zeta || name in st.visible ? name : symbol('_', name), 2, raw_sign(name))
    end

    # The node of the input `name` of the format, whatever the file calls its own entries.
    function input!(st::State, c::Context, name::Symbol)::Int
        haskey(c.inputs, name) && return c.inputs[name]
        d = st.file.dimension
        tail = suffix_of(name)
        id = if c.kind === :numbers
            text = number_formula(st, name)
            isempty(text) && return fail(st, concat("no number is given for the input `", name, "`"))
            lower_text!(st, c, text, false)
        elseif is_value(c)
            # In `lda_x` the argument is n itself.
            haskey(VALUE_FORMULAS[d], name) && !(name === :n && st.file.frame === :lda_x) ?
                lower_text!(st, c, VALUE_FORMULAS[d][name], false) : raw_input!(st, c, name)
        elseif tail !== :none && haskey(CHANNEL_FORMULAS[d], stem_of(name))
            lower_text!(st, c, replace(CHANNEL_FORMULAS[d][stem_of(name)], "@" => String(tail)), false)
        elseif tail === :none && haskey(TOTAL_FORMULAS[d], name)
            lower_text!(st, c, TOTAL_FORMULAS[d][name], false)
        else
            raw_input!(st, c, name)
        end
        c.inputs[name] = id
        return id
    end

    # The input `name` in terms of the inputs given as numbers: the raw ones, or the arguments of a short frame; "" for one
    # of those.
    function number_formula(st::State, name::Symbol)::String
        d = st.file.dimension
        st.file.frame === :general || return get(VALUE_FORMULAS[d], name, "")
        tail = suffix_of(name)
        tail === :none && return get(TOTAL_FORMULAS[d], name, "")
        return replace(get(CHANNEL_FORMULAS[d], stem_of(name), ""), "@" => String(tail))
    end

    # The input a name of the file's expressions stands for: in the short exchange and kinetic frames `s` and `alpha`
    # are those of the channel, and in `lda_x` the density is 2n_σ.
    function visible_input!(st::State, c::Context, name::Symbol)::Int
        if c.kind === :channel
            frame = st.file.frame
            (frame === :gga_x || frame === :gga_k || frame === :mgga_x) && (name === :s || name === :alpha) && return input!(st, c, symbol(name, :_s))
            frame === :lda_x && name === :n && return multiply!(st.g, number!(st.g, 2, 1), input!(st, c, :n_s))
        end
        return input!(st, c, name)
    end

    # The number a string of numbers alone stands for.
    function number_value(st::State, text::String)::BigFloat
        id = lower_text!(st, Context(:numbers), text, true)
        is_number(st.g, id) || return fail(st, concat("`", text, "` is not a number that can be formed at conversion"))
        return st.g.values[id]
    end

    # The sign the parameter `name` has in the file, in all its variants and where another file changes it; unknown
    # for one that a caller may set or another file sets to an expression.
    function parameter_sign(st::State, name::String)::Int
        name in top_list(st.file.doc, "external") && return 0
        values = String[st.params[name]]
        for v in st.file.variants
            t = table(st.file.doc, concat("variant.", v))
            haskey(t, name) && push!(values, t[name].text)
        end
        for f in sorted_keys(st.library.files), c in st.library.files[f].components, (k, text) in c.params
            String(k) == name && get(st.library.owner, c.of, "") == st.file.name || continue
            occursin(CheckMath.DECIMAL, text) || return 0
            push!(values, text)
        end
        signs = Int[sign_of(number_value(st, text)) for text in values]
        all(>=(1), signs) && return minimum(signs)
        return all(<=(-1), signs) ? maximum(signs) : 0
    end

    # Names the node `id` after the entry `name`: a value of parameters alone for the whole file, any other in the
    # function that is written. Where the node is a coefficient times a factor, products take the factor, which
    # then has the name between underscores.
    function label!(st::State, c::Context, id::Int, name::Symbol)::Int
        n = st.g.nodes[id]
        if is_low(st.g, id)
            # An entry can depend on parameters alone at ζ = 0 and on the inputs elsewhere, where a local variable has
            # its name: the value in `params` has another one.
            n.op === :param || is_number(st.g, id) || get!(st.low_names, id, symbol('_', name, "_p"))
        elseif n.op !== :leaf
            get!(c.labels, id, name)
            n.op === :scaled && st.g.nodes[n.args[2]].op !== :leaf && get!(c.labels, n.args[2], symbol('_', name, '_'))
        end
        return id
    end

    # The node of the name `name` in the expressions of the file.
    function name!(st::State, c::Context, name::Symbol)::Int
        haskey(c.bound, name) && return c.bound[name]
        haskey(c.names, name) && return c.names[name]
        s = String(name)
        id = if haskey(st.constants, s)
            x = lower_text!(st, c, st.constants[s], true)
            is_number(st.g, x) && get!(st.constant_names, x, name)
            label!(st, c, x, name)
        elseif haskey(st.params, s)
            leaf!(st.g, :param, name, 1, parameter_sign(st, s))
        elseif haskey(st.define, s)
            label!(st, c, entry!(st, c, name, st.define[s]), name)
        elseif (c.kind === :channel || c.kind === :numbers) && haskey(st.spin, s)
            label!(st, c, entry!(st, c, name, st.spin[s]), name)
        elseif suffix_of(name) !== :none && !(name in st.visible)
            channel_value!(st, c, name)
        elseif component(st, name) > 0
            component_particle!(st, c, name)
        else
            visible_input!(st, c, name)
        end
        c.names[name] = id
        return id
    end

    # The entry `name` with the expression `text`; with a limit, the series on its side of the switch and the
    # expression elsewhere, evaluated on the other side with the variable held at the switch.
    function entry!(st::State, c::Context, name::Symbol, text::String)::Int
        (haskey(st.file.limits, name) && !(name in c.unlimited)) || return lower_text!(st, c, text, true)
        l = st.file.limits[name]
        v = name!(st, c, l.variable)
        a = lower_text!(st, c, l.switch, true)
        inner = Context(c.kind)
        merge!(inner.inputs, c.inputs)
        merge!(inner.bound, c.bound)
        c.kind === :numbers && merge!(inner.names, given_names(st, c))
        union!(inner.unlimited, c.unlimited)
        push!(inner.unlimited, name)
        inner.names[l.variable] = extreme!(st.g, l.above ? :min : :max, v, a; l.from)
        outside = lower_text!(st, inner, text, true)
        series = lower_text!(st, c, l.series, true)
        return select!(st.g, l.above ? :> : :<, v, a, series, outside; l.from)
    end

    # `name` = <stem>_a or <stem>_b of an entry <stem>_s of [spin] or of a component's channel value, or that value
    # itself in a channel.
    function channel_value!(st::State, c::Context, name::Symbol)::Int
        stem, tail = stem_of(name), suffix_of(name)
        c.kind === :numbers && return channel_number!(st, c, stem, tail)
        if c.kind === :channel
            k = component(st, stem)
            (tail === :_s && k > 0) || return fail(st, concat("undefined name `", name, "`"))
            isempty(st.file.components[k].inputs) || return fail(st, "the channel value of a component with replaced inputs is not generated")
            need_component!(st, c, k)
            args = has_opposite(st.file.components[k]) ? [same_spin!(st, stem)] : Int[]
            return node!(st.g, :channel, stem, args, 0; least = 2)
        end
        is_point(c) || return fail(st, concat("`", name, "` is used where no channel is known"))
        inner = name!(st, st.channel, symbol(stem, :_s))
        is_low(st.g, inner) && return inner
        stem in st.exports || push!(st.exports, stem)
        b = tail === :_b && c.kind === :polarized
        c.kind === :polarized && (st.joint[] = true)
        return leaf!(st.g, :leaf, symbol(stem, b ? :_b : :_a), 2, node_sign(st.g, inner); p = b ? 2 : 1)
    end

    # The names of `c` that hold given numbers: the parameters and the components.
    function given_names(st::State, c::Context)::Dict{Symbol, Int}
        given(name::Symbol) = haskey(st.params, String(name)) || component(st, name) > 0 || (suffix_of(name) !== :none && component(st, stem_of(name)) > 0)
        return Dict{Symbol, Int}(k => i for (k, i) in c.names if given(k))
    end
    # The number of the entry <stem>_s of [spin] for the channel `tail`.
    function channel_number!(st::State, c::Context, stem::Symbol, tail::Symbol)::Int
        entry = symbol(stem, :_s)
        (tail !== :_s && haskey(st.spin, String(entry))) || return fail(st, concat("undefined name `", stem, tail, "`"))
        inner = Context(:numbers)
        for (from, to) in ((c.inputs, inner.inputs), (given_names(st, c), inner.names)), (k, i) in from
            param = haskey(st.params, String(k))
            # What is given for a channel under _s belongs to the entries of one channel, not to `tail`.
            param || suffix_of(k) !== :_s || continue
            renamed = !param && suffix_of(k) === tail
            to[renamed ? symbol(stem_of(k), :_s) : k] = i
        end
        return name!(st, inner, entry)
    end

    # --- components --------------------------------------------------------------------------------------------

    has_opposite(k::Component)::Bool = k.of in OPPOSITE_KERNELS && isempty(k.params) && isempty(k.inputs)

    # The energy per particle of the component `name` in the gas of one spin, formed once in the function of the channel:
    # its channel energy and the opposite-spin part of the total both use it.
    same_spin!(st::State, name::Symbol)::Int = node!(st.g, :same, name, [input!(st, st.channel, :n_s)], 0; least = 2)
    # The same as the total part reads it from the channel α or β.
    function same_spin_of!(st::State, name::Symbol, tail::Symbol)::Int
        stem = symbol(:_same_, name)
        st.channel.names[symbol(stem, :_s)] = same_spin!(st, name)
        stem in st.exports || push!(st.exports, stem)
        return leaf!(st.g, :leaf, symbol(stem, tail), 2, 0; p = tail === :_b ? 2 : 1)
    end

    # The constructor of the hand-written functional that serves as the component, "" for one from its math file: a
    # component whose parameters are changed, that is called with arguments, or whose energy in the gas of one channel
    # is used (a hand-written functional raises the empty channel to the density threshold, which is not ζ = 1), unless
    # it is a correlation of the uniform gas, which can be called and has its own form for one channel. One of
    # `TERM_KERNELS` serves only in a sum, which a term `rvv10` rules out (`is_sum`).
    function kernel_of(f::MathFile, k::Component)::String
        haskey(KERNELS, k.of) && isempty(k.params) || return ""
        k.of in ZETA_KERNELS && return KERNELS[k.of][1]
        is_term = f.frame === :mix && get(texts(f.doc, "nonlocal"), "kind", "vv10") == "vv10"
        k.of in TERM_KERNELS && !is_term && return ""
        return any(e -> has_call(e, k.alias) || has_channel(e, k.alias), all_texts(f)) ? "" : KERNELS[k.of][1]
    end

    function component_info(st::State, k::Component)::Info
        isempty(kernel_of(st.file, k)) || return Info(KERNELS[k.of][2], :functional, k.of in ZETA_KERNELS)
        haskey(st.library.owner, k.of) || return fail(st, concat("the component `", k.of, "` has no math file, and no hand-written functional serves here"))
        file = st.library.owner[k.of]
        haskey(st.library.infos, file) || return fail(st, concat("the component `", k.of, "` is not generated"))
        info = st.library.infos[file]
        info.form === :potential && return fail(st, concat("the component `", k.of, "` is a potential"))
        return info
    end

    # Whether the inputs of a component include the raw input `raw`.
    function takes(info::Info, raw::Symbol)::Bool
        s = String(raw)
        startswith(s, "sigma") && return has_input(info.needs, SIGMA)
        startswith(s, "lapl") && return has_input(info.needs, LAPL)
        startswith(s, "tau") && return has_input(info.needs, TAU)
        return true
    end

    # Records what the component k needs of the point; returns its `Info`.
    function need_component!(st::State, c::Context, k::Int)::Info
        comp = st.file.components[k]
        info = component_info(st, comp)
        for raw in CheckMath.RAW_INPUTS
            (startswith(String(raw), "n_") || !takes(info, raw) || any(e -> e[1] === raw, comp.inputs)) && continue
            st.needs[] |= startswith(String(raw), "sigma") ? SIGMA : startswith(String(raw), "lapl") ? LAPL : TAU
        end
        c.kind === :polarized && !info.reduced && (st.joint[] = true)
        return info
    end

    # The energy per particle of a component at the inputs of the function, replaced where the file says so.
    function component_particle!(st::State, c::Context, name::Symbol)::Int
        k = component(st, name)
        comp = st.file.components[k]
        component_info(st, comp)
        if is_value(c)
            # At the arguments of a short frame: the component called with them.
            args = [input!(st, c, :rs), input!(st, c, :zeta)]
            isempty(kernel_of(st.file, comp)) && st.library.files[st.library.owner[comp.of]].frame === :gga_c && push!(args, input!(st, c, :t))
            return component_value!(st, c, name, args)
        end
        is_point(c) || return fail(st, concat("the energy of the component `", name, "` is used where no point is known"))
        info = need_component!(st, c, k)
        args = Int[]
        if !isempty(comp.inputs)
            c.kind === :polarized && (st.joint[] = true)
            raws = c.kind === :polarized ? collect(Symbol, CheckMath.RAW_INPUTS) : [:n_a, :sigma_a, :sigma_ab, :lapl_a, :tau_a]
            for raw in raws
                i = findfirst(e -> e[1] === raw, comp.inputs)
                if !takes(info, raw)
                    push!(args, leaf!(st.g, :leaf, :nothing, 2, 0))
                elseif isnothing(i)
                    push!(args, input!(st, c, raw))
                else
                    push!(args, lower_text!(st, c, comp.inputs[i][2], true))
                end
            end
        end
        return node!(st.g, :particle, name, args, 0; least = 2)
    end
    # The energy per volume of the component `name`.
    function component_energy!(st::State, c::Context, name::Symbol)::Int
        x = component_particle!(st, c, name)
        n = st.g.nodes[x]
        n.op === :particle && isempty(n.args) && return node!(st.g, :energy, name, Int[], 0; least = 2)
        return multiply!(st.g, input!(st, c, :n), x)
    end

    # The component `name` called with the arguments of its frame.
    function component_value!(st::State, c::Context, name::Symbol, args::Vector{Int})::Int
        k = component(st, name)
        comp = st.file.components[k]
        if c.kind === :numbers
            # The number that stands for the component, made to depend on ζ.
            haskey(c.names, name) || return fail(st, concat("no number is given for the component `", name, "`"))
            # An enhancement factor is positive, and a formula may take its root.
            owner = get(st.library.owner, comp.of, "")
            !isempty(owner) && st.library.files[owner].frame in (:gga_x, :gga_k, :mgga_x) && return negate!(st.g, c.names[name])
            length(args) < 2 && return c.names[name]
            return multiply!(st.g, c.names[name], add!(st.g, [one!(st.g), multiply!(st.g, number!(st.g, -1, 2), args[2])]))
        end
        isempty(comp.inputs) || return fail(st, "a component with replaced inputs cannot be called")
        component_info(st, comp)
        frame = isempty(kernel_of(st.file, comp)) ? st.library.files[st.library.owner[comp.of]].frame : :lda_c
        frame === :general && length(args) == 2 && (frame = :lda_c)
        wanted = frame in (:lda_x, :gga_x, :gga_k) ? 1 : frame in (:lda_c, :mgga_x) ? 2 : frame === :gga_c ? 3 : 0
        length(args) == wanted || return fail(st, concat("the component `", name, "` cannot be called with ", length(args), " arguments"))
        out = if frame === :lda_x
            [args[1]]
        elseif frame === :gga_x || frame === :gga_k
            [power!(st.g, args[1], 2, 1)]
        elseif frame === :mgga_x
            [power!(st.g, args[1], 2, 1), args[2]]
        elseif frame === :lda_c
            [args[1], zeta_argument!(st, c, args[2])]
        else
            [args[1], zeta_argument!(st, c, args[2]), power!(st.g, args[3], 2, 1)]
        end
        return node!(st.g, :value, name, out, 0; least = 2)
    end

    # The argument ζ of a call: the function's own ζ with its factors 1 ± ζ, or the factors formed from another value.
    function zeta_argument!(st::State, c::Context, x::Int)::Int
        n = st.g.nodes[x]
        own = is_restricted(c) ? is_exact(st.g, x, 0) : c.kind !== :channel && n.op === :leaf && n.name === :zeta
        own && return leaf!(st.g, :leaf, :_z, 2, 0)
        return node!(st.g, :call, :zeta_of, [x, leaf!(st.g, :leaf, :_eps, 2, 2)], 0)
    end

    # The component c where x is n * c - c_a - c_b and c has a form of that without cancellation, else :none.
    function opposite_component(st::State, c::Context, x::Tree)::Symbol
        is_point(c) && is_call(x, :-, 2) || return :none
        y, eb = x.args[1], x.args[2]
        is_call(y, :-, 2) || return :none
        p, ea = y.args[1], y.args[2]
        is_call(p, :*, 2) && all(t -> t.kind === :name, p.args) && ea.kind === :name && eb.kind === :name || return :none
        a, b = p.args[1].name, p.args[2].name
        name = a === :n ? b : b === :n ? a : :none
        (ea.name === symbol(name, :_a) && eb.name === symbol(name, :_b)) || return :none
        k = component(st, name)
        iszero(k) && return :none
        return has_opposite(st.file.components[k]) ? name : :none
    end
    # The component c where x is c - min(c_a / n_a, c_b / n_b), the energy per particle less that of the larger channel, and c has
    # a form of that without cancellation, else :none.
    function major_component(st::State, c::Context, x::Tree)::Symbol
        is_call(x, :-, 2) && x.args[1].kind === :name || return :none
        name = one_channel(st, c, x.args[2], :min)
        return name === x.args[1].name ? name : :none
    end
    # The component c of `MAJOR_KERNELS` where x is f(c_a / n_a, c_b / n_b), the energy per particle of one channel alone, else :none: the
    # larger channel for f = min, the smaller one for f = max, as |c| of the fully polarized gas grows with the density.
    function one_channel(st::State, c::Context, x::Tree, f::Symbol)::Symbol
        is_point(c) && is_call(x, f, 2) && is_call(x.args[1], :/, 2) && x.args[1].args[1].kind === :name || return :none
        tree = String(x.args[1].args[1].name)
        endswith(tree, "_a") || return :none
        name = Symbol(chop(tree; tail = 2))
        for (q, tail) in zip(x.args, (:_a, :_b))
            is_call(q, :/, 2) && all(t -> t.kind === :name, q.args) || return :none
            q.args[1].name === symbol(name, tail) && q.args[2].name === symbol(:n, tail) || return :none
        end
        k = component(st, name)
        iszero(k) && return :none
        return has_opposite(st.file.components[k]) && st.file.components[k].of in MAJOR_KERNELS ? name : :none
    end

    # --- expressions ------------------------------------------------------------------------------------------------

    # The node of the expression tree `x`, which has passed the checker: `own` for an expression of the file, false
    # for one of the input tables, whose names are inputs.
    function lower!(st::State, c::Context, x::Tree, own::Bool)::Int
        if x.kind === :integer
            return number!(st.g, BigFloat(x.text))
        elseif x.kind === :name
            x.name === :pi && return number!(st.g, BigFloat(pi))
            return own ? name!(st, c, x.name) : input!(st, c, x.name)
        elseif x.kind !== :call
            return fail(st, "an expression holds a node the converter does not know")
        end
        f = x.name
        g = st.g
        if f === :+
            return add!(g, arguments!(st, c, x, own, 1))
        elseif f === :-
            return difference!(st, c, x, own)
        elseif f === :*
            args = arguments!(st, c, x, own, 1)
            p = args[1]
            for i in 2:length(args)
                p = multiply!(g, p, args[i])
            end
            return p
        elseif f === :/ || f === :(//)
            a, b = lower!(st, c, x.args[1], own), lower!(st, c, x.args[2], own)
            is_exact(g, b, 0) && return fail(st, "an expression divides by zero")
            return divide!(g, a, b)
        elseif f === :^
            return general_power!(g, lower!(st, c, x.args[1], own), lower!(st, c, x.args[2], own))
        elseif f === :ifelse
            t = x.args[1]
            t.kind === :call && length(t.args) == 2 || return fail(st, "the condition of `ifelse` is not a comparison")
            u, v = lower!(st, c, t.args[1], own), lower!(st, c, t.args[2], own)
            return select!(g, t.name, u, v, lower!(st, c, x.args[2], own), lower!(st, c, x.args[3], own))
        elseif f === :min || f === :max
            o = own ? one_channel(st, c, x, f) : :none
            if o !== :none
                # The energies of the channels before the density threshold, as `_component_major_difference` takes them: with it the
                # larger channel's adds up to c.
                need_component!(st, c, component(st, o))
                a, b = lower!(st, c, x.args[1].args[2], own), lower!(st, c, x.args[2].args[2], own)
                ea, eb = same_spin_of!(st, o, :_a), same_spin_of!(st, o, c.kind === :polarized ? :_b : :_a)
                return f === :min ? select!(g, :<, a, b, eb, ea) : select!(g, :<, a, b, ea, eb)
            end
            return extreme!(g, f, lower!(st, c, x.args[1], own), lower!(st, c, x.args[2], own))
        elseif f === :poly
            return polynomial!(st, c, x, own)
        elseif f === :poly2 || f === :legendre || f === :legendre2
            args = Int[]
            for i in 1:(length(x.args) - 1)
                push!(args, lower!(st, c, x.args[i], own))
            end
            push!(args, array!(st, x.args[end]))
            return node!(g, f, :none, args, 0)
        elseif f === :sum
            return sum!(st, c, x, own)
        elseif f === :root || f === :integral
            return implicit!(st, c, x, own, f)
        elseif f === :lb94_integral
            return lb94_integral!(g, arguments!(st, c, x, own, 1))
        elseif f in HINT_CALLS
            return call!(g, f, lower!(st, c, x.args[1], own))
        elseif component(st, f) > 0
            return component_value!(st, c, f, arguments!(st, c, x, own, 1))
        end
        return call!(g, f, lower!(st, c, x.args[1], own))
    end

    # J(y) of `_math_lb94_integral` in `src/special.jl`: its arguments are y, a and the value at the switch, which follows from a.
    function lb94_integral!(g::Graph, args::Vector{Int})::Int
        if is_number(g, args[1]) && is_number(g, args[2])
            return number!(g, big_lb94(g.values[args[1]], g.values[args[2]], true))
        end
        return node!(g, :call, :lb94_integral, args, 2)
    end

    function arguments!(st::State, c::Context, x::Tree, own::Bool, from::Int)::Vector{Int}
        out = Int[]
        for i in from:length(x.args)
            push!(out, lower!(st, c, x.args[i], own))
        end
        return out
    end

    function difference!(st::State, c::Context, x::Tree, own::Bool)::Int
        isone(length(x.args)) && return negate!(st.g, lower!(st, c, x.args[1], own))
        o = own ? opposite_component(st, c, x) : :none
        op = o === :none ? :major : :opposite
        own && o === :none && (o = major_component(st, c, x))
        if o !== :none
            need_component!(st, c, component(st, o))
            c.kind === :polarized && (st.joint[] = true)
            b = c.kind === :polarized ? :_b : :_a
            return node!(st.g, op, o, [same_spin_of!(st, o, :_a), same_spin_of!(st, o, b)], 0; least = 2)
        end
        a = lower!(st, c, x.args[1], own)
        return add!(st.g, [a, negate!(st.g, lower!(st, c, x.args[2], own))])
    end

    is_array(st::State, x::Tree)::Bool = x.kind === :name && haskey(table(st.file.doc, "params.arrays"), String(x.name))
    array!(st::State, x::Tree)::Int = x.kind === :name ? leaf!(st.g, :array, x.name, 1, 0) : fail(st, "an array function takes the name of an array")

    function polynomial!(st::State, c::Context, x::Tree, own::Bool)::Int
        v = lower!(st, c, x.args[1], own)
        is_list = length(x.args) == 2 && is_array(st, x.args[2])
        is_list && c.kind !== :numbers && return node!(st.g, :poly, :none, [v, array!(st, x.args[2])], 0)
        cs = is_list ? array_numbers(st, x.args[2].name) : arguments!(st, c, x, own, 2)
        if is_number(st.g, v) || length(cs) <= 2
            # Horner's rule on the graph.
            p = cs[end]
            for i in (length(cs) - 1):-1:1
                p = add!(st.g, [cs[i], multiply!(st.g, v, p)])
            end
            return p
        end
        signs = Int[node_sign(st.g, i) for i in cs]
        s = node_sign(st.g, v) >= 1 && all(>=(1), signs) ? signs[1] : 0
        return node!(st.g, :horner, :none, appended([v], cs), s)
    end

    # The elements of the one-dimensional array `name` of the file as numbers.
    array_numbers(st::State, name::Symbol)::Vector{Int} =
        Int[number!(st.g, number_value(st, text)) for text in table(st.file.doc, "params.arrays")[String(name)].list]

    # The lists of the one-dimensional array `name` in the file and its variants.
    function array_lists(f::MathFile, name::String)::Vector{Vector{String}}
        lists = Vector{String}[table(f.doc, "params.arrays")[name].list]
        for v in f.variants
            t = table(f.doc, concat("variant.", v))
            haskey(t, name) && push!(lists, t[name].list)
        end
        return lists
    end

    # Whether the array `name` holds integers from 0 to 64 in the file and every variant and is used as an exponent
    # only.
    function is_exponent_array(st::State, name::Symbol)::Bool
        for l in array_lists(st.file, String(name)), text in l
            v = number_value(st, text)
            isinteger(v) && 0 <= v <= 64 || return false
        end
        return all(e -> occursin(CheckMath.DECIMAL, e) || exponent_only(read_tree(e), name, false), all_texts(st.file))
    end
    # Whether the exponent array `name` has the same numbers in every variant and for every caller.
    is_fixed_exponents(st::State, name::Symbol)::Bool =
        is_exponent_array(st, name) && allequal(array_lists(st.file, String(name))) && !(String(name) in top_list(st.file.doc, "external"))
    # Whether `name` occurs in `x` only as the exponent of `^` or in the list of arrays of a `sum`, or not at all.
    function exponent_only(x::Tree, name::Symbol, allowed::Bool)::Bool
        x.kind === :name && x.name === name && return allowed
        for i in eachindex(x.args)
            exponent_only(x.args[i], name, (x.name === :^ && i == 2) || (x.name === :sum && i >= 2)) || return false
        end
        return true
    end

    function sum!(st::State, c::Context, x::Tree, own::Bool)::Int
        outer = copy(c.bound)
        c.kind === :numbers && return sum_number!(st, c, x, own, outer)
        ids = Int[]
        args = Int[]
        for i in 2:length(x.args)
            x.args[i].kind === :name || return fail(st, "`sum` takes the names of arrays")
            name = x.args[i].name
            id = bound!(st.g, name, 0, is_exponent_array(st, name) ? 1 : 2)
            push!(ids, id)
            push!(args, array!(st, x.args[i]))
            c.bound[name] = id
        end
        inner = lower!(st, c, x.args[1], own)
        empty!(c.bound)
        merge!(c.bound, outer)
        return closed!(st.g, :sum, appended([inner], args), ids)
    end

    function sum_number!(st::State, c::Context, x::Tree, own::Bool, outer::Dict{Symbol, Int})::Int
        names = Symbol[a.name for a in x.args[2:end]]
        lists = Vector{Int}[array_numbers(st, a) for a in names]
        terms = Int[]
        for k in eachindex(lists[1])
            for (a, l) in zip(names, lists)
                c.bound[a] = l[k]
            end
            push!(terms, lower!(st, c, x.args[1], own))
        end
        empty!(c.bound)
        merge!(c.bound, outer)
        return add!(st.g, terms)
    end

    function end_point!(st::State, c::Context, x::Tree, own::Bool)::Int
        x.kind === :name && x.name === :inf && return leaf!(st.g, :param, :_inf, 1, 2)
        is_call(x, :-, 1) && x.args[1].kind === :name && x.args[1].name === :inf && return leaf!(st.g, :param, :_minus_inf, 1, -2)
        return lower!(st, c, x, own)
    end

    # The zero of `root` in numbers, by bisection to the precision in force. An infinite end is replaced as in
    # `_math_root_value`; an end where the expression has no value has the sign opposite to that of the other.
    function root_number!(st::State, c::Context, x::Tree, own::Bool, lo::Int, hi::Int)::Int
        g, v = st.g, x.args[1].name
        x.args[1].kind === :name || return fail(st, "the first argument of `root` is a name")
        function h(y::BigFloat)::BigFloat
            c.bound[v] = number!(g, y)
            i = lower!(st, c, x.args[4], own)
            return is_number(g, i) ? g.values[i] : BigFloat(NaN)
        end
        a = is_number(g, lo) ? g.values[lo] : is_number(g, hi) ? g.values[hi] - 1 : BigFloat(-1)
        b = is_number(g, hi) ? g.values[hi] : a + 1
        ha, hb = h(a), h(b)
        while sign(ha) == sign(hb) && b - a < BigFloat(2)^64
            w = 2 * (b - a)
            is_number(g, hi) || (b = a + w; hb = h(b))
            is_number(g, lo) || (a = b - w; ha = h(a))
            is_number(g, hi) && is_number(g, lo) && return fail(st, "`root` has no sign change")
        end
        s = isnan(hb) ? -sign(ha) : sign(hb)
        iszero(ha) && (b = a)
        iszero(hb) && (a = b)
        while b - a > 8 * eps(BigFloat) * max(abs(a), abs(b))
            y = (a + b) / 2
            hy = h(y)
            iszero(hy) && (a = b = y; break)
            sign(hy) == s ? (b = y) : (a = y)
        end
        delete!(c.bound, v)
        return number!(g, (a + b) / 2)
    end

    # An `integral` in numbers: the trapezoidal rule in t after v = lo + (hi - lo)/(1 + exp(-π sinh t)), or
    # v = lo + exp(π/2 sinh t) up to an infinite end, whose integrand must fall off at least exponentially. The step is
    # halved until the value stands to 1e-18, enough for the comparisons of the tests.
    function integral_number!(st::State, c::Context, x::Tree, own::Bool, lo::Int, hi::Int)::Int
        g, v = st.g, x.args[1].name
        is_number(g, lo) || return fail(st, "`integral` in numbers has a finite lower end")
        a, finite = g.values[lo], is_number(g, hi)
        finite || g.nodes[hi].name === :_inf || return fail(st, "`integral` in numbers has an upper end that is a number or inf")
        width = finite ? g.values[hi] - a : BigFloat(1)
        function h(t::BigFloat)::BigFloat
            s, w = BigFloat(pi) / 2 * sinh(t), BigFloat(pi) / 2 * cosh(t)
            q = finite ? 1 / (1 + exp(-2 * s)) : exp(s)
            c.bound[v] = number!(g, a + width * q)
            i = lower!(st, c, x.args[4], own)
            is_number(g, i) || return BigFloat(NaN)
            return g.values[i] * width * w * (finite ? 2 * q * (1 - q) : q)
        end
        n, top = 8, finite ? BigFloat(5) : BigFloat(5) / 2
        total, old = BigFloat(0), BigFloat(NaN)
        while !(abs(total - old) <= BigFloat(10)^(-18) * abs(total)) && n <= 1024
            old, total = total, BigFloat(0)
            for k in (-5 * n):Int(top * n)
                total += h(BigFloat(k) / n) / n
            end
            n *= 2
        end
        delete!(c.bound, v)
        return number!(g, total)
    end

    function implicit!(st::State, c::Context, x::Tree, own::Bool, f::Symbol)::Int
        lo, hi = end_point!(st, c, x.args[2], own), end_point!(st, c, x.args[3], own)
        c.kind === :numbers && f === :root && return root_number!(st, c, x, own, lo, hi)
        c.kind === :numbers && return integral_number!(st, c, x, own, lo, hi)
        sl, sh = node_sign(st.g, lo), node_sign(st.g, hi)
        # The points of an integral lie inside the interval; the zero of `root` may lie at an end.
        s = sl >= 1 ? (f === :integral ? 2 : sl) : sh <= -1 ? -1 : 0
        v = x.args[1].name
        x.args[1].kind === :name || return fail(st, concat("the first argument of `", f, "` is a name"))
        id = bound!(st.g, v, s, 0)
        c.bound[v] = id
        inner = lower!(st, c, x.args[4], own)
        delete!(c.bound, v)
        length(x.args) == 7 || return closed!(st.g, f, [inner, lo, hi, id], [id])
        # A root with a start value: its fifth argument, and the step counts in p (Float64) and q (Float32).
        return closed!(st.g, f, [inner, lo, hi, id, lower!(st, c, x.args[5], own)], [id], parse(Int, x.args[6].text), parse(Int, x.args[7].text))
    end

    include("emit.jl")

    @strict_policy (:typestable, :noboxing)

end

abspath(PROGRAM_FILE) == @__FILE__() && exit(ConvertMath.main(copy(ARGS)))
