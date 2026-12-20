# Restricted reader for pickle protocol 2 as written by torch.save. Only the opcodes
# and globals listed below are accepted; nothing is ever executed. The result is a
# flat tree of nodes that refer to each other by index.

@enum PickleKind::UInt8 PK_NONE PK_BOOL PK_INT PK_FLOAT PK_STR PK_BYTES PK_TUPLE PK_LIST PK_DICT PK_GLOBAL PK_CALL PK_PERSID

# `int` holds PK_INT values and PK_BOOL (0 or 1); `float` holds PK_FLOAT; `str` holds
# PK_STR, PK_GLOBAL ("module.name") and the bytes of PK_BYTES. `items` holds node
# indices: elements of PK_TUPLE/PK_LIST, k1, v1, k2, v2, ... of PK_DICT,
# [callable, args] (plus the BUILD state as a third item) of PK_CALL, and
# [persistent-id tuple] of PK_PERSID.
struct PickleNode
    kind::PickleKind
    int::Int64
    float::Float64
    str::String
    items::Vector{Int32}
end

PickleNode(kind::PickleKind; int::Integer = 0, float::Real = 0.0, str::AbstractString = "", items::AbstractVector{Int32} = Int32[]) =
    PickleNode(kind, Int64(int), Float64(float), String(str), Vector{Int32}(items))

struct PickleTree
    nodes::Vector{PickleNode}
    root::Int32
end

const ALLOWED_GLOBALS = Set{String}(
    [
        "__builtin__.set", "_codecs.encode", "collections.OrderedDict",
        "e3nn.math._normalize_activation.normalize2mom", "e3nn.nn._activation.Activation",
        "e3nn.nn._fc.FullyConnectedNet", "e3nn.nn._fc._Layer", "e3nn.o3._irreps.Irrep",
        "e3nn.o3._irreps.Irreps", "e3nn.o3._irreps._MulIr", "e3nn.o3._linear.Instruction",
        "e3nn.o3._linear.Linear", "e3nn.o3._spherical_harmonics.SphericalHarmonics",
        "e3nn.o3._tensor_product._instruction.Instruction",
        "e3nn.o3._tensor_product._sub.FullyConnectedTensorProduct",
        "e3nn.o3._tensor_product._tensor_product.TensorProduct",
        "mace.modules.blocks.AtomicEnergiesBlock", "mace.modules.blocks.EquivariantProductBasisBlock",
        "mace.modules.blocks.LinearNodeEmbeddingBlock", "mace.modules.blocks.LinearReadoutBlock",
        "mace.modules.blocks.NonLinearReadoutBlock", "mace.modules.blocks.RadialEmbeddingBlock",
        "mace.modules.blocks.RealAgnosticDensityInteractionBlock",
        "mace.modules.blocks.RealAgnosticDensityResidualInteractionBlock",
        "mace.modules.blocks.ScaleShiftBlock", "mace.modules.irreps_tools.reshape_irreps",
        "mace.modules.models.ScaleShiftMACE", "mace.modules.radial.AgnesiTransform",
        "mace.modules.radial.BesselBasis", "mace.modules.radial.PolynomialCutoff",
        "mace.modules.radial.ZBLBasis", "mace.modules.symmetric_contraction.Contraction",
        "mace.modules.symmetric_contraction.SymmetricContraction", "torch.DoubleStorage",
        "torch.LongStorage", "torch._utils._rebuild_parameter", "torch._utils._rebuild_tensor_v2",
        "torch.fx._symbolic_trace.Tracer", "torch.fx.graph_module.reduce_graph_module",
        "torch.nn.functional.silu", "torch.nn.modules.container.ModuleList",
        "torch.nn.modules.container.ParameterList",
    ]
)

# Opcodes this reader accepts (31 in total).
const OP_PROTO = 0x80
const OP_GLOBAL = UInt8('c')
const OP_BINPUT = UInt8('q')
const OP_LONG_BINPUT = UInt8('r')
const OP_BINGET = UInt8('h')
const OP_LONG_BINGET = UInt8('j')
const OP_BININT = UInt8('J')
const OP_BININT1 = UInt8('K')
const OP_BININT2 = UInt8('M')
const OP_BINFLOAT = UInt8('G')
const OP_BINUNICODE = UInt8('X')
const OP_MARK = UInt8('(')
const OP_EMPTY_TUPLE = UInt8(')')
const OP_TUPLE = UInt8('t')
const OP_TUPLE1 = 0x85
const OP_TUPLE2 = 0x86
const OP_TUPLE3 = 0x87
const OP_EMPTY_LIST = UInt8(']')
const OP_APPEND = UInt8('a')
const OP_APPENDS = UInt8('e')
const OP_EMPTY_DICT = UInt8('}')
const OP_SETITEM = UInt8('s')
const OP_SETITEMS = UInt8('u')
const OP_NONE = UInt8('N')
const OP_NEWTRUE = 0x88
const OP_NEWFALSE = 0x89
const OP_REDUCE = UInt8('R')
const OP_NEWOBJ = 0x81
const OP_BUILD = UInt8('b')
const OP_BINPERSID = UInt8('Q')
const OP_STOP = UInt8('.')

# The byte of `data` at index `pos`.
function byte_at(data::AbstractVector{UInt8}, pos::Int)
    pos <= lastindex(data) || error("unpickle: unexpected end of data")
    return data[pos]
end

# The unsigned little-endian integer of type `T` at index `pos` of `data`.
function le_at(data::AbstractVector{UInt8}, pos::Int, ::Type{T}) where {T <: Unsigned}
    pos + sizeof(T) - 1 <= lastindex(data) || error("unpickle: unexpected end of data")
    x = zero(T)
    for k in 0:(sizeof(T) - 1)
        x |= T(data[pos + k]) << (8k)
    end
    return x
end

# The `n` bytes of `data` from index `pos` as a string.
function string_at(data::AbstractVector{UInt8}, pos::Int, n::Integer)
    (n >= 0 && pos + n - 1 <= lastindex(data)) || error("unpickle: unexpected end of data")
    return String(data[pos:(pos + n - 1)])
end

# The text of `data` from index `pos` up to the next newline, without it, as written by GLOBAL.
function line_at(data::AbstractVector{UInt8}, pos::Int)
    stop = findnext(==(UInt8('\n')), data, pos)
    isnothing(stop) && error("unpickle: unexpected end of data")
    return String(data[pos:(stop - 1)])
end

# Throws unless the stack holds a value an opcode at byte `at` may consume: a MARK must stay below
# every value an opcode consumes.
function check_pop(stack::Vector{Int32}, marks::Vector{Int}, at::Int)
    isempty(stack) && error(lazy"unpickle: stack underflow at byte $at")
    (isempty(marks) || length(stack) > marks[end]) || error(lazy"unpickle: stack underflow at byte $at")
    return nothing
end

function opcode_name(op::UInt8)
    op == OP_SETITEM && return "SETITEM"
    op == OP_SETITEMS && return "SETITEMS"
    op == OP_APPEND && return "APPEND"
    op == OP_APPENDS && return "APPENDS"
    return "BUILD"
end

# Confirms `nodes[idx]` has kind `kind` for opcode `op` at byte `at`.
function require_kind(nodes::Vector{PickleNode}, idx::Int32, kind::PickleKind, what::String, op::UInt8, at::Int)
    nodes[idx].kind == kind || error(lazy"unpickle: $(opcode_name(op)) at byte $at requires a $what target")
    return nothing
end

# The node that REDUCE or NEWOBJ at byte `at` makes from the nodes `callable` and `args`.
function call_node(nodes::Vector{PickleNode}, callable::Int32, args::Int32, at::Int)
    cn = nodes[callable]
    an = nodes[args]
    cn.kind == PK_GLOBAL || error(lazy"unpickle: REDUCE/NEWOBJ at byte $at needs a global callable")
    an.kind == PK_TUPLE || error(lazy"unpickle: REDUCE/NEWOBJ at byte $at needs a tuple of arguments")
    if cn.str == "collections.OrderedDict"
        isempty(an.items) || error(lazy"unpickle: collections.OrderedDict called with arguments at byte $at")
        return PickleNode(PK_DICT)
    elseif cn.str == "_codecs.encode"
        (
            length(an.items) == 2 && nodes[an.items[1]].kind == PK_STR &&
                nodes[an.items[2]].kind == PK_STR && nodes[an.items[2]].str == "latin1"
        ) ||
            error(lazy"unpickle: _codecs.encode at byte $at must be called as (str, \"latin1\")")
        bytes = UInt8[]
        for c in nodes[an.items[1]].str
            UInt32(c) < 0x0100 || error(lazy"unpickle: _codecs.encode string at byte $at holds a code point above 255")
            push!(bytes, UInt8(c))
        end
        return PickleNode(PK_BYTES; str = String(bytes))
    end
    return PickleNode(PK_CALL; items = Int32[callable, args])
end

"""
    unpickle(bytes::AbstractVector{UInt8}) -> PickleTree

Parse a protocol-2 pickle without executing it. Only the opcodes torch.save emits for
MACE checkpoints and the globals in `ALLOWED_GLOBALS` are accepted; anything else
throws an error naming the offending byte (1-based position of the opcode).
"""
function unpickle(bytes::AbstractVector{UInt8})
    Base.require_one_based_indexing(bytes)
    pos = firstindex(bytes)           # index of the next unread byte
    nodes = PickleNode[]
    stack = Int32[]                   # node indices
    marks = Int[]                     # stack lengths at each MARK
    memo = Dict{Int, Int32}()
    while true
        at = pos
        op = byte_at(bytes, pos)
        pos += 1
        # The node an opcode creates, pushed onto the stack after the branch.
        node = PickleNode(PK_NONE)
        pushes = false
        if op == OP_PROTO
            v = byte_at(bytes, pos)
            pos += 1
            v == 0x02 || error(lazy"unpickle: unsupported pickle protocol $v")
        elseif op == OP_GLOBAL
            mod = line_at(bytes, pos)
            pos += ncodeunits(mod) + 1
            name = line_at(bytes, pos)
            pos += ncodeunits(name) + 1
            full = string(mod, ".", name)
            full in ALLOWED_GLOBALS || error(lazy"unpickle: global $full is not allowed (byte $at)")
            node, pushes = PickleNode(PK_GLOBAL; str = full), true
        elseif op == OP_BINPUT || op == OP_LONG_BINPUT
            isempty(stack) && error(lazy"unpickle: stack underflow at byte $at")
            key = op == OP_BINPUT ? Int(byte_at(bytes, pos)) : Int(le_at(bytes, pos, UInt32))
            pos += op == OP_BINPUT ? 1 : 4
            memo[key] = stack[end]
        elseif op == OP_BINGET || op == OP_LONG_BINGET
            key = op == OP_BINGET ? Int(byte_at(bytes, pos)) : Int(le_at(bytes, pos, UInt32))
            pos += op == OP_BINGET ? 1 : 4
            haskey(memo, key) || error(lazy"unpickle: BINGET of unset memo index $key at byte $at")
            push!(stack, memo[key])
        elseif op == OP_BININT
            node, pushes = PickleNode(PK_INT; int = reinterpret(Int32, le_at(bytes, pos, UInt32))), true
            pos += 4
        elseif op == OP_BININT1
            node, pushes = PickleNode(PK_INT; int = byte_at(bytes, pos)), true
            pos += 1
        elseif op == OP_BININT2
            node, pushes = PickleNode(PK_INT; int = le_at(bytes, pos, UInt16)), true
            pos += 2
        elseif op == OP_BINFLOAT
            # The only big-endian operand in the format.
            x = UInt64(0)
            for k in 0:7
                x = (x << 8) | UInt64(byte_at(bytes, pos + k))
            end
            pos += 8
            node, pushes = PickleNode(PK_FLOAT; float = reinterpret(Float64, x)), true
        elseif op == OP_BINUNICODE
            len = le_at(bytes, pos, UInt32)
            pos += 4
            s = string_at(bytes, pos, len)
            pos += Int(len)
            isvalid(s) || error(lazy"unpickle: string at byte $at is not valid UTF-8")
            node, pushes = PickleNode(PK_STR; str = s), true
        elseif op == OP_MARK
            push!(marks, length(stack))
        elseif op == OP_EMPTY_TUPLE
            node, pushes = PickleNode(PK_TUPLE), true
        elseif op == OP_TUPLE || op == OP_APPENDS || op == OP_SETITEMS
            isempty(marks) && error(lazy"unpickle: missing MARK at byte $at")
            m = pop!(marks)
            items = stack[(m + 1):end]
            resize!(stack, m)
            if op == OP_TUPLE
                node, pushes = PickleNode(PK_TUPLE; items), true
            else
                op == OP_SETITEMS && !iseven(length(items)) &&
                    error(lazy"unpickle: SETITEMS at byte $at has an odd number of items")
                check_pop(stack, marks, at)
                target = pop!(stack)
                require_kind(nodes, target, op == OP_APPENDS ? PK_LIST : PK_DICT, op == OP_APPENDS ? "list" : "dict", op, at)
                append!(nodes[target].items, items)
                push!(stack, target)
            end
        elseif op == OP_TUPLE1 || op == OP_TUPLE2 || op == OP_TUPLE3
            n = Int(op - OP_TUPLE1) + 1
            items = Vector{Int32}(undef, n)
            for k in n:-1:1
                check_pop(stack, marks, at)
                items[k] = pop!(stack)
            end
            node, pushes = PickleNode(PK_TUPLE; items), true
        elseif op == OP_EMPTY_LIST
            node, pushes = PickleNode(PK_LIST), true
        elseif op == OP_EMPTY_DICT
            node, pushes = PickleNode(PK_DICT), true
        elseif op == OP_APPEND
            check_pop(stack, marks, at)
            v = pop!(stack)
            check_pop(stack, marks, at)
            target = pop!(stack)
            require_kind(nodes, target, PK_LIST, "list", op, at)
            push!(nodes[target].items, v)
            push!(stack, target)
        elseif op == OP_SETITEM
            check_pop(stack, marks, at)
            v = pop!(stack)
            check_pop(stack, marks, at)
            k = pop!(stack)
            check_pop(stack, marks, at)
            target = pop!(stack)
            require_kind(nodes, target, PK_DICT, "dict", op, at)
            push!(nodes[target].items, k, v)
            push!(stack, target)
        elseif op == OP_NONE
            node, pushes = PickleNode(PK_NONE), true
        elseif op == OP_NEWTRUE
            node, pushes = PickleNode(PK_BOOL; int = 1), true
        elseif op == OP_NEWFALSE
            node, pushes = PickleNode(PK_BOOL; int = 0), true
        elseif op == OP_REDUCE || op == OP_NEWOBJ
            check_pop(stack, marks, at)
            args = pop!(stack)
            check_pop(stack, marks, at)
            callable = pop!(stack)
            node, pushes = call_node(nodes, callable, args, at), true
        elseif op == OP_BUILD
            check_pop(stack, marks, at)
            state = pop!(stack)
            check_pop(stack, marks, at)
            target = pop!(stack)
            require_kind(nodes, target, PK_CALL, "call", op, at)
            length(nodes[target].items) == 2 || error(lazy"unpickle: second BUILD at byte $at on one object")
            push!(nodes[target].items, state)
            push!(stack, target)
        elseif op == OP_BINPERSID
            check_pop(stack, marks, at)
            pid = pop!(stack)
            node, pushes = PickleNode(PK_PERSID; items = Int32[pid]), true
        elseif op == OP_STOP
            check_pop(stack, marks, at)
            root = pop!(stack)
            isempty(stack) || error(lazy"unpickle: stack not empty after STOP at byte $at")
            pos > lastindex(bytes) || error(lazy"unpickle: trailing data after STOP at byte $pos")
            return PickleTree(nodes, root)
        else
            error(lazy"unpickle: unsupported opcode 0x$(string(op; base = 16, pad = 2)) at byte $at")
        end
        if pushes
            push!(nodes, node)
            push!(stack, Int32(length(nodes)))
        end
    end
    return
end
