# A tiny ScaleShiftMACE written as a torch checkpoint in memory: a STORED ZIP64 archive holding a
# protocol-2 pickle and two storages, laid out as `torch.save` writes it. It has the supported
# architecture (see `MACEModel`) with C = 2 channels, the elements 1 and 29, a radial MLP of
# widths [4, 4, 4], 10 Bessel functions, and one nonzero entry in each U matrix. Every
# parameter element at position k of the Float64 storage is 0.1 sin(k). It uses no file or
# network access, so it can drive the precompile workload through the real reader and model.
#
# Byte fragments are joined with `vcat` of byte vectors and `append!`: every argument of one
# `vcat` has the same type, and lists of fragments are vectors rather than varargs, so each call
# compiles for concrete types.

const _TINY_ELEMENTS = [1, 29]
const _TINY_C = 2
const _TINY_NB = 10
const _TINY_R_MAX = 6.0
const _TINY_SILU_CST = 1.679176792398942
const _TINY_COVALENT_RADII = [
    0.2, 0.31, 0.28, 1.28, 0.96, 0.84, 0.76, 0.71, 0.66, 0.57, 0.58, 1.66, 1.41, 1.21, 1.11,
    1.07, 1.05, 1.02, 1.06, 2.03, 1.76, 1.7, 1.6, 1.53, 1.39, 1.39, 1.32, 1.26, 1.24, 1.32,
]

const _Fragment = Vector{UInt8}
const _Entries = Vector{Pair{String, _Fragment}}

# Little-endian bytes of `x`.
_le_bytes(x::Unsigned) = UInt8[(x >> (8b)) % UInt8 for b in 0:(sizeof(x) - 1)]

# Little-endian bytes of each field of `xs` in turn.
_le_bytes(xs::Tuple{Vararg{Unsigned}}) = reduce(vcat, map(_le_bytes, xs); init = UInt8[])

# ZIP64 archive of uncompressed entries, as torch writes it: classic local headers, central
# records with 0xFFFFFFFF sentinels and a ZIP64 extra field, then the ZIP64 end records.
function _tiny_zip(entries::_Entries)
    out = UInt8[]
    central = UInt8[]
    for (name, data) in entries
        off = UInt64(length(out))
        crc = crc32(data)
        nm = codeunits(name)
        sz = UInt64(length(data))
        append!(out, _le_bytes((0x04034b50, 0x000a, 0x0000, 0x0000, 0x0000, 0x0021, crc, UInt32(sz), UInt32(sz), UInt16(length(nm)), 0x0000)))
        append!(out, nm)
        append!(out, data)
        append!(central, _le_bytes((0x02014b50, 0x002d, 0x000a, 0x0000, 0x0000, 0x0000, 0x0021, crc, 0xffffffff, 0xffffffff, UInt16(length(nm)), UInt16(28))))
        append!(central, _le_bytes((0x0000, 0x0000, 0x0000, 0x00000000, 0xffffffff)))
        append!(central, nm)
        append!(central, _le_bytes((0x0001, UInt16(24), sz, sz, off)))
    end
    cd_offset = UInt64(length(out))
    append!(out, central)
    n = UInt64(length(entries))
    z64_offset = UInt64(length(out))
    append!(out, _le_bytes((0x06064b50, UInt64(44), 0x002d, 0x002d, 0x00000000, 0x00000000, n, n, UInt64(length(central)), cd_offset)))
    append!(out, _le_bytes((0x07064b50, 0x00000000, z64_offset, 0x00000001)))
    append!(out, _le_bytes((0x06054b50, 0x0000, 0x0000, 0xffff, 0xffff, 0xffffffff, 0xffffffff, 0x0000)))
    return out
end

# Protocol-2 pickle fragments; each is the bytes that leave one value on the stack.
_pk_cat(xs::Vector{_Fragment}) = reduce(vcat, xs; init = UInt8[])
_pk_str(s::String) = append!(vcat(UInt8[UInt8('X')], _le_bytes(UInt32(ncodeunits(s)))), codeunits(s))
_pk_int(n::Integer) = vcat(UInt8[UInt8('J')], _le_bytes(unsigned(Int32(n))))
_pk_bool(b::Bool) = UInt8[b ? 0x88 : 0x89]
_pk_float(x::Real) = vcat(UInt8[UInt8('G')], reverse(_le_bytes(reinterpret(UInt64, Float64(x)))))
function _pk_global(m::String, n::String)
    out = append!(UInt8[UInt8('c')], codeunits(m))
    push!(out, UInt8('\n'))
    append!(out, codeunits(n))
    return push!(out, UInt8('\n'))
end
_pk_tuple(xs::Vector{_Fragment}) = vcat(UInt8[UInt8('(')], _pk_cat(xs), UInt8[UInt8('t')])
_pk_list(xs::Vector{_Fragment}) = vcat(UInt8[UInt8(']'), UInt8('(')], _pk_cat(xs), UInt8[UInt8('e')])
_pk_dict(kvs::_Entries) = vcat(UInt8[UInt8('}'), UInt8('(')], _pk_cat([vcat(_pk_str(k), v) for (k, v) in kvs]), UInt8[UInt8('u')])
_pk_call(callable::_Fragment, args::_Fragment) = vcat(callable, args, UInt8[UInt8('R')])
_pk_ints(xs::Vector{Int}) = _pk_tuple([_pk_int(x) for x in xs])

const _PK_ODICT = vcat(_pk_global("collections", "OrderedDict"), UInt8[0x29, UInt8('R')])

# A module object: `cls()` followed by BUILD with its `__dict__`.
function _tiny_module(
        cls::Tuple{String, String};
        params::_Entries = _Entries(), buffers::_Entries = _Entries(), modules::_Entries = _Entries(), attrs::_Entries = _Entries()
    )
    state = _Entries(["_parameters" => _pk_dict(params), "_buffers" => _pk_dict(buffers), "_modules" => _pk_dict(modules)])
    append!(state, attrs)
    return vcat(_pk_call(_pk_global(cls[1], cls[2]), UInt8[0x29]), _pk_dict(state), UInt8[UInt8('b')])
end

_container() = ("torch.nn.modules.container", "ModuleList")
_modulelist(xs::Vector{_Fragment}) = _tiny_module(_container(); modules = _Entries([string(i - 1) => x for (i, x) in pairs(xs)]))

# The two storages of the archive are built alongside the pickle. Each builder takes `at`, the
# number of elements of each storage that come before what it builds and the element counts that
# the persistent ids record, and returns a `_TinyPart`: its pickle bytes and the elements its
# tensors add to each storage, in storage order. A builder that builds several parts builds them
# in a fixed order and passes each the offset after the ones before.
struct _TinyAt
    f64::Int
    i64::Int
    n_f64::Int
    n_i64::Int
end

struct _TinyPart
    bytes::_Fragment
    f64::Vector{Float64}
    i64::Vector{Int64}
end

_TinyPart(bytes::_Fragment) = _TinyPart(bytes, Float64[], Int64[])

# The offset after the elements of `p`.
_after(at::_TinyAt, p::_TinyPart) = _TinyAt(at.f64 + length(p.f64), at.i64 + length(p.i64), at.n_f64, at.n_i64)

# A part of the bytes `bytes` whose storage elements are those of `parts`, in that order.
_part(bytes::_Fragment, parts::Vector{_TinyPart}) = _TinyPart(
    bytes, reduce(vcat, [p.f64 for p in parts]; init = Float64[]), reduce(vcat, [p.i64 for p in parts]; init = Int64[])
)

_row_major_strides(shape::Vector{Int}) = [prod(shape[(d + 1):end]; init = 1) for d in eachindex(shape)]

function _tiny_tensor(cls::String, key::String, n::Int, offset::Int, shape::Vector{Int})
    storage = vcat(_pk_tuple([_pk_str("storage"), _pk_global("torch", cls), _pk_str(key), _pk_str("cpu"), _pk_int(n)]), UInt8[UInt8('Q')])
    return _pk_call(
        _pk_global("torch._utils", "_rebuild_tensor_v2"),
        _pk_tuple([storage, _pk_int(offset), _pk_ints(shape), _pk_ints(_row_major_strides(shape)), _pk_bool(false), _PK_ODICT])
    )
end

# A Float64 tensor of the given row-major values.
function _tiny_f64(at::_TinyAt, shape::Vector{Int}, values::AbstractVector{Float64})
    prod(shape; init = 1) == length(values) || throw(ArgumentError(lazy"tiny checkpoint: shape $shape does not hold $(length(values)) values"))
    return _TinyPart(_tiny_tensor("DoubleStorage", "0", at.n_f64, at.f64, shape), Vector{Float64}(values), Int64[])
end

function _tiny_i64(at::_TinyAt, shape::Vector{Int}, values::Vector{Int})
    prod(shape; init = 1) == length(values) || throw(ArgumentError(lazy"tiny checkpoint: shape $shape does not hold $(length(values)) values"))
    return _TinyPart(_tiny_tensor("LongStorage", "1", at.n_i64, at.i64, shape), Float64[], Vector{Int64}(values))
end

# A parameter whose element at position k of the Float64 storage is 0.1 sin(k).
function _weight(at::_TinyAt, shape::Vector{Int})
    first = at.f64 + 1
    t = _tiny_f64(at, shape, [0.1 * sin(k) for k in first:(first + prod(shape) - 1)])
    return _TinyPart(_pk_call(_pk_global("torch._utils", "_rebuild_parameter"), _pk_tuple([t.bytes, _pk_bool(true), _PK_ODICT])), t.f64, t.i64)
end

# Scalar buffers, stored in the order given, as named parts.
function _scalars(at::_TinyAt, xs::Vector{Pair{String, Float64}})
    out = Pair{String, _TinyPart}[]
    for (k, v) in xs
        p = _tiny_f64(at, Int[], [v])
        push!(out, k => p)
        at = _after(at, p)
    end
    return out
end

# The entries of named parts, and their parts in order.
_entries(ps::Vector{Pair{String, _TinyPart}}) = _Entries([k => p.bytes for (k, p) in ps])
_parts(ps::Vector{Pair{String, _TinyPart}}) = _TinyPart[p for (_, p) in ps]

# The offset after every part of `ps`.
function _after(at::_TinyAt, ps::Vector{Pair{String, _TinyPart}})
    for (_, p) in ps
        at = _after(at, p)
    end
    return at
end

const _Irreps = Vector{NTuple{3, Int}}   # (multiplicity, l, parity)

function _pk_irreps(terms::_Irreps)
    mulir(m, l, p) = _pk_call(
        _pk_global("e3nn.o3._irreps", "_MulIr"),
        _pk_tuple([_pk_tuple([_pk_int(m), _pk_call(_pk_global("e3nn.o3._irreps", "Irrep"), _pk_tuple([_pk_tuple([_pk_int(l), _pk_int(p)])]))])])
    )
    return _pk_call(_pk_global("e3nn.o3._irreps", "Irreps"), _pk_tuple([_pk_tuple([mulir(m, l, p) for (m, l, p) in terms])]))
end

_parity(l) = iseven(l) ? 1 : -1

# One term of multiplicity `mul` for each degree in `ls`.
_terms(mul::Int, ls) = _Irreps([(mul, l, _parity(l)) for l in ls])

# e3nn `Linear` over `ins = (input term, output term)` pairs, 0-based. The path weight of an
# instruction is 1/sqrt of the input multiplicities that reach its output term.
function _tiny_linear(at::_TinyAt, irin::_Irreps, irout::_Irreps, ins::Vector{Tuple{Int, Int}})
    fan = zeros(Int, length(irout))
    for (i, o) in ins
        fan[o + 1] += irin[i + 1][1]
    end
    instructions = [
        _pk_call(
            _pk_global("e3nn.o3._linear", "Instruction"),
            _pk_tuple([_pk_int(i), _pk_int(o), _pk_ints([irin[i + 1][1], irout[o + 1][1]]), _pk_float(1 / sqrt(fan[o + 1]))])
        ) for (i, o) in ins
    ]
    n = sum(irin[i + 1][1] * irout[o + 1][1] for (i, o) in ins)
    w = _weight(at, [n])
    bytes = _tiny_module(
        ("e3nn.o3._linear", "Linear");
        params = ["weight" => w.bytes],
        attrs = ["irreps_in" => _pk_irreps(irin), "irreps_out" => _pk_irreps(irout), "instructions" => _pk_list(instructions)]
    )
    return _TinyPart(bytes, w.f64, w.i64)
end

# e3nn tensor product with instructions `(in1, in2, out, mode, path weight, path shape)`, 0-based.
# A product with `weighted` set owns a flat weight parameter.
function _tiny_tp(
        at::_TinyAt, cls::Tuple{String, String}, in1::_Irreps, in2::_Irreps, out::_Irreps,
        ins::Vector{Tuple{Int, Int, Int, String, Float64, Vector{Int}}}; weighted::Bool
    )
    instructions = [
        _pk_call(
            _pk_global("e3nn.o3._tensor_product._instruction", "Instruction"),
            _pk_tuple([_pk_int(a), _pk_int(b), _pk_int(c), _pk_str(mode), _pk_bool(true), _pk_float(pw), _pk_ints(shape)])
        ) for (a, b, c, mode, pw, shape) in ins
    ]
    n = sum(prod(shape) for (_, _, _, _, _, shape) in ins)
    w = weighted ? _weight(at, [n]) : _TinyPart(UInt8[])
    bytes = _tiny_module(
        cls;
        params = weighted ? ["weight" => w.bytes] : _Entries(),
        attrs = [
            "irreps_in1" => _pk_irreps(in1), "irreps_in2" => _pk_irreps(in2), "irreps_out" => _pk_irreps(out),
            "instructions" => _pk_list(instructions),
        ]
    )
    return _TinyPart(bytes, w.f64, w.i64)
end

_silu() = _tiny_module(
    ("e3nn.math._normalize_activation", "normalize2mom");
    attrs = ["f" => _pk_global("torch.nn.functional", "silu"), "cst" => _pk_float(_TINY_SILU_CST)]
)

# FullyConnectedNet of widths `widths`, without biases; layer j < 3 owns an activation.
function _tiny_radial_mlp(at::_TinyAt, widths::Vector{Int})
    layers = _Entries()
    parts = _TinyPart[]
    for j in 1:4
        modules = j < 4 ? ["act" => _silu()] : _Entries()
        w = _weight(at, [widths[j], widths[j + 1]])
        at = _after(at, w)
        push!(parts, w)
        push!(layers, "layer" * string(j - 1) => _tiny_module(("e3nn.nn._fc", "_Layer"); params = ["weight" => w.bytes], modules))
    end
    return _part(_tiny_module(("e3nn.nn._fc", "FullyConnectedNet"); modules = layers), parts)
end

# U matrix of the given shape with a single entry 1 at 0-based coordinates `coords`.
function _tiny_u(at::_TinyAt, shape::Vector{Int}, coords::Vector{Int})
    u = zeros(prod(shape))
    u[sum((coords[d] * prod(shape[(d + 1):end]; init = 1) for d in eachindex(shape))) + 1] = 1.0
    return _tiny_f64(at, shape, u)
end

# Contraction of correlation 3 for output degree `l`. Its coupling paths are each one entry:
# the first scalar component, or, for `l = 1`, one component of the first vector slot.
function _tiny_contraction(at::_TinyAt, l::Int)
    L, ns, C = 16, length(_TINY_ELEMENTS), _TINY_C
    lead = l == 0 ? Int[] : [2l + 1]
    z = l == 0 ? Int[] : [0]
    w = l == 0 ? 0 : 1
    w0 = _weight(at, [ns, 1, C])
    w1 = _weight(_after(at, w0), [ns, 1, C])
    weights = _tiny_module(_container(); params = ["0" => w0.bytes, "1" => w1.bytes])
    wmax = _weight(_after(_after(at, w0), w1), [ns, 1, C])
    at = _after(_after(_after(at, w0), w1), wmax)
    u1 = _tiny_u(at, vcat(lead, [L, 1]), vcat(z, [w, 0]))
    u2 = _tiny_u(_after(at, u1), vcat(lead, [L, L, 1]), vcat(z, [w, 0, 0]))
    u3 = _tiny_u(_after(_after(at, u1), u2), vcat(lead, [L, L, L, 1]), vcat(z, [w, 0, 0, 0]))
    bytes = _tiny_module(
        ("mace.modules.symmetric_contraction", "Contraction");
        params = ["weights_max" => wmax.bytes],
        buffers = ["U_matrix_1" => u1.bytes, "U_matrix_2" => u2.bytes, "U_matrix_3" => u3.bytes],
        modules = ["weights" => weights]
    )
    return _part(bytes, [w0, w1, wmax, u1, u2, u3])
end

function _tiny_product(at::_TinyAt, ls::Vector{Int}, use_sc::Bool, linear::Vector{UInt8})
    parts = _TinyPart[]
    for l in ls
        p = _tiny_contraction(at, l)
        at = _after(at, p)
        push!(parts, p)
    end
    sc = _tiny_module(
        ("mace.modules.symmetric_contraction", "SymmetricContraction");
        modules = ["contractions" => _modulelist([p.bytes for p in parts])]
    )
    bytes = _tiny_module(
        ("mace.modules.blocks", "EquivariantProductBasisBlock");
        modules = ["symmetric_contractions" => sc, "linear" => linear],
        attrs = ["use_sc" => _pk_bool(use_sc)]
    )
    return _part(bytes, parts)
end

# A product basis block with its linear map, which is stored before the contractions.
function _tiny_product(at::_TinyAt, ls::Vector{Int}, use_sc::Bool, irin::_Irreps, irout::_Irreps, ins::Vector{Tuple{Int, Int}})
    lin = _tiny_linear(at, irin, irout, ins)
    p = _tiny_product(_after(at, lin), ls, use_sc, lin.bytes)
    return _part(p.bytes, [lin, p])
end

# Instructions of the conv_tp of the second interaction: a scalar-and-vector input coupled to
# the four edge-attribute degrees, one output slot per path.
const _TINY_CONV1 = [
    (0, 0, 0, 1.0), (1, 1, 1, 1.0), (0, 1, 2, sqrt(3.0)), (1, 0, 3, sqrt(3.0)), (1, 2, 4, sqrt(3.0)),
    (0, 2, 5, sqrt(5.0)), (1, 1, 6, sqrt(5.0)), (1, 3, 7, sqrt(5.0)), (0, 3, 8, sqrt(7.0)), (1, 2, 9, sqrt(7.0)),
]
const _TINY_CONV1_LS = [0, 0, 1, 1, 1, 2, 2, 2, 3, 3]

function _tiny_interaction(at::_TinyAt, k::Int)
    C, ns = _TINY_C, length(_TINY_ELEMENTS)
    attrs_ir = _terms(1, 0:3)
    hidden = _terms(C, 0:1)
    node_in = k == 0 ? _terms(C, 0:0) : hidden
    full = _terms(C, 0:3)
    out_ir = k == 0 ? hidden : _terms(C, 0:0)
    conv_out = k == 0 ? full : _terms(C, _TINY_CONV1_LS)
    conv_ins = if k == 0
        [(0, l, l, "uvu", sqrt(2l + 1.0), [C, 1]) for l in 0:3]
    else
        [(a, b, c, "uvu", pw, [C, 1]) for (a, b, c, pw) in _TINY_CONV1]
    end
    n_paths = length(conv_ins)
    lin_in = k == 0 ? full : conv_out
    lin_ins = k == 0 ? [(l, l) for l in 0:3] : [(i - 1, [0, 0, 1, 1, 1, 2, 2, 2, 3, 3][i]) for i in 1:10]
    skip_ins = [(l, 0, l, "uvw", sqrt(2l + 1.0) / sqrt(C * ns), [C, ns, C]) for l in 0:(k == 0 ? 3 : 0)]
    skip_in = k == 0 ? full : hidden
    skip_out = k == 0 ? full : _terms(C, 0:0)
    avg = _scalars(at, ["avg_num_neighbors" => 10.0])
    a1 = _after(at, avg)
    up = _tiny_linear(a1, node_in, node_in, [(i, i) for i in 0:(length(node_in) - 1)])
    a2 = _after(a1, up)
    conv = _tiny_tp(
        a2, ("e3nn.o3._tensor_product._tensor_product", "TensorProduct"), node_in, attrs_ir, conv_out, conv_ins; weighted = false
    )
    a3 = _after(a2, conv)
    mlp = _tiny_radial_mlp(a3, [_TINY_NB, 4, 4, 4, C * n_paths])
    a4 = _after(a3, mlp)
    lin = _tiny_linear(a4, lin_in, k == 0 ? full : _terms(C, 0:3), lin_ins)
    a5 = _after(a4, lin)
    skip = _tiny_tp(
        a5, ("e3nn.o3._tensor_product._sub", "FullyConnectedTensorProduct"), skip_in, _terms(ns, 0:0), skip_out, skip_ins; weighted = true
    )
    density = _weight(_after(a5, skip), [_TINY_NB, 1])
    bytes = _tiny_module(
        ("mace.modules.blocks", k == 0 ? "RealAgnosticDensityInteractionBlock" : "RealAgnosticDensityResidualInteractionBlock");
        buffers = _entries(avg),
        modules = [
            "linear_up" => up.bytes, "conv_tp" => conv.bytes, "conv_tp_weights" => mlp.bytes, "linear" => lin.bytes,
            "skip_tp" => skip.bytes,
            "density_fn" => _tiny_module(
                ("e3nn.nn._fc", "FullyConnectedNet");
                modules = ["layer0" => _tiny_module(("e3nn.nn._fc", "_Layer"); params = ["weight" => density.bytes])]
            ),
        ],
        attrs = [
            "node_feats_irreps" => _pk_irreps(node_in), "edge_attrs_irreps" => _pk_irreps(attrs_ir),
            "edge_feats_irreps" => _pk_irreps(_terms(_TINY_NB, 0:0)), "target_irreps" => _pk_irreps(full),
            "hidden_irreps" => _pk_irreps(out_ir), "radial_MLP" => _pk_list([_pk_int(4), _pk_int(4), _pk_int(4)]),
        ]
    )
    return _part(bytes, vcat(_parts(avg), [up, conv, mlp, lin, skip, density]))
end

# The pickle of the whole model; the parts are built in storage order.
function _tiny_pickle(at::_TinyAt)
    C, ns, nb = _TINY_C, length(_TINY_ELEMENTS), _TINY_NB
    scalars = _terms(C, 0:0)
    hidden = _terms(C, 0:1)
    parts = _TinyPart[]
    # Each step builds one part at the running offset `at`, then moves past it.
    emb_lin = _tiny_linear(at, _terms(ns, 0:0), scalars, [(0, 0)])
    at = _after(at, emb_lin); push!(parts, emb_lin)
    bessel_weights = _tiny_f64(at, [nb], [n * pi / _TINY_R_MAX for n in 1:nb])
    at = _after(at, bessel_weights); push!(parts, bessel_weights)
    bessel_scalars = _scalars(at, ["r_max" => _TINY_R_MAX, "prefactor" => sqrt(2 / _TINY_R_MAX)])
    at = _after(at, bessel_scalars); append!(parts, _parts(bessel_scalars))
    agnesi_scalars = _scalars(at, ["q" => 0.9183, "p" => 4.5791, "a" => 1.0805])
    at = _after(at, agnesi_scalars); append!(parts, _parts(agnesi_scalars))
    agnesi_radii = _tiny_f64(at, [length(_TINY_COVALENT_RADII)], _TINY_COVALENT_RADII)
    at = _after(at, agnesi_radii); push!(parts, agnesi_radii)
    cutoff_scalars = _scalars(at, ["p" => 5.0, "r_max" => _TINY_R_MAX])
    at = _after(at, cutoff_scalars); append!(parts, _parts(cutoff_scalars))
    zbl_r = _scalars(at, ["r_max" => _TINY_R_MAX])
    at = _after(at, zbl_r); append!(parts, _parts(zbl_r))
    zbl_c = _tiny_f64(at, [4], [0.1818, 0.5099, 0.2802, 0.02817])
    at = _after(at, zbl_c); push!(parts, zbl_c)
    zbl_p = _scalars(at, ["p" => 5.0])
    at = _after(at, zbl_p); append!(parts, _parts(zbl_p))
    zbl_radii = _tiny_f64(at, [length(_TINY_COVALENT_RADII)], _TINY_COVALENT_RADII)
    at = _after(at, zbl_radii); push!(parts, zbl_radii)
    zbl_a = _scalars(at, ["a_exp" => 0.3, "a_prefactor" => 0.4543])
    at = _after(at, zbl_a); append!(parts, _parts(zbl_a))
    e0_energies = _tiny_f64(at, [ns], [-1.11734008, -0.60025846])
    at = _after(at, e0_energies); push!(parts, e0_energies)
    scale_shift_scalars = _scalars(at, ["scale" => 0.7735790334431056, "shift" => 0.05])
    at = _after(at, scale_shift_scalars); append!(parts, _parts(scale_shift_scalars))
    product0 = _tiny_product(at, [0, 1], false, hidden, hidden, [(0, 0), (1, 1)])
    at = _after(at, product0); push!(parts, product0)
    product1 = _tiny_product(at, [0], true, scalars, scalars, [(0, 0)])
    at = _after(at, product1); push!(parts, product1)
    readout0_lin = _tiny_linear(at, hidden, _terms(1, 0:0), [(0, 0)])
    at = _after(at, readout0_lin); push!(parts, readout0_lin)
    readout1_lin1 = _tiny_linear(at, scalars, scalars, [(0, 0)])
    at = _after(at, readout1_lin1); push!(parts, readout1_lin1)
    readout1_lin2 = _tiny_linear(at, scalars, _terms(1, 0:0), [(0, 0)])
    at = _after(at, readout1_lin2); push!(parts, readout1_lin2)
    interaction0 = _tiny_interaction(at, 0)
    at = _after(at, interaction0); push!(parts, interaction0)
    interaction1 = _tiny_interaction(at, 1)
    at = _after(at, interaction1); push!(parts, interaction1)
    atomic_numbers = _tiny_i64(at, [ns], _TINY_ELEMENTS)
    at = _after(at, atomic_numbers); push!(parts, atomic_numbers)
    root_r = _scalars(at, ["r_max" => _TINY_R_MAX])
    at = _after(at, root_r); append!(parts, _parts(root_r))
    num_interactions = _tiny_i64(at, Int[], [2])
    push!(parts, num_interactions)

    embedding = _tiny_module(("mace.modules.blocks", "LinearNodeEmbeddingBlock"); modules = ["linear" => emb_lin.bytes])
    radial = _tiny_module(
        ("mace.modules.blocks", "RadialEmbeddingBlock");
        modules = [
            "bessel_fn" => _tiny_module(
                ("mace.modules.radial", "BesselBasis");
                buffers = vcat(["bessel_weights" => bessel_weights.bytes], _entries(bessel_scalars))
            ),
            "distance_transform" => _tiny_module(
                ("mace.modules.radial", "AgnesiTransform");
                buffers = vcat(_entries(agnesi_scalars), ["covalent_radii" => agnesi_radii.bytes])
            ),
            "cutoff_fn" => _tiny_module(("mace.modules.radial", "PolynomialCutoff"); buffers = _entries(cutoff_scalars)),
        ]
    )
    pair_repulsion = _tiny_module(
        ("mace.modules.radial", "ZBLBasis");
        buffers = vcat(
            _entries(zbl_r), ["c" => zbl_c.bytes], _entries(zbl_p), ["covalent_radii" => zbl_radii.bytes], _entries(zbl_a),
        )
    )
    e0 = _tiny_module(("mace.modules.blocks", "AtomicEnergiesBlock"); buffers = ["atomic_energies" => e0_energies.bytes])
    scale_shift = _tiny_module(("mace.modules.blocks", "ScaleShiftBlock"); buffers = _entries(scale_shift_scalars))
    readout0 = _tiny_module(("mace.modules.blocks", "LinearReadoutBlock"); modules = ["linear" => readout0_lin.bytes])
    readout1 = _tiny_module(
        ("mace.modules.blocks", "NonLinearReadoutBlock");
        modules = [
            "linear_1" => readout1_lin1.bytes,
            "non_linearity" => _tiny_module(("e3nn.nn._activation", "Activation"); modules = ["acts" => _modulelist([_silu()])]),
            "linear_2" => readout1_lin2.bytes,
        ],
        attrs = ["hidden_irreps" => _pk_irreps(scalars)]
    )
    root = _tiny_module(
        ("mace.modules.models", "ScaleShiftMACE");
        buffers = vcat(["atomic_numbers" => atomic_numbers.bytes], _entries(root_r), ["num_interactions" => num_interactions.bytes]),
        modules = [
            "node_embedding" => embedding, "radial_embedding" => radial, "pair_repulsion_fn" => pair_repulsion,
            "atomic_energies_fn" => e0, "interactions" => _modulelist([interaction0.bytes, interaction1.bytes]),
            "products" => _modulelist([product0.bytes, product1.bytes]),
            "readouts" => _modulelist([readout0, readout1]), "scale_shift" => scale_shift,
        ],
        attrs = ["heads" => _pk_list([_pk_str("default")]), "pair_repulsion" => _pk_bool(true)]
    )
    return _part(vcat(UInt8[0x80, 0x02], root, UInt8[UInt8('.')]), parts)
end

"""
    tiny_mace_checkpoint() -> Vector{UInt8}

A tiny ScaleShiftMACE of the supported architecture as the bytes of a torch checkpoint:
`C = 2` channels, elements `[1, 29]`, radial MLP `[4, 4, 4]`, 10 Bessel functions, one nonzero
entry in every U matrix. The parameter at position `k` of the Float64 storage is `0.1 sin(k)`.
"""
function tiny_mace_checkpoint()
    # The persistent ids record each storage's element count, known after a first build.
    sizing = _tiny_pickle(_TinyAt(0, 0, 0, 0))
    p = _tiny_pickle(_TinyAt(0, 0, length(sizing.f64), length(sizing.i64)))
    f64 = reduce(vcat, [_le_bytes(reinterpret(UInt64, x)) for x in p.f64]; init = UInt8[])
    i64 = reduce(vcat, [_le_bytes(reinterpret(UInt64, x)) for x in p.i64]; init = UInt8[])
    return _tiny_zip(
        _Entries(
            [
                "archive/data.pkl" => p.bytes, "archive/byteorder" => Vector{UInt8}(codeunits("little")),
                "archive/data/0" => f64, "archive/data/1" => i64,
            ]
        )
    )
end
