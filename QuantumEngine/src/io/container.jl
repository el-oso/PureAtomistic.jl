# The Q-CHK container: a flat binary file holding a tree of named groups, each with named scalar
# attributes and named typed datasets. All integers and values are little-endian.
#
#   header   40 bytes: the magic "QECHK001", UInt32 version, UInt32 flags (0), UInt64 group
#            count, UInt64 index length, UInt64 file length
#   index    per group: UInt32 name length, name (UTF-8), UInt32 attribute count, UInt32 dataset
#            count, then its attribute entries and its dataset entries; an entry is UInt32 name
#            length, name, UInt8 kind, UInt8 rank, rank UInt64 extents (column-major), UInt64
#            payload offset from the start of the file, UInt64 payload byte count
#   payload  the values of every entry in index order, column-major, each at its recorded offset
#            (contiguous, in index order)
#
# Kinds: 1 Float64, 2 Float32, 3 Int64, 4 String (rank 0, any byte count, UTF-8). Attributes have
# rank 0.

const _QCHK_MAGIC = (0x51, 0x45, 0x43, 0x48, 0x4b, 0x30, 0x30, 0x31)
const _QCHK_VERSION = UInt32(1)
const _QCHK_HEADER_BYTES = 40
# The least index bytes of a group record and of an entry record, each with a one-byte name.
const _QCHK_MIN_GROUP = 13
const _QCHK_MIN_ENTRY = 23

# The element type of each kind code, in code order.
const _KIND_TYPES = (Float64, Float32, Int64, String)

function _kind(::Type{T}) where {T}
    i = findfirst(==(T), _KIND_TYPES)
    isnothing(i) && throw(ArgumentError(@msg("qchk: no dataset kind for the type $(nameof(T))")))
    return UInt8(i)
end

_elsize(kind::UInt8) = kind == 0x01 || kind == 0x03 ? 8 : kind == 0x02 ? 4 : kind == 0x04 ? 1 : 0

function _kind_name(kind::UInt8)
    kind == 0x01 && return "Float64"
    kind == 0x02 && return "Float32"
    kind == 0x03 && return "Int64"
    return "String"
end

"""
    QChkDataset(x)

A dataset or attribute value of a Q-CHK container: a `Float64`, `Float32` or `Int64` scalar or
array of any rank, or a string. The values are stored as little-endian bytes in column-major
order, so a dataset built from an `Array`, a `view` or a `reshape` of the same values is `==`.
Throws an `ArgumentError` for any other element type and for an array with offset axes.
"""
struct QChkDataset
    kind::UInt8
    dims::Vector{Int}
    bytes::Vector{UInt8}
end

function _pack(A::AbstractArray{T}) where {T}
    bytes = Vector{UInt8}(undef, sizeof(T) * length(A))
    r = reinterpret(T, bytes)
    i = 0
    for x in A
        i += 1
        r[i] = htol(x)
    end
    return bytes
end

QChkDataset(x::T) where {T <: Union{Float64, Float32, Int64}} = QChkDataset(_kind(T), Int[], _pack(T[x]))

function QChkDataset(A::AbstractArray{T}) where {T <: Union{Float64, Float32, Int64}}
    Base.require_one_based_indexing(A)
    return QChkDataset(_kind(T), collect(Int, size(A)), _pack(A))
end

QChkDataset(s::AbstractString) = QChkDataset(0x04, Int[], Vector{UInt8}(codeunits(String(s))))

QChkDataset(x) = throw(ArgumentError("qchk: a dataset holds Float64, Float32 or Int64 values, or a string"))

Base.:(==)(a::QChkDataset, b::QChkDataset) = a.kind == b.kind && a.dims == b.dims && a.bytes == b.bytes

# The index of the first name of `names` that an earlier one repeats, or 0.
function _repeated(names::Vector{String})
    for i in eachindex(names), j in firstindex(names):(i - 1)
        names[i] == names[j] && return i
    end
    return 0
end

function _split(entries::Vector{Pair{String, QChkDataset}})
    return String[first(e) for e in entries], QChkDataset[last(e) for e in entries]
end

function _check_names(what::String, group::String, names::Vector{String})
    all(!isempty, names) || throw(ArgumentError(@msg("qchk: group $(repr(group)) has $(what == "attribute" ? "an" : "a") $(what) with an empty name")))
    i = _repeated(names)
    i == 0 || throw(ArgumentError(@msg("qchk: group $(repr(group)) has two $(what)s named $(repr(names[i]))")))
    return nothing
end

"""
    QChkGroup(name, attributes, datasets)

A group of a Q-CHK container: `attributes` and `datasets` are vectors of `name => QChkDataset`
pairs, and every attribute is a scalar. Names are nonempty and unique within the group's
attributes and within its datasets. Throws an `ArgumentError` otherwise.
"""
struct QChkGroup
    name::String
    attribute_names::Vector{String}
    attributes::Vector{QChkDataset}
    dataset_names::Vector{String}
    datasets::Vector{QChkDataset}
    function QChkGroup(
            name::AbstractString, attributes::Vector{Pair{String, QChkDataset}},
            datasets::Vector{Pair{String, QChkDataset}},
        )
        isempty(name) && throw(ArgumentError("qchk: a group has a nonempty name"))
        an, av = _split(attributes)
        dn, dv = _split(datasets)
        _check_names("attribute", String(name), an)
        _check_names("dataset", String(name), dn)
        for i in eachindex(an)
            isempty(av[i].dims) ||
                throw(ArgumentError(@msg("qchk: attribute $(repr(an[i])) of group $(repr(name)) is not a scalar")))
        end
        return new(String(name), an, av, dn, dv)
    end
end

Base.:(==)(a::QChkGroup, b::QChkGroup) =
    a.name == b.name && a.attribute_names == b.attribute_names && a.attributes == b.attributes &&
    a.dataset_names == b.dataset_names && a.datasets == b.datasets

"""
    QChkContainer(groups)

A Q-CHK container: a vector of `QChkGroup`s with unique names. Throws an `ArgumentError` for a
repeated group name. Written by `write_qchk` and read by `read_qchk`; `==` compares every group,
attribute and dataset, down to the stored bytes.
"""
struct QChkContainer
    groups::Vector{QChkGroup}
    function QChkContainer(groups::Vector{QChkGroup})
        names = String[g.name for g in groups]
        i = _repeated(names)
        i == 0 || throw(ArgumentError(@msg("qchk: two groups are named $(repr(names[i]))")))
        return new(groups)
    end
end

Base.:(==)(a::QChkContainer, b::QChkContainer) = a.groups == b.groups

"""
    qchk_groups(c) -> Vector{String}
    qchk_datasets(c, group) -> Vector{String}
    qchk_attributes(c, group) -> Vector{String}

The names of the groups of `c`, and of the datasets and the attributes of one group, in file
order. The last two throw an `ArgumentError` naming a group that `c` does not have.
"""
qchk_groups(c::QChkContainer) = String[g.name for g in c.groups]
qchk_datasets(c::QChkContainer, group::AbstractString) = copy(_group(c, group).dataset_names)
qchk_attributes(c::QChkContainer, group::AbstractString) = copy(_group(c, group).attribute_names)
@doc (@doc qchk_groups) qchk_datasets
@doc (@doc qchk_groups) qchk_attributes

function _group(c::QChkContainer, group::AbstractString)
    for g in c.groups
        g.name == group && return g
    end
    throw(ArgumentError(@msg("qchk: no group $(repr(group))")))
end

function _entry(names::Vector{String}, values::Vector{QChkDataset}, what::String, group::AbstractString, name::AbstractString)
    for i in eachindex(names)
        names[i] == name && return values[i]
    end
    throw(ArgumentError(@msg("qchk: group $(repr(group)) has no $(what) $(repr(name))")))
end

function _wrong(what::String, group::AbstractString, name::AbstractString, d::QChkDataset, requested::String)
    held = isempty(d.dims) ? _kind_name(d.kind) : @msg("$(_kind_name(d.kind)) of rank $(length(d.dims))")
    throw(ArgumentError(@msg("qchk: $(what) $(repr(string(group, "/", name))) holds $(held), not $(requested)")))
end

function _scalar(d::QChkDataset, ::Type{T}, what::String, group::AbstractString, name::AbstractString) where {T <: Union{Float64, Float32, Int64}}
    (d.kind == _kind(T) && isempty(d.dims)) || _wrong(what, group, name, d, _kind_name(_kind(T)))
    return ltoh(reinterpret(T, d.bytes)[1])::T
end

function _scalar(d::QChkDataset, ::Type{String}, what::String, group::AbstractString, name::AbstractString)
    (d.kind == 0x04 && isempty(d.dims)) || _wrong(what, group, name, d, "String")
    return String(copy(d.bytes))
end

"""
    read_dataset(c, group, name, ::Type{A}) -> A
    read_attribute(c, group, name, ::Type{T}) -> T

The dataset `name` of `group` as an `A` (`Array{T,N}` with `T` one of `Float64`, `Float32` and
`Int64`, or one of those scalar types, or `String`), and the attribute `name` of `group` as a
scalar `T`. The return type is fixed by the last argument. Throws an `ArgumentError` naming
`group/name` when the stored element type or rank differs from the request, and naming the missing
group, dataset or attribute.
"""
function read_dataset(c::QChkContainer, group::AbstractString, name::AbstractString, ::Type{Array{T, N}}) where {T <: Union{Float64, Float32, Int64}, N}
    g = _group(c, group)
    d = _entry(g.dataset_names, g.datasets, "dataset", group, name)
    k = _kind(T)
    (d.kind == k && length(d.dims) == N) || _wrong("dataset", group, name, d, @msg("$(_kind_name(k)) of rank $(N)"))
    out = Array{T, N}(undef, ntuple(i -> d.dims[i], Val(N)))
    r = reinterpret(T, d.bytes)
    for i in eachindex(out)
        out[i] = ltoh(r[i])
    end
    return out
end

function read_dataset(c::QChkContainer, group::AbstractString, name::AbstractString, ::Type{T}) where {T <: Union{Float64, Float32, Int64, String}}
    g = _group(c, group)
    return _scalar(_entry(g.dataset_names, g.datasets, "dataset", group, name), T, "dataset", group, name)
end

function read_attribute(c::QChkContainer, group::AbstractString, name::AbstractString, ::Type{T}) where {T <: Union{Float64, Float32, Int64, String}}
    g = _group(c, group)
    return _scalar(_entry(g.attribute_names, g.attributes, "attribute", group, name), T, "attribute", group, name)
end
@doc (@doc read_dataset) read_attribute

# ---- writing

function _put32(io::Base.IO, x::Integer)
    write(io, htol(UInt32(x)))
    return nothing
end

function _put64(io::Base.IO, x::Integer)
    write(io, htol(UInt64(x)))
    return nothing
end

function _put_name(io::Base.IO, name::String)
    _put32(io, ncodeunits(name))
    write(io, codeunits(name))
    return nothing
end

_entry_bytes(name::String, d::QChkDataset) = 4 + ncodeunits(name) + 2 + 8 * length(d.dims) + 16

function _index_bytes(c::QChkContainer)
    n = 0
    for g in c.groups
        n += 12 + ncodeunits(g.name)
        for i in eachindex(g.attributes)
            n += _entry_bytes(g.attribute_names[i], g.attributes[i])
        end
        for i in eachindex(g.datasets)
            n += _entry_bytes(g.dataset_names[i], g.datasets[i])
        end
    end
    return n
end

function _payload_bytes(c::QChkContainer)
    n = 0
    for g in c.groups
        n += sum(d -> length(d.bytes), g.attributes; init = 0) + sum(d -> length(d.bytes), g.datasets; init = 0)
    end
    return n
end

# Writes the index records of `names`/`ds` and returns the offset after their payloads.
function _put_entries(io::Base.IO, names::Vector{String}, ds::Vector{QChkDataset}, offset::Int)
    for i in eachindex(names)
        d = ds[i]
        _put_name(io, names[i])
        write(io, d.kind)
        write(io, UInt8(length(d.dims)))
        for e in d.dims
            _put64(io, e)
        end
        _put64(io, offset)
        _put64(io, length(d.bytes))
        offset += length(d.bytes)
    end
    return offset
end

"""
    write_qchk(io_or_path, c::QChkContainer) -> nothing

Writes the container `c` in the Q-CHK format: a header, an index of every group, attribute and
dataset, and the values, all little-endian. Throws an `ArgumentError` for a rank above 255.
"""
function write_qchk(io::Base.IO, c::QChkContainer)
    for g in c.groups, d in g.datasets
        length(d.dims) <= 255 || throw(ArgumentError(@msg("qchk: a dataset of rank $(length(d.dims)) exceeds the format's 255")))
    end
    index = _index_bytes(c)
    write(io, collect(UInt8, _QCHK_MAGIC))
    _put32(io, _QCHK_VERSION)
    _put32(io, 0)
    _put64(io, length(c.groups))
    _put64(io, index)
    _put64(io, _QCHK_HEADER_BYTES + index + _payload_bytes(c))
    offset = _QCHK_HEADER_BYTES + index
    for g in c.groups
        _put_name(io, g.name)
        _put32(io, length(g.attributes))
        _put32(io, length(g.datasets))
        offset = _put_entries(io, g.attribute_names, g.attributes, offset)
        offset = _put_entries(io, g.dataset_names, g.datasets, offset)
    end
    for g in c.groups
        for d in g.attributes
            write(io, d.bytes)
        end
        for d in g.datasets
            write(io, d.bytes)
        end
    end
    return nothing
end

function write_qchk(path::AbstractString, c::QChkContainer)
    tmp = String(path) * ".tmp"
    io = open(tmp, "w")
    try
        try
            write_qchk(io, c)
        finally
            close(io)
        end
        Base.rename(tmp, path)
    catch
        rm(tmp; force = true)
        rethrow()
    end
    return nothing
end

# ---- reading

_fail(source::AbstractString, msg::String) = throw(InputError(source, 0, msg))

# Little-endian unsigned integers at the 1-based position `pos`; the caller has checked the bounds.
function _le(bytes::Vector{UInt8}, pos::Int, n::Int)
    x = UInt64(0)
    for k in 0:(n - 1)
        x |= UInt64(bytes[pos + k]) << (8k)
    end
    return x
end

# A little-endian integer of `n` bytes at `pos` inside the index, which ends at `last`.
function _index_int(bytes::Vector{UInt8}, pos::Int, last::Int, n::Int, source::AbstractString)
    pos + n - 1 <= last || _fail(source, "qchk: the index ends inside a record")
    x = _le(bytes, pos, n)
    x <= typemax(Int) || _fail(source, @msg("qchk: the index holds the number $(x), above 2^63 - 1"))
    return Int(x), pos + n
end

function _index_name(bytes::Vector{UInt8}, pos::Int, last::Int, source::AbstractString)
    n, pos = _index_int(bytes, pos, last, 4, source)
    n >= 1 || _fail(source, "qchk: the index holds an empty name")
    pos + n - 1 <= last || _fail(source, "qchk: the index ends inside a name")
    name = String(bytes[pos:(pos + n - 1)])
    isvalid(name) || _fail(source, "qchk: the index holds a name that is not UTF-8")
    return name, pos + n
end

function _index_entries(
        bytes::Vector{UInt8}, pos::Int, last::Int, count::Int, attribute::Bool, running::Int, file_len::Int,
        source::AbstractString,
    )
    what = attribute ? "attribute" : "dataset"
    count <= (last + 1 - pos) ÷ _QCHK_MIN_ENTRY ||
        _fail(source, @msg("qchk: the index announces $(count) $(what)s, more than its remaining bytes can hold"))
    names = String[]
    ds = QChkDataset[]
    for _ in 1:count
        name, pos = _index_name(bytes, pos, last, source)
        pos + 1 <= last || _fail(source, "qchk: the index ends inside a record")
        kind = bytes[pos]
        rank = Int(bytes[pos + 1])
        pos += 2
        _elsize(kind) > 0 || _fail(source, @msg("qchk: $(what) $(repr(name)) has the unknown kind $(kind)"))
        attribute && rank > 0 && _fail(source, @msg("qchk: attribute $(repr(name)) is not a scalar"))
        kind == 0x04 && rank > 0 && _fail(source, @msg("qchk: string $(what) $(repr(name)) has a rank"))
        dims = Int[]
        numel = 1
        for _ in 1:rank
            e, pos = _index_int(bytes, pos, last, 8, source)
            push!(dims, e)
            numel = e == 0 ? 0 : (numel > typemax(Int) ÷ e ? typemax(Int) : numel * e)
        end
        offset, pos = _index_int(bytes, pos, last, 8, source)
        nbytes, pos = _index_int(bytes, pos, last, 8, source)
        offset == running ||
            _fail(source, @msg("qchk: $(what) $(repr(name)) records its values at byte $(offset), not at byte $(running) where the previous ones end"))
        nbytes <= file_len - offset ||
            _fail(source, @msg("qchk: $(what) $(repr(name)) has its values outside the payload"))
        expected = numel > typemax(Int) ÷ _elsize(kind) ? -1 : numel * _elsize(kind)
        kind == 0x04 || nbytes == expected ||
            _fail(source, @msg("qchk: $(what) $(repr(name)) records $(nbytes) bytes, not those of its extents"))
        kind == 0x04 && !isvalid(String(bytes[(offset + 1):(offset + nbytes)])) &&
            _fail(source, @msg("qchk: string $(what) $(repr(name)) is not UTF-8"))
        push!(names, name)
        push!(ds, QChkDataset(kind, dims, bytes[(offset + 1):(offset + nbytes)]))
        running += nbytes
    end
    i = _repeated(names)
    i == 0 || _fail(source, @msg("qchk: two $(what)s are named $(repr(names[i]))"))
    return names, ds, pos, running
end

"""
    read_qchk(io_or_path_or_bytes; source) -> QChkContainer

Reads a Q-CHK file. `source` names the input in errors (the path, or `"<stream>"`). Throws an
`InputError` of line 0 whose message starts with `qchk: ` for a file that is shorter than its
header records ("truncated"), longer, of another magic number, version or flags, or whose index
or payload is inconsistent; nothing is read as a default.
"""
function read_qchk(bytes::Vector{UInt8}; source::AbstractString = "<stream>")
    n = length(bytes)
    n >= 8 || _fail(source, @msg("qchk: truncated file: $(n) bytes, the magic number alone is 8"))
    for k in 1:8
        bytes[k] == _QCHK_MAGIC[k] || _fail(source, "qchk: not a Q-CHK file, the magic number QECHK001 is missing")
    end
    n >= _QCHK_HEADER_BYTES ||
        _fail(source, @msg("qchk: truncated file: $(n) bytes, the header is $(_QCHK_HEADER_BYTES)"))
    version = _le(bytes, 9, 4)
    version == _QCHK_VERSION || _fail(source, @msg("qchk: unknown version $(version), this reader reads $(_QCHK_VERSION)"))
    flags = _le(bytes, 13, 4)
    flags == 0 || _fail(source, @msg("qchk: unknown flags $(flags)"))
    ngroups = _le(bytes, 17, 8)
    index_len = _le(bytes, 25, 8)
    file_len = _le(bytes, 33, 8)
    file_len >= _QCHK_HEADER_BYTES && file_len <= typemax(Int) && index_len <= file_len - _QCHK_HEADER_BYTES ||
        _fail(source, "qchk: the header records an index that does not fit in the file")
    n >= file_len || _fail(source, @msg("qchk: truncated file: the header records $(file_len) bytes, the file has $(n)"))
    n == file_len || _fail(source, @msg("qchk: the file has $(n - Int(file_len)) bytes past the $(file_len) its header records"))
    first = _QCHK_HEADER_BYTES + 1
    last = _QCHK_HEADER_BYTES + Int(index_len)
    ngroups <= (last + 1 - first) ÷ _QCHK_MIN_GROUP ||
        _fail(source, @msg("qchk: the header announces $(ngroups) groups, more than the index can hold"))
    groups = QChkGroup[]
    pos = first
    running = last
    for _ in 1:Int(ngroups)
        name, pos = _index_name(bytes, pos, last, source)
        na, pos = _index_int(bytes, pos, last, 4, source)
        nd, pos = _index_int(bytes, pos, last, 4, source)
        an, av, pos, running = _index_entries(bytes, pos, last, na, true, running, Int(file_len), source)
        dn, dv, pos, running = _index_entries(bytes, pos, last, nd, false, running, Int(file_len), source)
        push!(groups, QChkGroup(name, Pair{String, QChkDataset}[an[i] => av[i] for i in eachindex(an)], Pair{String, QChkDataset}[dn[i] => dv[i] for i in eachindex(dn)]))
    end
    pos == last + 1 || _fail(source, @msg("qchk: the index has $(last + 1 - pos) bytes past its last group"))
    running == file_len || _fail(source, @msg("qchk: the payload holds $(file_len - running) bytes that no entry records"))
    names = String[g.name for g in groups]
    i = _repeated(names)
    i == 0 || _fail(source, @msg("qchk: two groups are named $(repr(names[i]))"))
    return QChkContainer(groups)
end

# The remaining bytes of `io`, read in chunks: `read(io)` on an `IOStream` boxes the `Union` field of
# the `StatStruct` it builds.
function _read_bytes(io::Base.IO)
    data = UInt8[]
    chunk = Vector{UInt8}(undef, 65536)
    while !eof(io)
        k = readbytes!(io, chunk)
        append!(data, view(chunk, 1:k))
    end
    return data
end

read_qchk(io::Base.IO; source::AbstractString = "<stream>") = read_qchk(_read_bytes(io); source)

function read_qchk(path::AbstractString)
    io = open(path)
    try
        return read_qchk(io; source = path)
    finally
        close(io)
    end
end
