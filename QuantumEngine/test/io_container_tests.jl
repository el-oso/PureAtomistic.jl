@testmodule QChkFiles begin
    using QuantumEngine.IO: QChkDataset, QChkGroup, QChkContainer, write_qchk, read_qchk

    const Entries = Vector{Pair{String, QChkDataset}}

    # One group of every dataset type and shape, and a second group with no entries.
    function sample()
        scf = QChkGroup(
            "scf",
            Entries(["energy" => QChkDataset(-76.0267), "label" => QChkDataset("rhf, η"), "n_iter" => QChkDataset(12), "single" => QChkDataset(1.5f0)]),
            Entries(
                [
                    "density" => QChkDataset([1.0 0.5; 0.5 2.0]),
                    "energies" => QChkDataset([-20.5, -1.3, 0.2]),
                    "coefficients32" => QChkDataset(Float32[1 2 3; 4 5 6]),
                    "cube" => QChkDataset(reshape(collect(1.0:24.0), 2, 3, 4)),
                    "shells" => QChkDataset([3, 1, 4, 1, 5]),
                    "name" => QChkDataset("water"),
                    "empty" => QChkDataset(zeros(0, 3)),
                ]
            ),
        )
        return QChkContainer([scf, QChkGroup("geometry", Entries(), Entries())])
    end

    bytes(c) = (io = IOBuffer(); write_qchk(io, c); take!(io))
    load(b; source = "t.qchk") = read_qchk(IOBuffer(b); source)
end

@testitem "container: round trip" setup = [QChkFiles] begin
    using QuantumEngine.IO: write_qchk, read_qchk, read_dataset, read_attribute, qchk_groups, qchk_datasets, qchk_attributes
    c = QChkFiles.sample()
    back = QChkFiles.load(QChkFiles.bytes(c))
    @test back == c
    @test qchk_groups(back) == ["scf", "geometry"]
    @test qchk_datasets(back, "scf") == ["density", "energies", "coefficients32", "cube", "shells", "name", "empty"]
    @test qchk_attributes(back, "scf") == ["energy", "label", "n_iter", "single"]
    @test isempty(qchk_datasets(back, "geometry"))
    # Every value reads back exactly, with the return type fixed by the requested type.
    @test read_dataset(back, "scf", "density", Matrix{Float64}) == [1.0 0.5; 0.5 2.0]
    @test read_dataset(back, "scf", "energies", Vector{Float64}) == [-20.5, -1.3, 0.2]
    @test read_dataset(back, "scf", "coefficients32", Matrix{Float32}) == Float32[1 2 3; 4 5 6]
    @test read_dataset(back, "scf", "cube", Array{Float64, 3}) == reshape(collect(1.0:24.0), 2, 3, 4)
    @test read_dataset(back, "scf", "shells", Vector{Int}) == [3, 1, 4, 1, 5]
    @test read_dataset(back, "scf", "name", String) == "water"
    @test size(read_dataset(back, "scf", "empty", Matrix{Float64})) == (0, 3)
    @test read_attribute(back, "scf", "energy", Float64) === -76.0267
    @test read_attribute(back, "scf", "label", String) == "rhf, η"
    @test read_attribute(back, "scf", "n_iter", Int) === 12
    @test read_attribute(back, "scf", "single", Float32) === 1.5f0
    @test (@inferred read_dataset(back, "scf", "density", Matrix{Float64})) isa Matrix{Float64}
    @test (@inferred read_dataset(back, "scf", "shells", Vector{Int})) isa Vector{Int}
    @test (@inferred read_attribute(back, "scf", "energy", Float64)) isa Float64
    # A file path and a byte vector read the same container; a NaN and an infinity survive as bits.
    path = tempname()
    try
        write_qchk(path, c)
        @test read_qchk(path) == c
    finally
        rm(path; force = true)
    end
    @test read_qchk(QChkFiles.bytes(c)) == c
    special = QuantumEngine.IO.QChkContainer(
        [QuantumEngine.IO.QChkGroup("g", QChkFiles.Entries(), QChkFiles.Entries(["x" => QuantumEngine.IO.QChkDataset([NaN, Inf, -0.0])]))]
    )
    sb = read_dataset(QChkFiles.load(QChkFiles.bytes(special)), "g", "x", Vector{Float64})
    @test isnan(sb[1]) && sb[2] == Inf && sb[3] === -0.0
    @test !(special == QChkFiles.sample())
end

@testitem "container: byte layout" setup = [QChkFiles] begin
    using QuantumEngine.IO: QChkDataset, QChkGroup, QChkContainer
    c = QChkContainer([QChkGroup("g", QChkFiles.Entries(["a" => QChkDataset(7)]), QChkFiles.Entries(["x" => QChkDataset(Float32[1, 2])]))])
    expected = vcat(
        codeunits("QECHK001"),
        [1, 0, 0, 0], [0, 0, 0, 0], [1, 0, 0, 0, 0, 0, 0, 0], # version, flags, groups
        [67, 0, 0, 0, 0, 0, 0, 0], [123, 0, 0, 0, 0, 0, 0, 0], # index length, file length
        [1, 0, 0, 0], [0x67], [1, 0, 0, 0], [1, 0, 0, 0], # group "g": 1 attribute, 1 dataset
        [1, 0, 0, 0], [0x61], [3, 0], [107, 0, 0, 0, 0, 0, 0, 0], [8, 0, 0, 0, 0, 0, 0, 0], # attribute a: Int64 at 107
        [1, 0, 0, 0], [0x78], [2, 1], [2, 0, 0, 0, 0, 0, 0, 0], [115, 0, 0, 0, 0, 0, 0, 0], [8, 0, 0, 0, 0, 0, 0, 0],
        [7, 0, 0, 0, 0, 0, 0, 0], # payload: the Int64 7
        [0, 0, 0x80, 0x3f, 0, 0, 0, 0x40], # the Float32 values 1 and 2
    )
    @test QChkFiles.bytes(c) == UInt8.(expected)
end

@testitem "container: wrong type" setup = [QChkFiles] begin
    using QuantumEngine.IO: read_dataset, read_attribute
    c = QChkFiles.load(QChkFiles.bytes(QChkFiles.sample()))
    @test_throws "qchk: dataset \"scf/density\" holds Float64 of rank 2, not Float32 of rank 2" read_dataset(c, "scf", "density", Matrix{Float32})
    @test_throws "qchk: dataset \"scf/density\" holds Float64 of rank 2, not Float64 of rank 1" read_dataset(c, "scf", "density", Vector{Float64})
    @test_throws "qchk: dataset \"scf/density\" holds Float64 of rank 2, not Float64" read_dataset(c, "scf", "density", Float64)
    @test_throws "qchk: dataset \"scf/shells\" holds Int64 of rank 1, not Float64 of rank 1" read_dataset(c, "scf", "shells", Vector{Float64})
    @test_throws "qchk: dataset \"scf/name\" holds String, not Int64" read_dataset(c, "scf", "name", Int)
    @test_throws "qchk: dataset \"scf/name\" holds String, not Float64 of rank 1" read_dataset(c, "scf", "name", Vector{Float64})
    @test_throws "qchk: attribute \"scf/energy\" holds Float64, not Float32" read_attribute(c, "scf", "energy", Float32)
    @test_throws "qchk: attribute \"scf/label\" holds String, not Float64" read_attribute(c, "scf", "label", Float64)
    @test_throws "qchk: no group \"nope\"" read_dataset(c, "nope", "density", Matrix{Float64})
    @test_throws "qchk: group \"scf\" has no dataset \"nope\"" read_dataset(c, "scf", "nope", Matrix{Float64})
    @test_throws "qchk: group \"scf\" has no dataset \"nope\"" read_dataset(c, "scf", "nope", Float64)
    @test_throws "qchk: group \"scf\" has no attribute \"nope\"" read_attribute(c, "scf", "nope", Float64)
    @test_throws "qchk: no group \"nope\"" QuantumEngine.IO.qchk_datasets(c, "nope")
end

@testitem "container: truncated file" setup = [QChkFiles] begin
    using QuantumEngine.IO: InputError
    b = QChkFiles.bytes(QChkFiles.sample())
    # Every proper prefix throws, and says the file is truncated.
    errs = map(0:(length(b) - 1)) do n
        try
            QChkFiles.load(b[1:n])
            nothing
        catch err
            err
        end
    end
    bad_type = [n for (n, e) in zip(0:(length(b) - 1), errs) if !(e isa QuantumEngine.Errors.InputError)]
    @test isempty(bad_type)
    bad_fields = [n for (n, e) in zip(0:(length(b) - 1), errs) if !(e.source == "t.qchk" && iszero(e.line) && occursin("qchk: truncated file", e.msg))]
    @test isempty(bad_fields)
    @test_throws "qchk: truncated file: the header records $(length(b)) bytes, the file has $(length(b) - 1)" QChkFiles.load(b[1:(end - 1)])
    @test_throws "qchk: truncated file: 3 bytes, the magic number alone is 8" QChkFiles.load(b[1:3])
    @test_throws "qchk: truncated file: 20 bytes, the header is 40" QChkFiles.load(b[1:20])
    @test_throws "qchk: the file has 2 bytes past the $(length(b)) its header records" QChkFiles.load([b; 0x00; 0x00])
end

@testitem "container: construction errors" setup = [QChkFiles] begin
    using QuantumEngine.IO: QChkDataset, QChkGroup, QChkContainer
    E = QChkFiles.Entries
    @test_throws "qchk: a dataset holds Float64, Float32 or Int64 values, or a string" QChkDataset(Int32(1))
    @test_throws "qchk: a dataset holds Float64, Float32 or Int64 values, or a string" QChkDataset(Int32[1, 2])
    @test_throws "qchk: a group has a nonempty name" QChkGroup("", E(), E())
    @test_throws "qchk: group \"g\" has a dataset with an empty name" QChkGroup("g", E(), E(["" => QChkDataset(1.0)]))
    @test_throws "qchk: group \"g\" has an attribute with an empty name" QChkGroup("g", E(["" => QChkDataset(1.0)]), E())
    @test_throws "qchk: group \"g\" has two datasets named \"x\"" QChkGroup("g", E(), E(["x" => QChkDataset(1.0), "x" => QChkDataset(2.0)]))
    @test_throws "qchk: group \"g\" has two attributes named \"x\"" QChkGroup("g", E(["x" => QChkDataset(1.0), "x" => QChkDataset(2.0)]), E())
    @test_throws "qchk: attribute \"x\" of group \"g\" is not a scalar" QChkGroup("g", E(["x" => QChkDataset([1.0, 2.0])]), E())
    g = QChkGroup("g", E(), E())
    @test_throws "qchk: two groups are named \"g\"" QChkContainer([g, g])
    # A same name in an attribute and a dataset is allowed.
    @test QChkGroup("g", E(["x" => QChkDataset(1.0)]), E(["x" => QChkDataset(2.0)])) isa QChkGroup
    # A dataset above the format's rank limit cannot be written.
    deep = QChkDataset(zeros(Float64, ntuple(_ -> 1, 256)...))
    c = QChkContainer([QChkGroup("g", E(), E(["x" => deep]))])
    @test_throws "qchk: a dataset of rank 256 exceeds the format's 255" QChkFiles.bytes(c)
    # Inequality in each field.
    d = QChkDataset([1.0, 2.0])
    @test d != QChkDataset([1.0, 3.0])
    @test d != QChkDataset([1.0f0, 2.0f0])
    @test d != QChkDataset(reshape([1.0, 2.0], 1, 2))
    @test QChkGroup("g", E(), E(["x" => d])) != QChkGroup("h", E(), E(["x" => d]))
end

@testitem "container: array axes" setup = [QChkFiles] begin
    using QuantumEngine.IO: QChkDataset, QChkGroup, QChkContainer, read_dataset
    using OffsetArrays: OffsetArray
    A = [1.0 2.0 3.0; 4.0 5.0 6.0; 7.0 8.0 9.0]
    # A view, a permuted array and a reshape store their values in column-major order of their own axes.
    @test QChkDataset(view(A, 1:2, 2:3)) == QChkDataset([2.0 3.0; 5.0 6.0])
    @test QChkDataset(reshape(A, 9)) == QChkDataset(vec(A))
    @test QChkDataset(PermutedDimsArray(A, (2, 1))) == QChkDataset(copy(transpose(A)))
    @test QChkDataset(view(A, :, 2)) == QChkDataset(A[:, 2])
    @test QChkDataset(1:3) == QChkDataset([1, 2, 3])
    c = QChkContainer([QChkGroup("g", QChkFiles.Entries(), QChkFiles.Entries(["x" => QChkDataset(view(A, 2:3, 1:2))]))])
    @test read_dataset(QChkFiles.load(QChkFiles.bytes(c)), "g", "x", Matrix{Float64}) == A[2:3, 1:2]
    @test_throws "offset arrays are not supported" QChkDataset(OffsetArray(A, 0:2, 1:3))
end

@testitem "container: malformed file" setup = [QChkFiles] begin
    using QuantumEngine.IO: QChkDataset, QChkGroup, QChkContainer
    E = QChkFiles.Entries
    # Byte offsets of `good` (0-based): header 0-39; group "g" 40-52; attribute "a" 53-75 (kind 58,
    # rank 59, payload offset 60, byte count 68); dataset "x" 76-106 (kind 81, rank 82, extent 83,
    # payload offset 91, byte count 99); dataset "s" 107-129 (kind 112, rank 113); payload 130-147.
    c = QChkContainer([QChkGroup("g", E(["a" => QChkDataset(7)]), E(["x" => QChkDataset(Float32[1, 2]), "s" => QChkDataset("hi")]))])
    good = QChkFiles.bytes(c)
    @test length(good) == 148
    @test QChkFiles.load(good) == c
    function patched(offset, value; width = 1)
        b = copy(good)
        for k in 0:(width - 1)
            b[offset + 1 + k] = UInt8((value >> (8k)) & 0xff)
        end
        return b
    end
    bad(offset, value, msg; width = 1) = @test_throws msg QChkFiles.load(patched(offset, value; width))
    bad(0, UInt8('X'), "qchk: not a Q-CHK file, the magic number QECHK001 is missing")
    bad(7, UInt8('2'), "qchk: not a Q-CHK file")
    bad(8, 2, "qchk: unknown version 2, this reader reads 1")
    bad(12, 1, "qchk: unknown flags 1")
    # Header lengths.
    bad(16, 2, "qchk: the index ends inside a record")
    bad(16, 1_000_000, "qchk: the header announces 1000000 groups, more than the index can hold"; width = 4)
    bad(24, 9999, "qchk: the header records an index that does not fit in the file"; width = 4)
    bad(32, 10, "qchk: the header records an index that does not fit in the file")
    bad(24, 1, "qchk: the header announces 1 groups, more than the index can hold")
    bad(24, 87, "qchk: attribute \"a\" records its values at byte 130, not at byte 127")
    # The group record.
    bad(40, 0, "qchk: the index holds an empty name"; width = 4)
    bad(40, 200, "qchk: the index ends inside a name"; width = 4)
    bad(44, 0xff, "qchk: the index holds a name that is not UTF-8")
    bad(45, 1_000, "qchk: the index announces 1000 attributes, more than its remaining bytes can hold"; width = 4)
    bad(49, 1_000, "qchk: the index announces 1000 datasets, more than its remaining bytes can hold"; width = 4)
    # The attribute and dataset records.
    bad(58, 9, "qchk: attribute \"a\" has the unknown kind 9")
    bad(58, 0, "qchk: attribute \"a\" has the unknown kind 0")
    bad(59, 1, "qchk: attribute \"a\" is not a scalar")
    bad(60, 20, "qchk: attribute \"a\" records its values at byte 20, not at byte 130 where the previous ones end"; width = 8)
    bad(60, 1_000_000, "qchk: attribute \"a\" records its values at byte 1000000, not at byte 130"; width = 8)
    bad(91, 130, "qchk: dataset \"x\" records its values at byte 130, not at byte 138 where the previous ones end"; width = 8)
    bad(122, 100, "qchk: dataset \"s\" has its values outside the payload"; width = 8)
    bad(68, 4, "qchk: attribute \"a\" records 4 bytes, not those of its extents"; width = 8)
    bad(68, 0xffffffffffffffff, "qchk: the index holds the number 18446744073709551615, above 2^63 - 1"; width = 8)
    bad(81, 4, "qchk: string dataset \"x\" has a rank")
    bad(83, 3, "qchk: dataset \"x\" records 8 bytes, not those of its extents"; width = 8)
    bad(83, 0x7fffffffffffffff, "qchk: dataset \"x\" records 8 bytes, not those of its extents"; width = 8)
    bad(83, 0, "qchk: dataset \"x\" records 8 bytes, not those of its extents"; width = 8)
    bad(147, 0xff, "qchk: string dataset \"s\" is not UTF-8")
    # An index that holds bytes past its last group: four padding bytes after the index, every
    # payload offset and both lengths raised by four.
    padded = [good[1:130]; zeros(UInt8, 4); good[131:end]]
    for off in (24, 32, 60, 91, 114)
        padded[off + 1] += 4
    end
    @test_throws "qchk: the index has 4 bytes past its last group" QChkFiles.load(padded)
    # A payload with bytes that no entry records.
    extra = [good; zeros(UInt8, 4)]
    extra[33] += 4
    @test_throws "qchk: the payload holds 4 bytes that no entry records" QChkFiles.load(extra)
    # An index that ends right after the name of its last entry.
    long = "a"^30
    c2 = QChkContainer([QChkGroup("g", E(), E([long => QChkDataset(1.0)]))])
    b2 = QChkFiles.bytes(c2)
    @test QChkFiles.load(b2) == c2
    b2[25] = 4 + 1 + 4 + 4 + 4 + 30
    @test_throws "qchk: the index ends inside a record" QChkFiles.load(b2)
    # Two attributes, two datasets or two groups of one name.

    function renamed(b, from, to)
        i = first(findfirst(codeunits(from), b))
        b = copy(b)
        b[i:(i + length(from) - 1)] .= codeunits(to)
        return b
    end
    attrs = QChkFiles.bytes(QChkContainer([QChkGroup("g", E(["aa" => QChkDataset(1.0), "ab" => QChkDataset(2.0)]), E())]))
    @test_throws "qchk: two attributes are named \"aa\"" QChkFiles.load(renamed(attrs, "ab", "aa"))
    dsets = QChkFiles.bytes(QChkContainer([QChkGroup("g", E(), E(["aa" => QChkDataset(1.0), "ab" => QChkDataset(2.0)]))]))
    @test_throws "qchk: two datasets are named \"aa\"" QChkFiles.load(renamed(dsets, "ab", "aa"))
    groups = QChkFiles.bytes(QChkContainer([QChkGroup("aa", E(), E()), QChkGroup("bb", E(), E())]))
    @test_throws "qchk: two groups are named \"aa\"" QChkFiles.load(renamed(groups, "bb", "aa"))
end

@testitem "container: extent overflow" setup = [QChkFiles] begin
    using QuantumEngine.IO: QChkDataset, QChkGroup, QChkContainer, read_dataset
    E = QChkFiles.Entries
    one(d) = QChkFiles.bytes(QChkContainer([QChkGroup("g", E(), E(["x" => d]))]))
    # Group "g" ends at byte 53 and dataset "x" at 58; the rank is at byte 59, the extents follow, then
    # the payload offset and byte count.
    function patched(b, offset, value)
        b = copy(b)
        for k in 0:7
            b[offset + 1 + k] = UInt8((value >> (8k)) & 0xff)
        end
        return b
    end
    # The product of the extents wraps to zero once multiplied by the element size: a record of
    # 2^62 values and no bytes is rejected.
    b = one(QChkDataset(zeros(2, 2)))
    b = patched(patched(patched(b, 60, 2^31), 68, 2^31), 84, 0)
    @test_throws "qchk: dataset \"x\" records 0 bytes, not those of its extents" QChkFiles.load(b)
    b = one(QChkDataset(zeros(Float32, 2)))
    b = patched(patched(b, 60, 2^62), 76, 0)
    @test_throws "qchk: dataset \"x\" records" QChkFiles.load(b)
    # A zero extent beside a huge one holds no values, whichever comes first: the product saturates
    # and then meets the zero, or meets the zero first.
    b = patched(one(QChkDataset(zeros(0, 2))), 68, 2^62)
    c = QChkFiles.load(b)
    @test size(read_dataset(c, "g", "x", Matrix{Float64})) == (0, 2^62)
    b = patched(one(QChkDataset(zeros(2, 0))), 60, 2^62)
    c = QChkFiles.load(b)
    @test size(read_dataset(c, "g", "x", Matrix{Float64})) == (2^62, 0)
    b = patched(patched(one(QChkDataset(zeros(2, 2, 0))), 60, 2^62), 68, 2^62)
    c = QChkFiles.load(b)
    @test size(read_dataset(c, "g", "x", Array{Float64, 3})) == (2^62, 2^62, 0)
end

@testitem "container: chunked reads and files" setup = [QChkFiles] begin
    using QuantumEngine.IO: QChkDataset, QChkGroup, QChkContainer, write_qchk, read_qchk
    E = QChkFiles.Entries
    # Files longer than one 65536-byte read chunk, of sizes that are not multiples of it.
    for n in (9_000, 17_001)
        v = collect(range(0.0, 1.0; length = n))
        c = QChkContainer([QChkGroup("g", E(), E(["x" => QChkDataset(v)]))])
        b = QChkFiles.bytes(c)
        @test length(b) > 65536 && length(b) % 65536 != 0
        @test read_qchk(IOBuffer(b)) == c
        path = tempname()
        try
            write_qchk(path, c)
            @test read_qchk(path) == c
            @test filesize(path) == length(b)
        finally
            rm(path; force = true)
        end
    end
    # An empty file is a truncated one.
    path = tempname()
    try
        write(path, UInt8[])
        e = try
            read_qchk(path)
        catch err
            err
        end
        @test e isa QuantumEngine.Errors.InputError && e.source == path && occursin("qchk: truncated file: 0 bytes", e.msg)
    finally
        rm(path; force = true)
    end
    # A failed write leaves an earlier file in place and no temporary file behind.
    good = QChkContainer([QChkGroup("g", E(), E(["x" => QChkDataset([1.0])]))])
    deep = QChkContainer([QChkGroup("g", E(), E(["x" => QChkDataset(zeros(Float64, ntuple(_ -> 1, 256)...))]))])
    path = tempname()
    try
        write_qchk(path, good)
        @test_throws "qchk: a dataset of rank 256" write_qchk(path, deep)
        @test read_qchk(path) == good
        @test !ispath(path * ".tmp")
    finally
        rm(path; force = true)
    end
    # A rename that fails (the target is a directory) leaves no temporary file either.
    dir = mktempdir()
    try
        @test_throws "illegal operation on a directory" write_qchk(dir, good)
        @test !ispath(dir * ".tmp")
    finally
        rm(dir; recursive = true, force = true)
    end
end

@testitem "container: kind codes" begin
    # The code of each element type of the format.
    kinds = Any[Float64, Float32, Int64, String]
    @test [QuantumEngine.IO._kind(T) for T in kinds] == [0x01, 0x02, 0x03, 0x04]
    @test_throws "qchk: no dataset kind for the type Float16" QuantumEngine.IO._kind(Float16)
end
