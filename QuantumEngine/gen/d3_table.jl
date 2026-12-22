# Writes `src/dispersion/d3_table.jl`, the reference data of the D3 dispersion correction. Run from the repository root:
#
#     julia --project=QuantumEngine/gen QuantumEngine/gen/d3_table.jl <folder with the downloads> [outfile]
#
# With no second argument the table is written to `QuantumEngine/src/dispersion/d3_table.jl`. The folder holds the files of
# `DOWNLOADS`, each checked against its SHA-256; `src/dispersion/NOTICE` names their origin and licenses. The item "d3: generator"
# compares this script's output with that file byte for byte when `QUANTUMENGINE_D3_DOWNLOADS` names the folder.
#
# The values are those of tad-dftd3 and tad-mctc (Apache-2.0). SCINE Utilities (BSD-3-Clause) holds an independent copy, against which
# every number written is checked.
using SHA: sha256

# The file, its address and its SHA-256.
const DOWNLOADS = (
    ("reference-c6.pt", "github.com/dftd3/tad-dftd3 at d74ed354, src/tad_dftd3/reference-c6.pt", "81cf0f16c5558b55f53647b2e90d98b78eefeca40a9efbf2fc7b4b425493de5f"),
    ("reference.py", "github.com/dftd3/tad-dftd3 at d74ed354, src/tad_dftd3/reference.py", "35b871f8cb4c5610455d0345a8caa0745cb916bb2fe765f61718f81cf512e613"),
    ("r4r2.py", "github.com/dftd3/tad-dftd3 at d74ed354, src/tad_dftd3/data/r4r2.py", "c7273309170e109c9b2f06c930cd2e36a076f50d9579cf8110339f15fbbc26e4"),
    ("radii.py", "github.com/tad-mctc/tad-mctc at 58aae4a2, src/tad_mctc/data/radii.py", "4c1faca8695508c2af9c3817a8c6d0f7d0e72f26c8c0a9de80caf8132f1cac2b"),
    ("Dftd3ReferencePairs.h", "github.com/qcscine/utilities at 0919d27f, src/Utils/Utils/Dftd3/Dftd3ReferencePairs.h", "74ee39c956756af3418cdabceb6b87ead0d14297d2b36b67aa6bd346e6ea2bc2"),
    ("Dftd3Parameters.h", "github.com/qcscine/utilities at 0919d27f, src/Utils/Utils/Dftd3/Dftd3Parameters.h", "f891f777958bd254508c3ace692ba456bb00a35f1a9428fde2428c43beb9959f"),
)

# The table ends at radon: above it tad-dftd3 has newer values than the published method and than SCINE.
const ZMAX = 86
const REFERENCES = 237
# The length unit of both copies' radii in bohr (CODATA 2010), used for the comparison only.
const ANGSTROM_2010 = 1 / 0.52917721092

function checked(dir, name)
    path = joinpath(dir, name)
    i = findfirst(d -> d[1] == name, DOWNLOADS)
    sum = bytes2hex(open(sha256, path))
    sum == DOWNLOADS[i][3] || error("$path has the SHA-256 $sum, not that of $(DOWNLOADS[i][2])")
    return path
end

# The decimal numbers of `text` in order.
numbers(text) = [parse(Float64, m.match) for m in eachmatch(r"[+-]?\d+\.\d+", text)]

# The text of the first list opened after `start`, without its comments.
function list_after(text, start)
    i = findfirst(start, text)
    isnothing(i) && error("no list starts with $(repr(start))")
    a = findnext('[', text, last(i))
    b = a
    depth = 1
    while depth > 0
        b = nextind(text, b)
        depth += (text[b] == '[') - (text[b] == ']')
    end
    return replace(text[a:b], r"#[^\n]*" => "")
end

# The coordination numbers of the references of each element: 7 per element from Z = 0 on, −1 for none.
function coordination_numbers(dir)
    v = numbers(list_after(read(checked(dir, "reference.py"), String), "torch.tensor("))
    iszero(rem(length(v), 7)) || error("the coordination numbers are not rows of 7")
    return [filter(>=(0), v[(7Z + 1):(7Z + 7)]) for Z in 1:ZMAX]
end

# `C6[j, i, Z2, Z1]` for the references `i` of `Z1` and `j` of `Z2`, the elements counted from 0 in the file: a zip archive whose entry
# `archive/data/0` is a plain array of 104 × 104 × 7 × 7 little-endian Float64, the last index fastest.
function c6_array(dir)
    A = Array{Float64}(undef, 7, 7, 104, 104)
    bytes = read(`unzip -p $(checked(dir, "reference-c6.pt")) "*/data/0"`)
    length(bytes) == sizeof(A) || error("the C6 array has $(length(bytes)) bytes, not $(sizeof(A))")
    A .= ltoh.(reshape(reinterpret(Float64, bytes), size(A)))
    return A
end

# SCINE's pairs: for `(Z1, Z2)` a dictionary from the two coordination numbers to C6. The header lists 94 × 94 × 25 slots with macros,
# `ARRAY(cn1, cn2, c6)` for one slot and `REP(t, o)` for `10t + o` empty ones.
function scine_pairs(dir)
    text = read(checked(dir, "Dftd3ReferencePairs.h"), String)
    text = text[first(findfirst("referencePairs_ = {{", text)):end]
    pairs = [Dict{NTuple{2, Float64}, Float64}() for _ in 1:94, _ in 1:94]
    slot = 0
    for m in eachmatch(r"ARRAY\(([^,]+),([^,]+),([^)]+)\)|REP\((\d+), *(\d+)\)", text)
        if isnothing(m[1])
            slot += 10 * parse(Int, m[4]) + parse(Int, m[5])
        else
            Z1, Z2 = slot ÷ (94 * 25) + 1, rem(slot ÷ 25, 94) + 1
            a, b, c = parse.(Float64, strip.((m[1], m[2], m[3])))
            pairs[Z2, Z1][(a, b)] = c
            slot += 1
        end
    end
    slot == 94 * 94 * 25 || error("SCINE's header has $slot slots, not $(94 * 94 * 25)")
    return pairs
end

# The numbers between the braces of the array `name` of SCINE's parameter header.
function scine_parameters(dir, name)
    text = read(checked(dir, "Dftd3Parameters.h"), String)
    i = last(findfirst(name * "[94] = {", text))
    return numbers(text[i:findnext('}', text, i)])
end

# The checked data: references per element, their coordination numbers, one triangle of C6, `⟨r⁴⟩/⟨r²⟩` (bohr²) and the covalent radii (Å).
function tables(dir)
    cn, A, scine = coordination_numbers(dir), c6_array(dir), scine_pairs(dir)
    sum(length, cn) == REFERENCES || error("$(sum(length, cn)) references, not $REFERENCES")
    owner = [(Z, i) for Z in 1:ZMAX for i in eachindex(cn[Z])]
    compared = 0
    for (Z1, i) in owner, (Z2, j) in owner
        x = A[j, i, Z2 + 1, Z1 + 1]
        x == A[i, j, Z1 + 1, Z2 + 1] || error("C6 is not symmetric for the references $((Z1, i)) and $((Z2, j))")
        y = get(scine[Z2, Z1], (cn[Z1][i], cn[Z2][j]), NaN)
        x == y || error("C6 of the references $((Z1, i)) and $((Z2, j)) is $x, SCINE's $y")
        compared += 1
    end
    filled = sum(length, view(scine, 1:ZMAX, 1:ZMAX))
    compared == filled == REFERENCES^2 || error("compared $compared values, SCINE holds $filled")
    rows = [[A[j, i, Z2 + 1, Z1 + 1] for (Z2, j) in owner[1:r]] for (r, (Z1, i)) in enumerate(owner)]
    # The values printed in the lists, without the entry for Z = 0.
    r4r2 = numbers(list_after(read(checked(dir, "r4r2.py"), String), "_r4_over_r2 = "))[2:(ZMAX + 1)]
    rcov = numbers(list_after(read(checked(dir, "radii.py"), String), "_COV_2009 = "))[2:(ZMAX + 1)]
    q, R = scine_parameters(dir, "r2r4_"), scine_parameters(dir, "covalentRadii_")
    for Z in 1:ZMAX
        isapprox(sqrt(sqrt(Z) * r4r2[Z] / 2), q[Z]; rtol = 3.0e-7) || error("√Q of element $Z is $(sqrt(sqrt(Z) * r4r2[Z] / 2)), SCINE's $(q[Z])")
        isapprox(4 * rcov[Z] * ANGSTROM_2010 / 3, R[Z]; rtol = 3.0e-7) || error("the radius of element $Z is $(4 * rcov[Z] * ANGSTROM_2010 / 3), SCINE's $(R[Z])")
    end
    return (; counts = length.(cn), cn = reduce(vcat, cn), rows, r4r2, rcov)
end

function write_table(io::IO, t)
    println(io, "# Generated by QuantumEngine/gen/d3_table.jl; edit the generator, not this file.")
    println(io, "#")
    println(io, "# The reference data of the D3 dispersion correction for the elements H to Rn, from tad-dftd3 and tad-mctc.")
    println(io, "# SPDX-License-Identifier: Apache-2.0")
    println(io, "# The file NOTICE beside this one holds the license, the origin of the numbers and the check against a second copy.")
    println(io)
    println(io, "# The number of reference atoms of each element.")
    println(io, "const D3_COUNTS = [", join(t.counts, ", "), "]")
    println(io)
    println(io, "# The coordination number of each reference atom, element after element.")
    println(io, "const D3_CN = [", join(t.cn, ", "), "]")
    println(io)
    println(io, "# `⟨r⁴⟩/⟨r²⟩` of each element in bohr².")
    println(io, "const D3_R4R2 = [", join(t.r4r2, ", "), "]")
    println(io)
    println(io, "# The covalent radius of each element in Å (P. Pyykkö, M. Atsumi, Chem. Eur. J. 15, 188 (2009); metals reduced by 10 %), without the factor 4/3.")
    println(io, "const D3_COVALENT_RADII = [", join(t.rcov, ", "), "]")
    println(io)
    println(io, "# Row `r` holds C6 (Ha bohr⁶) of the reference atom `r` with the reference atoms 1 to `r`.")
    println(io, "const D3_C6_ROWS = [")
    for row in t.rows
        println(io, "    [", join(row, ", "), "],")
    end
    println(io, "]")
    return nothing
end

function main(args)
    1 <= length(args) <= 2 || error("usage: d3_table.jl <folder with the downloads> [outfile]")
    out = length(args) == 1 ? joinpath(@__DIR__, "..", "src", "dispersion", "d3_table.jl") : args[2]
    buf = IOBuffer()
    write_table(buf, tables(args[1]))
    write(out, take!(buf))
    return nothing
end

main(ARGS)
