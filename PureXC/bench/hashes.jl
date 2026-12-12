# Masked native-code hashes of every cell of the speed bench, for proving that a change leaves the
# compiled code of existing cells unchanged.
#
#     julia --project=PureXC/test PureXC/bench/hashes.jl <out.tsv>
#     julia --project=PureXC/test PureXC/bench/hashes.jl --compare <base.tsv> <head.tsv>
#
# The first form writes one row per cell (every functional of FUNCTIONALS in `points.jl`, each spin
# case, order 0–2, Float64 and Float32) with the cell's argument types, as the bench calls
# `xc_evaluate!` on `Array` inputs:
#
#     cell  evaluate  kind  raised  callees  slots
#
# `evaluate` hashes `_evaluate_points!`; `kind` is the raised pass it selects (`fused` for
# `_raised_points_fused!`, `dense` for `_raised_points_dense!`, `none` where the cell tests no
# functional for a raised seed) and `raised` hashes that pass (`-` for `none`); `callees` hashes,
# together, every other PureXC or PureTaylor method that the two call without inlining, found
# through the optimized typed code, transitively (`-` if there is none). `slots` hashes all of them
# again with every integer on a line that addresses the stack or frame pointer masked: two tables
# whose hashes differ while `slots` agrees differ only in the offsets of stack slots.
#
# The native code is masked before hashing: comments, `.set` lines, gensym numbers (`#N`),
# numbered symbols (`name_N`) and runs of whitespace. The hash is `Base.hash`, which is the same
# in every process of one Julia version, so two tables compare only when the same Julia wrote
# them. Every function is compiled once, in this process; run the first form in a fresh process
# per tree, at the default `--check-bounds`, without coverage.
#
# The second form lists the cells whose rows differ, in two groups: those that differ in more than
# stack-slot offsets, and those that differ only there, and exits with 1 if the first group is not
# empty. Between two fresh processes on the same tree, the raised pass of some polarized lyp_c,
# b3lyp and b2plyp cells at orders 1 and 2 can come out with two of its stack slots exchanged, and
# every other column the same; such a cell lands in the second group.
using PureXC, InteractiveUtils

const PX = PureXC

function masked(s)
    lines = String[]
    for l in split(s, '\n')
        l = replace(l, r";.*$" => "")
        startswith(strip(l), ".set") && continue
        l = replace(l, r"#\d+" => "#N")
        l = replace(l, r"_\d+(?=[\"\s,:]|$)" => "_N")
        l = strip(replace(l, r"\s+" => " "))
        isempty(l) || push!(lines, l)
    end
    return join(lines, '\n')
end

# `s` with every integer masked on the lines that address the stack or frame pointer (aarch64 `sp`
# and `x29`, x86-64 `rsp` and `rbp`).
slot_masked(s) = join((occursin(r"\b(sp|x29|rsp|rbp)\b", l) ? replace(l, r"\d+" => "S") : l for l in split(s, '\n')), '\n')

short(s) = string(hash(s); base = 16, pad = 16)

function native(tt)
    io = IOBuffer()
    code_native(io, tt; debuginfo = :none)
    return masked(String(take!(io)))
end

# The signatures of the PureXC and PureTaylor methods that the method of signature `tt` calls
# without inlining, transitively.
function callees(tt, found = Set{Type}())
    for (ci, _) in Base.code_typed_by_type(tt; optimize = true), s in ci.code
        Meta.isexpr(s, :invoke) || continue
        mi = s.args[1]
        mi isa Core.CodeInstance && (mi = mi.def)
        mi isa Core.ABIOverride && (mi = mi.def)
        parentmodule(mi.def) in (PX, PX.PureTaylor) || continue
        sig = mi.specTypes
        sig in found && continue
        push!(found, sig)
        callees(sig, found)
    end
    return found
end

inputs(T, spin, rows) = spin === :restricted ? zeros(T, 8) : zeros(T, rows, 8)

function row(name, spin, kk, T)
    f = getfield(PX, Symbol(name))(T)
    k = Val(kk)
    x = PX.family(f) === :gga ? (inputs(T, spin, 2), inputs(T, spin, 3)) : (inputs(T, spin, 2),)
    o = PX.xc_outputs(f, k, x...)
    R, fe = PX._loop_functional(f, k, x...)
    fs = PX._tested_functionals(fe, k, x...)
    tt = Base.signature_type(PX._evaluate_points!, Base.typesof(o, f, k, x...))
    rtt, kind = nothing, "none"
    if !(fs isa Tuple{})
        fused = PX._any_raised_scalar(fs, k, typeof(first(PX._zero_inputs(x))))
        g = fused ? PX._raised_points_fused! : PX._raised_points_dense!
        kind = fused ? "fused" : "dense"
        rtt = Base.signature_type(g, Base.typesof(o, R, fe, k, fs, UInt64(0), x...))
    end
    rest = sort!(collect(setdiff(callees(tt), (rtt,))); by = string)
    e = native(tt)
    r = isnothing(rtt) ? "" : native(rtt)
    c = join(map(native, rest), '\n')
    return join(
        (
            "$name $spin $kk $T", short(e), kind, isnothing(rtt) ? "-" : short(r),
            isempty(rest) ? "-" : short(c), short(slot_masked(join((e, r, c), '\n'))),
        ), '\t'
    )
end

function write_hashes(out)
    iszero(Base.JLOptions().check_bounds) || error("hashes: run at the default --check-bounds")
    iszero(Base.JLOptions().code_coverage) || error("hashes: run without code coverage")
    include(joinpath(@__DIR__, "points.jl"))
    names = invokelatest(getglobal, @__MODULE__, :FUNCTIONALS)
    cells = [(name, spin, k, T) for name in names for spin in (:restricted, :polarized) for k in 0:2 for T in (Float64, Float32)]
    open(out, "w") do io
        for c in cells
            println(io, row(c...))
            flush(io)
        end
    end
    return println(length(cells), " cells written to ", out)
end

function compare(base, head)
    rows(file) = Dict(first(split(l, '\t')) => split(l, '\t') for l in eachline(file) if !isempty(l))
    a, b = rows(base), rows(head)
    keys(a) == keys(b) || error("hashes: the two tables have different cells: ", symdiff(keys(a), keys(b)))
    differ = sort!([c for c in keys(a) if a[c] != b[c]])
    code = filter(c -> a[c][end] != b[c][end], differ)
    slots = setdiff(differ, code)
    println(length(a), " cells, ", length(code), " differ in code, ", length(slots), " only in stack-slot offsets")
    foreach(c -> println("code\t", c), code)
    foreach(c -> println("slots\t", c), slots)
    return isempty(code)
end

if length(ARGS) == 1
    write_hashes(ARGS[1])
elseif length(ARGS) == 3 && ARGS[1] == "--compare"
    exit(compare(ARGS[2], ARGS[3]) ? 0 : 1)
else
    error("usage: hashes.jl <out.tsv> | hashes.jl --compare <base.tsv> <head.tsv>")
end
