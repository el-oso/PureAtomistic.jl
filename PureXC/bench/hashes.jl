# Masked native-code hashes of every cell of the speed bench, for proving that a change leaves the
# compiled code of existing cells unchanged.
#
#     julia --project=PureXC/test PureXC/bench/hashes.jl <out.tsv>
#     julia --project=PureXC/test PureXC/bench/hashes.jl --compare <base.tsv> <head.tsv>
#
# The first form writes a table with one row per cell (every functional of FUNCTIONALS in
# `points.jl`, each spin case, order 0–2, Float64 and Float32) for the cell's argument types, as
# the bench calls `xc_evaluate!` on `Array` inputs. Three header lines give the Julia version, the
# host (architecture and LLVM's CPU name) and the number of rows; each row is
#
#     cell  kind  evaluate  evaluate_slots  raised  raised_slots  callees  callees_slots
#
# `evaluate` hashes `_evaluate_points!`; `kind` is the raised pass it selects (`fused` for
# `_raised_points_fused!`, `dense` for `_raised_points_dense!`, `none` where the cell tests no
# functional for a raised seed) and `raised` hashes that pass (`-` for `none`); `callees` hashes,
# together, every other method the two call without inlining, transitively, that is PureXC's or
# PureTaylor's or is a Base or Core method specialized on one of their types (`-` if there is
# none). Each `_slots` column hashes the same code with its stack slots renumbered (below).
#
# The native code is masked before hashing: comments, `.set` lines and immediates that form an
# absolute address (`mask_addresses!`), the numbers Julia appends to symbol names (`_N`, `#N`), and
# runs of whitespace; local labels are renumbered in order of first appearance. Other immediates are
# kept, so a changed constant or count changes the hash: on aarch64 Julia materializes floating
# constants as immediates, and a constant pool, where there is one, is printed with the function.
# The `_slots` columns hash the masked code with its stack slots renumbered (`slots`): a consistent
# exchange of slots hashes equal, and an access moved to another slot does not, except between the
# zero-initialized slots of Julia's GC frame, which are not told apart.
#
# The walk of the typed code throws on a call it cannot follow: a call dispatched at run time, or a
# call into a module other than Core, Base, PureXC and PureTaylor. The hash is `Base.hash`, the same
# in every process of one Julia version. Every function is compiled once, in this process; run the
# first form in a fresh process per tree, at the default `--check-bounds`, without coverage. The
# table is written to a temporary file and renamed into place when complete.
#
# The second form compares a base table with a head table written by the same Julia on the same
# host. Every base cell must be in the head; the cells of the head that are not in the base are
# listed as added. A cell whose `kind` and three `_slots` hashes agree but whose other hashes differ
# differs only in its stack slots: between two fresh processes on the same tree, the raised pass of
# some polarized lyp_c, b3lyp and b2plyp cells at orders 1 and 2 stores a GC root to one of two GC
# frame slots or the other. The code of pbe_c polarized at order 2 in Float32 changes from process to
# process on one tree (three processes gave three hashes on aarch64), so a difference in that cell
# alone proves nothing. Exit status: 0 when no cell differs in code, 1 when one does, 2 for a usage or
# table error.
using PureXC, InteractiveUtils

const PX = PureXC
const OWN = (PX, PX.PureTaylor)
const ALLOWED = (Core, Base, OWN...)
const COLUMNS = 8

const COMMENT = Sys.ARCH === :aarch64 ? r"\s*(;|//).*$" : r"(^|\s)#.*$"
const LABEL = r"\.?[Ll](?:BB|tmp|loh|CPI|JTI)\d+(?:_\d+)?"
const SYMBOL_NUMBER = r"(?<=[A-Za-z0-9!+.#$_])(#+|_)\d+"
const STACK_X86 = r"\[(?:rsp|rbp)(?: [+-] \d+)?\]|-?\d*\(%r[sb]p\)"

# Replaces each match of `r` in `s` by `prefix` and the number of its text in order of first
# appearance.
function renumbered(s, r, prefix)
    seen = Dict{String, Int}()
    return replace(s, r => m -> string(prefix, get!(seen, m, length(seen) + 1)))
end

# Absolute addresses differ between processes. Julia writes them into the code as immediates: on
# aarch64 a `mov` and `movk`s into one register, on x86-64 a `movabs`. The immediates of a value in
# [2^32, 2^48) are replaced by `#A` (aarch64) or `A` (x86-64); a floating constant has exponent bits
# above bit 48 and is kept.
const ADDRESSES = (UInt64(2)^32):(UInt64(2)^48 - 1)

function mask_addresses!(lines)
    if Sys.ARCH === :x86_64
        for i in eachindex(lines)
            m = match(r"^movabs (\w+), (\d+)$", lines[i])
            !isnothing(m) && parse(UInt128, m[2]) in ADDRESSES && (lines[i] = "movabs $(m[1]), A")
        end
        return lines
    end
    chains = Dict{String, Tuple{Vector{Int}, UInt64}}()
    function finish(reg)
        idx, value = pop!(chains, reg)
        value in ADDRESSES || return
        for i in idx
            lines[i] = replace(lines[i], r"#\d+" => "#A"; count = 1)
        end
        # An offset added to the address next is an `orr` where the address's low bits are clear
        # and an `add` otherwise, so it depends on the address: written as the `add`.
        j = last(idx) + 1
        m = j in eachindex(lines) ? match(Regex("^orr (x\\d+), x$reg, #0x([0-9a-f]+)\$"), lines[j]) : nothing
        isnothing(m) || (lines[j] = "add $(m[1]), x$reg, #$(parse(UInt64, m[2]; base = 16))")
        return
    end
    for i in eachindex(lines)
        # A `mov` into the w or x view of a register starts its chain: `mov w8, #4` then `movk x8, …`
        # forms one value, and ends any chain already open in x8.
        m = match(r"^mov [wx](\d+), #(\d+)$", lines[i])
        if !isnothing(m)
            haskey(chains, m[1]) && finish(m[1])
            v = tryparse(UInt64, m[2])
            isnothing(v) || (chains[m[1]] = ([i], v))
            continue
        end
        m = match(r"^movk x(\d+), #(\d+)(?:, lsl #(\d+))?$", lines[i])
        (isnothing(m) || !haskey(chains, m[1])) && continue
        idx, value = chains[m[1]]
        shift = isnothing(m[3]) ? 0 : parse(Int, m[3])
        value = (value & ~(UInt64(0xffff) << shift)) | (parse(UInt64, m[2]) << shift)
        chains[m[1]] = (push!(idx, i), value)
    end
    foreach(finish, collect(keys(chains)))
    return lines
end

function masked(s)
    lines = String[]
    for l in split(s, '\n')
        l = replace(l, COMMENT => "")
        startswith(strip(l), ".set") && continue
        l = strip(replace(l, r"\s+" => " "))
        isempty(l) || push!(lines, l)
    end
    mask_addresses!(lines)
    # Labels first: their numbers would otherwise read as symbol numbers.
    return replace(renumbered(join(lines, '\n'), LABEL, "L"), SYMBOL_NUMBER => s"\1N")
end

# The stack slots of `s` renumbered by base and offset in order of first appearance. On aarch64 an
# address is the stack or frame pointer plus an offset, in a memory operand (`[sp, #16]`,
# `[x29, #-176]`), in an `add` or `sub` from it (`sub x8, x29, #208`), or in a memory operand or
# `add`/`sub` from a register that such an instruction set (`add x2, x8, #32`, `[x8, #16]`), until
# the next instruction that writes the register; each is replaced by its slot. The slots that the
# entry block of the function stores zero to (Julia's GC frame, whose root slots the compiler
# assigns to the call sites in an order that differs between processes) are all replaced by
# `gcslot`. On x86-64 the memory operands of `rsp` and `rbp` are renumbered (`[rsp + 8]`,
# `8(%rsp)`).
function slots(s)
    Sys.ARCH === :aarch64 || return renumbered(s, STACK_X86, "slot")
    addrs = Tuple{String, Int}[]
    mark(key) = string('\0', push!(addrs, key) |> length, '\0')
    bases = Dict{String, Tuple{String, Int}}()
    base(r) = r in ("sp", "x29") ? (r, 0) : get(bases, r, nothing)
    gc = Set{Tuple{String, Int}}()
    zero = Set(["xzr", "wzr"])
    entry = 0  # 0 before the function's label, 1 in its entry block, 2 after
    out = String[]
    for l in split(s, '\n')
        if entry == 0 && occursin(r"^\"?_julia_[^\"]*\"?:$", l)
            entry = 1
        elseif entry == 1 && occursin(r"^L\d+:$", l)
            entry = 2
        end
        m = match(r"^(add|sub) (x\d+), (sp|x\d+), #(\d+)$", l)
        b = isnothing(m) ? nothing : base(m[3])
        if !isnothing(b) && m[2] != "sp"
            key = (b[1], b[2] + (m[1] == "add" ? 1 : -1) * parse(Int, m[4]))
            push!(out, string("addr ", m[2], ", ", mark(key)))
            bases[m[2]] = key
            continue
        end
        l = replace(
            l, r"\[(sp|x\d+)(?:, #(-?\d+))?\]" => function (op)
                mm = match(r"\[(sp|x\d+)(?:, #(-?\d+))?\]", op)
                b = base(mm[1])
                isnothing(b) && return op
                key = (b[1], b[2] + (isnothing(mm[2]) ? 0 : parse(Int, mm[2])))
                return mark(key)
            end
        )
        if entry == 1
            z = match(r"^movi(?:\.\w+)? [vdq](\d+)(?:\.\w+)?, #0+$", l)
            isnothing(z) || push!(zero, "q" * z[1])
            st = match(r"^st(?:u?r|p) (\w+)(?:, (\w+))?, \0(\d+)\0", l)
            if !isnothing(st) && st[1] in zero && (isnothing(st[2]) || st[2] in zero)
                push!(gc, addrs[parse(Int, st[3])])
            end
        end
        w = match(r"^(?!st)[a-z][\w.]* [xw](\d+)\b", l)
        isnothing(w) || delete!(bases, "x" * w[1])
        push!(out, l)
    end
    seen = Dict{Tuple{String, Int}, Int}()
    name(key) = key in gc ? "gcslot" : string("slot", get!(seen, key, length(seen) + 1))
    return replace(join(out, '\n'), r"\0(\d+)\0" => m -> name(addrs[parse(Int, strip(m, '\0'))]))
end

short(s) = string(hash(s); base = 16, pad = 16)

function native(tt)
    io = IOBuffer()
    code_native(io, tt; debuginfo = :none)
    return masked(String(take!(io)))
end

own(m::Module) = Base.moduleroot(m) in OWN

# Whether the type `T` is, or has as a parameter at any depth, a type of PureXC or PureTaylor.
function mentions_own(@nospecialize(T))
    T isa UnionAll && return mentions_own(Base.unwrap_unionall(T))
    T isa Union && return mentions_own(T.a) || mentions_own(T.b)
    T isa DataType || return false
    own(parentmodule(T)) && return true
    return any(p -> p isa Type && mentions_own(p), T.parameters)
end

# Builtins that call a function argument chosen at run time.
const DYNAMIC = (Core._apply_iterate, Core.invoke)

function callee(x)
    x isa GlobalRef && return isdefined(x.mod, x.name) ? getglobal(x.mod, x.name) : nothing
    x isa QuoteNode && return x.value
    x isa Union{Core.SSAValue, Core.Argument} && return nothing
    return x
end

# The signatures of the methods that the method of signature `tt` calls without inlining,
# transitively, that are PureXC's or PureTaylor's or specialized on one of their types; a Base or
# Core method that is neither cannot reach their code.
function callees(tt, found = Set{Type}())
    cis = Base.code_typed_by_type(tt; optimize = true)
    isempty(cis) && error("hashes: no typed code for ", tt)
    for (ci, _) in cis, s in ci.code
        if Meta.isexpr(s, :call)
            f = callee(s.args[1])
            f isa Core.Builtin && !(f in DYNAMIC) && continue
            error("hashes: ", tt, " makes a call dispatched at run time: ", s)
        end
        Meta.isexpr(s, :invoke) || continue
        mi = s.args[1]
        mi isa Core.CodeInstance && (mi = mi.def)
        mi isa Core.ABIOverride && (mi = mi.def)
        m = parentmodule(mi.def)
        Base.moduleroot(m) in ALLOWED || error("hashes: ", tt, " calls into ", m, ": ", mi)
        sig = mi.specTypes
        (own(m) || mentions_own(sig)) || continue
        sig in found && continue
        push!(found, sig)
        callees(sig, found)
    end
    return found
end

inputs(T, spin, rows) = spin === :restricted ? zeros(T, 8) : zeros(T, rows, 8)

# The column pair of one or more functions: the hash of their masked code and of it with its slots
# renumbered, each function on its own; `-` for none.
function hashes(texts)
    isempty(texts) && return ("-", "-")
    return (short(join(texts, '\n')), short(join(map(slots, texts), '\n')))
end

function row(name, spin, kk, T)
    f = getfield(PX, Symbol(name))(T)
    k = Val(kk)
    nin = findfirst(==(PX.family(f)), (:lda, :gga, :mgga))
    x = (inputs(T, spin, 2), inputs(T, spin, 3), inputs(T, spin, 2))[1:nin]
    o = PX.xc_outputs(f, k, x...)
    R, fe = PX._loop_functional(f, k, x...)
    fs = PX._tested_functionals(fe, k, x...)
    tt = Base.signature_type(PX._evaluate_points!, Base.typesof(o, f, k, x...))
    found = callees(tt)
    raised, kind = Type[], "none"
    if !(fs isa Tuple{})
        fused = PX._any_raised_scalar(fs, k, typeof(first(PX._zero_inputs(x))))
        g = fused ? PX._raised_points_fused! : PX._raised_points_dense!
        kind = fused ? "fused" : "dense"
        rtt = Base.signature_type(g, Base.typesof(o, R, fe, k, fs, UInt64(0), x...))
        rtt in found || error("hashes: ", name, " ", spin, " ", kk, " ", T, " does not call its raised pass ", rtt)
        push!(raised, rtt)
    end
    # Sorted by the masked code, which does not depend on the numbers in closure names.
    rest = sort!(map(native, collect(setdiff(found, raised))))
    return join(("$name $spin $kk $T", kind, hashes([native(tt)])..., hashes(map(native, raised))..., hashes(rest)...), '\t')
end

host() = string(Sys.ARCH, " ", Sys.CPU_NAME)

function write_hashes(out)
    iszero(Base.JLOptions().check_bounds) || error("hashes: run at the default --check-bounds")
    iszero(Base.JLOptions().code_coverage) || error("hashes: run without code coverage")
    include(joinpath(@__DIR__, "points.jl"))
    names = invokelatest(getglobal, @__MODULE__, :FUNCTIONALS)
    cells = [(name, spin, k, T) for name in names for spin in (:restricted, :polarized) for k in 0:2 for T in (Float64, Float32)]
    tmp = out * ".tmp"
    open(tmp, "w") do io
        println(io, "# julia ", VERSION)
        println(io, "# host ", host())
        println(io, "# cells ", length(cells))
        for c in cells
            println(io, row(c...))
        end
    end
    mv(tmp, out; force = true)
    return println(length(cells), " cells written to ", out)
end

function table(file)
    header = Dict{String, String}()
    rows = Dict{String, Vector{SubString{String}}}()
    for l in eachline(file)
        isempty(l) && continue
        if startswith(l, "# ")
            key, value = split(l[3:end], ' '; limit = 2)
            header[key] = value
            continue
        end
        f = split(l, '\t')
        length(f) == COLUMNS || error("hashes: ", file, ": a row has ", length(f), " columns, not ", COLUMNS, ": ", l)
        haskey(rows, f[1]) && error("hashes: ", file, ": the cell ", f[1], " appears twice")
        rows[f[1]] = f
    end
    for key in ("julia", "host", "cells")
        haskey(header, key) || error("hashes: ", file, " has no `# ", key, "` header line")
    end
    n = parse(Int, header["cells"])
    n == length(rows) || error("hashes: ", file, " has ", length(rows), " rows and its header says ", n)
    return header, rows
end

function compare(base, head)
    ha, a = table(base)
    hb, b = table(head)
    for key in ("julia", "host")
        ha[key] == hb[key] || error("hashes: the tables come from different ", key, "s: ", ha[key], " and ", hb[key])
    end
    missing_cells = sort!(collect(setdiff(keys(a), keys(b))))
    isempty(missing_cells) || error("hashes: base cells missing from the head: ", join(missing_cells, ", "))
    added = sort!(collect(setdiff(keys(b), keys(a))))
    differ = sort!([c for c in keys(a) if a[c] != b[c]])
    slot_only(c) = all(i -> a[c][i] == b[c][i], (2, 4, 6, 8))
    code = filter(!slot_only, differ)
    slot = filter(slot_only, differ)
    println(length(a), " base cells, ", length(code), " differ in code, ", length(slot), " only in stack slots; ", length(added), " added")
    foreach(c -> println("code\t", c), code)
    foreach(c -> println("slots\t", c), slot)
    foreach(c -> println("added\t", c), added)
    return isempty(code)
end

function main(args)
    length(args) == 1 && !startswith(args[1], "--") && (write_hashes(args[1]); return 0)
    length(args) == 3 && args[1] == "--compare" && return compare(args[2], args[3]) ? 0 : 1
    error("usage: hashes.jl <out.tsv> | hashes.jl --compare <base.tsv> <head.tsv>")
end

if abspath(PROGRAM_FILE) == @__FILE__
    status = try
        main(ARGS)
    catch err
        showerror(stderr, err)
        println(stderr)
        2
    end
    exit(status)
end
