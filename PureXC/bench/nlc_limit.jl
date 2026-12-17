# The operations per pair of the whole-grid VV10 potential and the per-core limit they imply.
#
# `pair_counts` reads the generated code of the pair loop of `PureXC._nlc_half_sums!`: the vectorized
# loop body is the self-looping basic block of the optimized LLVM IR with the most divisions, and
# every floating-point instruction of it is counted by class and by lane, then divided by the
# pairs the iteration covers (the step of its induction variable). A `contract`-flagged multiply
# whose product feeds a `contract` add is one fused multiply-add on the targets, so such pairs are
# moved from the multiply and add classes to `fma` (`fused`). `native_counts` counts the same loop
# in the assembly of the host (AArch64 or x86-64) as a check on the IR.
#
# A machine is a `Rates` value: lane-operations per nanosecond of each class for one core (fma,
# mul, add with subtract and negate, divide) and whether add shares its units with fma and mul
# (`shared_fp`). The multiply-add and multiply classes share units on every machine: their times
# add. The limit is the largest time over the units (the shared floating-point units, the add
# units where they are separate, and the divider), with loads, stores, issue width and the
# dependency chains left out, so it is an upper bound on pairs per second, not a model of the loop.
# Time per pair on a unit = the sum over its classes of (lane-operations per pair) / rate.
#
#     julia --project=PureXC/bench PureXC/bench/nlc_limit.jl
module NLCLimit

using PureXC
using InteractiveUtils: code_llvm, code_native
using StrictMode: @strict_policy

struct Counts
    fma::Float64
    mul::Float64
    add::Float64
    neg::Float64
    div::Float64
    sqrt::Float64
    load::Float64
    store::Float64
    gather::Float64
    pairs_per_iteration::Int
    lanes::Int
end

struct Rates
    name::String
    fma::Float64
    mul::Float64
    add::Float64
    divide::Float64
    shared_fp::Bool
end

# Lane-operations per pair that a class contributes: instructions × lanes / pairs per iteration.
const CLASSES = (:fma, :mul, :add, :neg, :div, :sqrt, :load, :store, :gather)

# The IR of the pair loop for `term` in a workspace of `n` points.
function pair_loop_ir(term, n)
    ws = nlc_workspace(term, n)
    io = IOBuffer()
    code_llvm(io, PureXC._nlc_half_sums!, (typeof(term), typeof(ws)); debuginfo = :none, optimize = true)
    return String(take!(io))
end

# The instruction lines of the self-looping block with the most `fdiv`s.
function loop_block(ir::AbstractString)
    blocks = split(ir, r"\n(?=[A-Za-z0-9_.]+:)")
    best = ""
    bestdiv = -1
    for b in blocks
        label = match(r"^\s*([A-Za-z0-9_.]+):", b)
        label === nothing && continue
        occursin("label %" * label.captures[1] * "\n", b * "\n") || continue
        nd = count("fdiv", b)
        if nd > bestdiv
            best, bestdiv = b, nd
        end
    end
    bestdiv > 0 || throw(ArgumentError("no vectorized-or-scalar loop with a division in the IR"))
    return split(best, '\n')
end

lanes_of(line) = (m = match(r"<(\d+) x double>", line); m === nothing ? 1 : parse(Int, m.captures[1]))

"""
    pair_counts(ir) -> Counts

Lane-operations per pair of the loop in `ir`, by class, with contracted multiply-add pairs fused.
"""
function pair_counts(ir::AbstractString)
    lines = loop_block(ir)
    step = 1
    for l in lines
        m = match(r"= add nuw i64 %index, (\d+)", l)
        m === nothing || (step = parse(Int, m.captures[1]))
    end
    acc = Dict(c => 0.0 for c in CLASSES)
    cmul = 0.0
    cadd = 0.0
    lanes = 1
    for l in lines
        x = lanes_of(l)
        if occursin(r"= fmul ", l)
            acc[:mul] += x
            occursin(" contract ", l) && (cmul += x)
        elseif occursin(r"= fadd ", l)
            acc[:add] += x
            occursin(" contract ", l) && (cadd += x)
        elseif occursin(r"= fsub ", l)
            occursin(r"fsub <?\d* ?x? ?double>? (zeroinitializer|splat \(double -?0\.0+e\+00\)|-?0\.0+e\+00),", l) ? (acc[:neg] += x) : (acc[:add] += x)
        elseif occursin(r"= fdiv ", l)
            acc[:div] += x
            lanes = max(lanes, x)
        elseif occursin("@llvm.fma", l)
            acc[:fma] += x
        elseif occursin("@llvm.sqrt", l)
            acc[:sqrt] += x
        elseif occursin("masked.gather", l)
            acc[:gather] += x
        elseif occursin(r"= load <?\d* ?x? ?double", l)
            acc[:load] += x
        elseif occursin(r"^\s*store <?\d* ?x? ?double", l)
            acc[:store] += x
        end
    end
    fused = min(cmul, cadd)
    acc[:fma] += fused
    acc[:mul] -= fused
    acc[:add] -= fused
    p(c) = acc[c] / step
    return Counts(p(:fma), p(:mul), p(:add), p(:neg), p(:div), p(:sqrt), p(:load), p(:store), p(:gather), step, lanes)
end

# The instructions of the host's assembly loop, by mnemonic class; the loop is the label-to-branch
# region around the vector divisions. Returns a Dict of mnemonic => count per iteration, and the
# pairs per iteration is taken from the IR.
function native_loop_mnemonics(term, n)
    ws = nlc_workspace(term, n)
    io = IOBuffer()
    code_native(io, PureXC._nlc_half_sums!, (typeof(term), typeof(ws)); debuginfo = :none)
    asm = split(String(take!(io)), '\n')
    isdiv = l -> occursin(r"^\s*(fdiv\.[24]d|vdivpd|divpd)\b", l)
    d = findall(isdiv, asm)
    isempty(d) && throw(ArgumentError("no vector division in the native code"))
    labels = findall(l -> occursin(r"^\S+:", l), asm)
    i0 = labels[findlast(<=(first(d)), labels)]
    # The branch back to the label that precedes the divisions ends the loop.
    name = match(r"^(\S+):", asm[i0]).captures[1]
    i1 = findnext(l -> occursin(r"^\s*(b\.\w+|b|j\w+)\s+" * name * r"\b", l), asm, first(d))
    i1 === nothing && throw(ArgumentError("no branch back to $name"))
    counts = Dict{String, Int}()
    for l in asm[i0:i1]
        m = match(r"^\s+([a-z][a-z0-9.]*)", l)
        m === nothing || (counts[m.captures[1]] = get(counts, m.captures[1], 0) + 1)
    end
    return counts
end

# Zen 5 at 2000 MHz from uops.info (AMD Zen 5 rows, 256-bit operations, 4 double lanes):
#   VFMADD231PD ymm and VMULPD ymm: throughput 0.50 cycles on FP0/1, so 2 per cycle
#   VADDPD ymm: throughput 0.50 cycles on FP2/3, so 2 per cycle
#   VDIVPD ymm: throughput 4.00 cycles, so 4 lanes per 4 cycles
# https://uops.info/html-instr/VFMADD231PD_YMM_YMM_YMM.html, .../VMULPD_YMM_YMM_YMM.html,
# .../VADDPD_YMM_YMM_YMM.html, .../VDIVPD_YMM_YMM_YMM.html. A 512-bit operation takes the same
# lane-operations per cycle on a 256-bit datapath.
zen5_rates(mhz = 2000.0) = Rates("AMD Zen 5 (uops.info)", 8 * mhz / 1000, 8 * mhz / 1000, 8 * mhz / 1000, mhz / 1000, false)

"""
    pair_time(counts, rates) -> (; ns, unit)

The time per pair of the slowest unit in nanoseconds and its name.
"""
function pair_time(c::Counts, r::Rates)
    fp = c.fma / r.fma + c.mul / r.mul
    ad = (c.add + c.neg) / r.add
    fma_mul = r.shared_fp ? fp + ad : fp
    add = r.shared_fp ? 0.0 : ad
    divide = c.div / r.divide
    ns = max(fma_mul, add, divide)
    unit = ns == divide ? :divide : ns == fma_mul ? :fma_mul : :add
    return (; ns, unit, fma_mul, add, divide)
end

"""
    share(counts, rates, pairs_per_second) -> Float64

The achieved fraction of the limit: `pairs_per_second` over the pairs per second of `pair_time`.
"""
share(c::Counts, r::Rates, pps) = pps * pair_time(c, r).ns * 1.0e-9

"""
    pairs(n) -> Int

The unordered pairs the half sum visits for `n` kept points, the diagonal excluded.
"""
pairs(n) = n * (n - 1) ÷ 2

function report(io::IO, c::Counts)
    println(io, "per pair (lane-operations): fma ", c.fma, ", mul ", c.mul, ", add ", c.add, ", neg ", c.neg, ", div ", c.div, ", sqrt ", c.sqrt,
        ", load ", c.load, ", store ", c.store, ", gather ", c.gather, "; lanes ", c.lanes, ", pairs per iteration ", c.pairs_per_iteration)
    return nothing
end

@strict_policy (:typestable, :noboxing)

end

if abspath(PROGRAM_FILE) == @__FILE__
    using PureXC
    term = vv10(Float64; b = 6.0, C = 0.01, density_threshold = 1.0e-13)
    c = NLCLimit.pair_counts(NLCLimit.pair_loop_ir(term, 8))
    NLCLimit.report(stdout, c)
    println("native loop mnemonics per iteration: ", sort!(collect(NLCLimit.native_loop_mnemonics(term, 8)); by = first))
    r = NLCLimit.zen5_rates()
    t = NLCLimit.pair_time(c, r)
    println(r.name, " at 2000 MHz: ", round(t.ns; digits = 3), " ns per pair, bound by ", t.unit, " ", (t.fma_mul, t.add, t.divide))
end
