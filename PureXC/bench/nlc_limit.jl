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
using Random: Random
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
    sqrt::Float64
end

# Rates without a square-root throughput (NaN: the limit is undefined for a loop that takes square roots).
Rates(name, fma, mul, add, divide, shared_fp) = Rates(name, fma, mul, add, divide, shared_fp, NaN)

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

lanes_of(line) = (m = match(r"<(\d+) x (?:double|float)>", line); m === nothing ? 1 : parse(Int, m.captures[1]))

"""
    pair_counts(ir) -> Counts

Lane-operations per pair of the loop in `ir`, by class, with contracted multiply-add pairs fused.
"""
pair_counts(ir::AbstractString) = line_counts(loop_block(ir))

# The counts of the instruction lines `lines`: per iteration of a vectorized loop (the induction step is
# the pairs per iteration), or of a straight-line function (one pair).
function line_counts(lines)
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
            occursin(r"fsub <?\d* ?x? ?(?:double|float)>? (zeroinitializer|splat \((?:double|float) -?0\.0+e\+00\)|-?0\.0+e\+00),", l) ? (acc[:neg] += x) : (acc[:add] += x)
        elseif occursin(r"= fdiv ", l)
            acc[:div] += x
            lanes = max(lanes, x)
        elseif occursin("@llvm.fma", l)
            acc[:fma] += x
        elseif occursin("@llvm.sqrt", l)
            acc[:sqrt] += x
        elseif occursin("masked.gather", l)
            acc[:gather] += x
        elseif occursin(r"= load <?\d* ?x? ?(?:double|float)", l)
            acc[:load] += x
        elseif occursin(r"^\s*store <?\d* ?x? ?(?:double|float)", l)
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
    # The divider and the square-root unit are taken as independent units (the larger limit).
    root = iszero(c.sqrt) ? 0.0 : c.sqrt / r.sqrt
    ns = max(fma_mul, add, divide, root)
    unit = ns == divide ? :divide : ns == root ? :sqrt : ns == fma_mul ? :fma_mul : :add
    return (; ns, unit, fma_mul, add, divide, root)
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

"""
    accumulate_ir(term, k) -> String

The optimized IR of `PureXC.nlc_accumulate!` for `term` at order `k` (`Val(0)` or `Val(1)`): the ordered
row loop of a term whose row sums visit every ordered pair.
"""
function accumulate_ir(term, k)
    ws = nlc_workspace(term, 8)
    T = PureXC._nlc_number_type(term)
    out = k isa Val{0} ? (; e = zeros(T, 1)) : (; e = zeros(T, 1), vrho = zeros(T, 1), vsigma = zeros(T, 1))
    io = IOBuffer()
    code_llvm(io, PureXC.nlc_accumulate!, (typeof(out), typeof(ws), typeof(term), typeof(k), UnitRange{Int}); debuginfo = :none, optimize = true)
    return String(take!(io))
end

plus(a::Counts, b::Counts) = Counts(
    a.fma + b.fma, a.mul + b.mul, a.add + b.add, a.neg + b.neg, a.div + b.div, a.sqrt + b.sqrt,
    a.load + b.load, a.store + b.store, a.gather + b.gather, 1, 1,
)

# ---------------------------------------------------------------------------------------------
# vdW-DF1. The pair is a scalar function with four regions (`PureXC.vdw_kernel`); each region below
# repeats the code of its branch of `vdw_kernel` on the table's own interpolation (`PureXC._quintic`), so
# that the generated code of exactly that branch can be counted. `region_checks` compares them with
# `vdw_kernel`. The math-library calls (`log`, `log1p`, `exp`) stay calls: they are counted by site and
# charged at their measured throughput by the caller.
# ---------------------------------------------------------------------------------------------

function region_small(tab, d1::T, d2::T, ::Val{K}) where {T, K}
    S = d1 + d2
    r = (d1 - d2) / S
    w = r * r
    G, Gs, Gw = PureXC._quintic(tab.small_cells, tab.ns, tab.nw, S * T(tab.ns / tab.smax), w * T(tab.nw))
    two_over_pi = 2 / T(π)
    phi = G - two_over_pi * log(S)
    iszero(K) && return phi
    dG_dS = Gs * T(tab.ns / tab.smax)
    dG_dw = Gw * T(tab.nw)
    return phi, dG_dS + dG_dw * 4 * r * d2 / (S * S) - two_over_pi / S
end

function region_asymptote(tab, d1::T, d2::T, ::Val{K}) where {T, K}
    hi = max(d1, d2)
    lo = min(d1, d2)
    h2 = hi * hi
    l2 = lo * lo
    phi = -T(PureXC._VDW_C) / (h2 * l2 * (h2 + l2))
    iszero(K) && return phi
    dh, dl = PureXC._asymptote_partials(hi, lo, phi)
    return phi, d1 >= d2 ? dh : dl
end

# The large region below the continuation (`x ≤ x1`) and the continuation (`x > x1`).
function region_large(tab, d1::T, d2::T, ::Val{K}, ::Val{CONT}) where {T, K, CONT}
    hi = max(d1, d2)
    lo = min(d1, d2)
    x = log(hi)
    y = log1p(lo)
    ymax = log1p(T(tab.dasym))
    if CONT
        umax = exp(-2 * T(tab.x1))
        ψ, ψu, ψt = PureXC._quintic(tab.cont_cells, tab.nu, tab.nyc, 1 / (hi * hi) * (tab.nu / umax), y * (tab.nyc / ymax))
        ψhi = -2 * ψu * (tab.nu / umax) / (hi * hi * hi)
        ψy = ψt * (tab.nyc / ymax)
    else
        hx = (T(tab.x1) - T(tab.x0)) / tab.nx
        ψ, ψs, ψt = PureXC._quintic(tab.large_cells, tab.nx, tab.ny, (x - T(tab.x0)) / hx, y * (tab.ny / ymax))
        ψhi = ψs / hx / hi
        ψy = ψt * (tab.ny / ymax)
    end
    ψlo = ψy / (1 + lo)
    h2 = hi * hi
    l2 = lo * lo
    R = h2 * (h2 + l2) * (1 + l2)
    phi = ψ / R
    iszero(K) && return phi
    Rhi = 2 * hi * (h2 + l2) * (1 + l2) + 2 * hi * h2 * (1 + l2)
    Rlo = h2 * (2 * lo * (1 + l2) + 2 * lo * (h2 + l2))
    dh = ψhi / R - phi * Rhi / R
    dl = ψlo / R - phi * Rlo / R
    return phi, d1 >= d2 ? dh : dl
end

const REGIONS = (:small, :large, :cont, :asymptote)

region_value(r::Symbol, tab, d1::T, d2::T, k) where {T} = r === :small ? region_small(tab, d1, d2, k) :
    r === :asymptote ? region_asymptote(tab, d1, d2, k) : region_large(tab, d1, d2, k, Val(r === :cont))

# The region `vdw_kernel` takes for the distances (d1, d2) (the order of its branches).
function region_of(tab, d1::T, d2::T) where {T}
    d1 + d2 < tab.smax && return :small
    lo = min(d1, d2)
    lo >= T(tab.dasym) && return :asymptote
    return log(max(d1, d2)) > T(tab.x1) ? :cont : :large
end

# The IR of one region's function for number type `T` and order `k`.
function region_ir(r::Symbol, tab, ::Type{T}, k) where {T}
    io = IOBuffer()
    f = r === :small ? region_small : r === :asymptote ? region_asymptote : region_large
    sig = r in (:small, :asymptote) ? (typeof(tab), T, T, typeof(k)) : (typeof(tab), T, T, typeof(k), Val{r === :cont})
    code_llvm(io, f, sig; debuginfo = :none, optimize = true)
    return String(take!(io))
end

# Math-library call sites of an IR text, by function.
function math_calls(ir::AbstractString)
    c = Dict(:log => 0, :log1p => 0, :exp => 0)
    for m in eachmatch(r"call [^@\n]*@\"?j_(log1p|log|exp)_\d+", ir)
        c[Symbol(m.captures[1])] += 1
    end
    return c
end

# Operations per ordered pair outside the region function: the row loop (offsets, squared distance, the
# running sums) and the pair's front end (R, R q0 for both points, S = d1 + d2, and R ∂φ/∂d at order 1).
function pair_front(k)
    k isa Val{0} && return Counts(3.0, 1.0, 4.0, 0.0, 0.0, 1.0, 5.0, 0.0, 0.0, 1, 1)
    return Counts(5.0, 2.0, 4.0, 0.0, 0.0, 1.0, 5.0, 0.0, 0.0, 1, 1)
end

"""
    vdw_region_counts(tab, T, k) -> Dict(region => (; counts, calls))

Per ordered pair, the operations of the row loop and front end plus the generated code of the region's
branch, and its math-library call sites.
"""
function vdw_region_counts(tab, ::Type{T}, k) where {T}
    out = Dict{Symbol, Any}()
    for r in REGIONS
        ir = region_ir(r, tab, T, k)
        out[r] = (; counts = plus(pair_front(k), line_counts(split(ir, '\n'))), calls = math_calls(ir))
    end
    return out
end

"""
    region_fractions(tab, x, y, z, q0, nsamples, seed) -> Dict(region => fraction)

The share of ordered pairs of distinct points in each region, from `nsamples` pairs drawn uniformly.
"""
function region_fractions(tab, x::AbstractVector{T}, y, z, q0, nsamples, seed) where {T}
    n = length(x)
    rng = Random.Xoshiro(seed)
    c = Dict(r => 0 for r in REGIONS)
    done = 0
    while done < nsamples
        i = rand(rng, 1:n)
        j = rand(rng, 1:n)
        i == j && continue
        R = sqrt((x[i] - x[j])^2 + (y[i] - y[j])^2 + (z[i] - z[j])^2)
        c[region_of(tab, R * q0[i], R * q0[j])] += 1
        done += 1
    end
    return Dict(r => c[r] / nsamples for r in REGIONS)
end

"""
    kept_region_fractions(tab, ws, nsamples, seed) -> Dict(region => fraction)

[`region_fractions`](@ref) over the kept points of a workspace prepared by `nlc_prepare!`: its first
`ws.nkept` entries, since its vectors are as long as its capacity.
"""
function kept_region_fractions(tab, ws::PureXC.NLCWorkspace, nsamples, seed)
    k = 1:ws.nkept
    return region_fractions(tab, view(ws.x, k), view(ws.y, k), view(ws.z, k), view(ws.p[1], k), nsamples, seed)
end

"""
    vdw_pair_limit(regions, fractions, rates, callns) -> (; ns, arithmetic_ns, math_ns)

The per-core limit per ordered pair: the fraction-weighted time of each region's arithmetic at the
slowest unit (`pair_time`) plus its math-library calls at `callns[:log]`, `callns[:log1p]`, `callns[:exp]` nanoseconds.
"""
function vdw_pair_limit(regions, fractions, rates::Rates, callns)
    arith = sum(fractions[r] * pair_time(regions[r].counts, rates).ns for r in REGIONS)
    math = sum(fractions[r] * sum(n * callns[f] for (f, n) in regions[r].calls) for r in REGIONS)
    return (; ns = arith + math, arithmetic_ns = arith, math_ns = math)
end

# Checks that every region function equals `vdw_kernel` on a point of its region; returns the regions hit.
function region_checks(tab, ::Type{T}, pts) where {T}
    hit = Set{Symbol}()
    for (d1, d2) in pts
        a, b = T(d1), T(d2)
        r = region_of(tab, a, b)
        want = PureXC.vdw_kernel(tab, a, b)
        got = region_value(r, tab, a, b, Val(1))
        got[1] == want.phi && got[2] == want.dphi_dd1 || throw(ErrorException("region $r differs from vdw_kernel at ($d1, $d2)"))
        region_value(r, tab, a, b, Val(0)) == want.phi || throw(ErrorException("region $r (order 0) differs at ($d1, $d2)"))
        push!(hit, r)
    end
    return hit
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
