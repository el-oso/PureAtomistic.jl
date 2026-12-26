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
        code_llvm(io, PureXC._nlc_half_sums!, (typeof(term), Val{1}, typeof(ws)); debuginfo = :none, optimize = true)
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
        code_native(io, PureXC._nlc_half_sums!, (typeof(term), Val{1}, typeof(ws)); debuginfo = :none)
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
        println(
            io, "per pair (lane-operations): fma ", c.fma, ", mul ", c.mul, ", add ", c.add, ", neg ", c.neg, ", div ", c.div, ", sqrt ", c.sqrt,
            ", load ", c.load, ", store ", c.store, ", gather ", c.gather, "; lanes ", c.lanes, ", pairs per iteration ", c.pairs_per_iteration
        )
        return nothing
    end

    plus(a::Counts, b::Counts) = Counts(
        a.fma + b.fma, a.mul + b.mul, a.add + b.add, a.neg + b.neg, a.div + b.div, a.sqrt + b.sqrt,
        a.load + b.load, a.store + b.store, a.gather + b.gather, 1, 1,
    )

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

    # ---------------------------------------------------------------------------------------------
    # vdW-DF1. A block of pairs goes through loops that hold one region of the kernel each (`src/nlc/vdw_block.jl`): no vector mixes regions, so the
    # limit is a sum over the regions, each weighted by its share of the pairs. The operations of a region are counted in the code of one pair, built
    # from the steps that the loops call, and charged at full vector width: the time of the slowest unit. log and log1p are inlined and
    # counted as arithmetic. Two costs are no floating-point operations and are measured instead: the listing of the pairs by region, and the load of table
    # cells that are not in the L1 cache. They are separate parts of the limit, so that a reader sees what bounds it.
    # ---------------------------------------------------------------------------------------------

    const REGIONS = (:small, :large, :cont, :asymptote)

    # The region `vdw_kernel` takes for the distances (d1, d2) (the order of its branches).
    function region_of(tab, d1::T, d2::T) where {T}
        d1 + d2 < tab.smax && return :small
        min(d1, d2) >= T(tab.dasym) && return :asymptote
        return max(d1, d2) > T(tab.hi_cont) ? :cont : :large
    end

    # One pair of a region: φ at order 0, φ and its partials at order 1, by the steps of the block loops.
    function region_pair(::Val{R}, tab, d1::T, d2::T, k::Val{K}) where {R, T, K}
        P = PureXC
        hi, lo = max(d1, d2), min(d1, d2)
        values = if R === :small
            s, t = P._small_coordinates(tab, d1, d2)
            P._small_values(tab, P._quintic(P._small_cells(tab, T), tab.ns, tab.nw, s, t, k)..., d1, d2)
        elseif R === :large
            s, t = P._large_coordinates(tab, hi, lo)
            P._large_values(tab, P._quintic(P._large_cells(tab, T), tab.nx, tab.ny, s, t, k)..., hi, lo)
        elseif R === :cont
            s, t = P._cont_coordinates(tab, hi, lo)
            P._cont_values(tab, P._quintic(P._cont_cells(tab, T), tab.nu, tab.nyc, s, t, k)..., hi, lo)
        else
            P._asymptote_values(d1, d2)
        end
        return K == 0 ? values[1] : values
    end

    # The operations of a pair outside the kernel: R and the two arguments, and the sums of both points.
    pair_front(::Val{0}) = Counts(4, 3, 3, 0, 0, 1, 6, 1, 0, 1, 1)
    pair_front(::Val{1}) = Counts(6, 5, 3, 0, 0, 1, 7, 2, 0, 1, 1)

    """
        vdw_region_counts(T, k) -> Dict(region => Counts)

    The operations of one pair in each region of the kernel, from the generated code of [`region_pair`](@ref), and of [`pair_front`](@ref).
    """
    function vdw_region_counts(::Type{T}, k::Val) where {T}
        out = Dict{Symbol, Counts}()
        for r in REGIONS
            io = IOBuffer()
            code_llvm(io, region_pair, (Val{r}, PureXC.VdWKernelTable, T, T, typeof(k)); debuginfo = :none, optimize = true)
            out[r] = plus(pair_front(k), line_counts(split(String(take!(io)), '\n')))
        end
        return out
    end

    # The numbers of `T` in a vector of the host: the lanes of the VV10 loop.
    host_lanes(::Type{T}) where {T} = pair_counts(pair_loop_ir(vv10(T), 8)).lanes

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
        vdw_pair_limit(regions, fractions, rates; grouping_ns, memory_ns) -> (; ns, arithmetic_ns, grouping_ns, memory_ns)

    The per-core limit per unordered pair in nanoseconds: the arithmetic (the slowest unit of each region, `pair_time`,
    weighted by the fractions), the listing by region and the load of the table cells, both measured.
    """
    function vdw_pair_limit(regions, fractions, rates::Rates; grouping_ns, memory_ns)
        arithmetic_ns = sum(fractions[r] * pair_time(regions[r], rates).ns for r in REGIONS)
        return (; ns = arithmetic_ns + grouping_ns + memory_ns, arithmetic_ns, grouping_ns, memory_ns)
    end

    # The arguments (d1, d2) of `count` pairs of the kept points of `ws` in blocks, along rows spread over the grid.
    function sample_pairs(ws::PureXC.NLCWorkspace{T, 1}, count) where {T}
        n, B = ws.nkept, PureXC._BLOCK
        blocks = Tuple{Vector{T}, Vector{T}}[]
        memory = PureXC._BlockMemory{T}()
        GC.@preserve memory begin
            c = PureXC._block(memory)
            for i in range(1, n - B; length = max(1, count ÷ B))
                row = round(Int, i)
                first_j = row + 1 + (row * 7919) % (n - B - row + 1)
                PureXC._pair_arguments!(c, ws, row, first_j:(first_j + B - 1))
                push!(blocks, (c.d1[1:B], c.d2[1:B]))
            end
        end
        return blocks
    end

    # The listing by region of every block; returns the pairs in the large region, so that the work is used.
    function group_blocks!(c::PureXC._Block, tab, blocks)
        large = 0
        for (d1, d2) in blocks
            copyto!(c.d1, d1)
            copyto!(c.d2, d2)
            large += PureXC._group_pairs!(c, tab, length(d1))[2]
        end
        return large
    end

    # The copies of `group_blocks!` alone.
    function copy_blocks!(c::PureXC._Block, blocks)
        for (d1, d2) in blocks
            copyto!(c.d1, d1)
            copyto!(c.d2, d2)
        end
        return c.d1[1]
    end

    # The grid coordinates of the pairs of each block that lie in the large region; with `cached`, moved into 8 × 4 cells, which stay in the
    # L1 cache, at the same places within the cell.
    function large_coordinates(tab, blocks::Vector{Tuple{Vector{T}, Vector{T}}}, cached::Bool) where {T}
        near(x, n) = x - floor(x) + mod(floor(x), n)
        out = Tuple{Vector{T}, Vector{T}}[]
        for (d1, d2) in blocks
            at = [PureXC._large_coordinates(tab, max(a, b), min(a, b)) for (a, b) in zip(d1, d2) if region_of(tab, a, b) === :large]
            isempty(at) || push!(out, cached ? (near.(first.(at), 8), near.(last.(at), 4)) : (first.(at), last.(at)))
        end
        return out
    end

    # The cells at every block of coordinates.
    function evaluate_cells!(c::PureXC._Block{T}, tab, coordinates, k) where {T}
        for (s, t) in coordinates
            copyto!(c.s, s)
            copyto!(c.t, t)
            PureXC._block_cells!(c, PureXC._large_cells(tab, T), tab.nx, tab.ny, length(s), k)
        end
        return c.v[1]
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
    for T in (Float64, Float32), k in (Val(0), Val(1)), (r, counts) in NLCLimit.vdw_region_counts(T, k)
        print("vdW-DF1 ", T, " ", k, " ", r, ": ")
        NLCLimit.report(stdout, counts)
    end
end
