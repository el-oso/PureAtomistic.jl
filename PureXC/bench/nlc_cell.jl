# One timed cell of the nonlocal bench in a child process (one thread): the whole-grid `nlc_evaluate!`
# of VV10 or vdW-DF1 at order 0 or 1 in Float64 or Float32, on the benchmark grid of `nlc_grid.jl`.
# Prints one line, `RESULT<TAB><json>`: the raw per-call times, their median, the pairs visited, the
# operation counts and measured unit rates of the pair loop, and the achieved share of the per-core
# limit (`nlc_limit.jl`).
#
#     julia -t 1 --project=PureXC/bench PureXC/bench/nlc_cell.jl <vv10|vdw_df1> <0|1> <Float64|Float32> <small|large> [seconds]
#
# Pairs visited: VV10 at order 1 sums each unordered pair once (the half sum); every other cell visits
# each ordered pair of distinct kept points. The limit of a VV10 cell is the slowest unit (fused
# multiply-add and multiply, add, divide) over the loop's counted lane-operations at the unit rates
# measured in this process (`nlc_micro.jl`), with the floating-point units shared on Apple silicon and
# separate for add on x86-64; the vdW-DF1 limit adds the math-library calls at their measured throughput
# to the region-weighted arithmetic limit of its four regions (`nlc_limit.jl`).
using Chairmarks, JSON, PureXC, Printf, Random, Statistics
include(joinpath(@__DIR__, "nlc_grid.jl"))
include(joinpath(@__DIR__, "nlc_limit.jl"))
include(joinpath(@__DIR__, "nlc_micro.jl"))

# A fixed scalar loop that touches nothing of PureXC: it moves with the speed of the core alone.
function scalar_loop(x, n)
    for i in 1:n
        x = muladd(x, 0.9999999, 1.0e-9 * i)
    end
    return x
end

calibrate() = median(s.time for s in (@be scalar_loop(1.0, 1_000_000) seconds = 0.1).samples)

# The current clock in MHz of the CPU this process runs on (Linux), else NaN.
function clock_mhz()
    Sys.islinux() || return NaN
    stat = read("/proc/self/stat", String)
    cpu = parse(Int, split(stat[(findlast(')', stat) + 2):end])[37])
    current = -1
    for line in eachline("/proc/cpuinfo")
        m = match(r"^processor\s*:\s*(\d+)", line)
        isnothing(m) || (current = parse(Int, m[1]))
        m = match(r"^cpu MHz\s*:\s*([0-9.]+)", line)
        isnothing(m) || current != cpu || return parse(Float64, m[1])
    end
    return NaN
end

function seconds_per_op(::Type{T}, op, lanes, budget) where {T}
    iters = 20_000
    NLCMicro.run_op(T, op, Val(lanes), 16, 1.0)
    t = median(x.time for x in (@be NLCMicro.run_op($T, $op, Val($lanes), $iters, 1.0) seconds = budget).samples)
    return t / (iters * NLCMicro.NCHAINS)
end

# Unit rates in lane-operations per nanosecond for `lanes`-wide operations of `T`.
function measured_rates(::Type{T}, lanes) where {T}
    rate(op) = lanes / (1.0e9 * seconds_per_op(T, op, lanes, 0.3))
    return NLCLimit.Rates("measured", rate(NLCMicro.FMA()), rate(NLCMicro.Mul()), rate(NLCMicro.Add()), rate(NLCMicro.Div()), Sys.isapple(), rate(NLCMicro.Sqrt()))
end

# Nanoseconds per call of the math-library functions at arguments in the ranges the kernel passes them.
function math_call_ns(::Type{T}) where {T}
    rng = Random.Xoshiro(7)
    hi = T.(exp.(rand(rng, 1024) .* 6))
    lo = T.(0.5 .+ 20 .* rand(rng, 1024))
    ex = T.(-10.6 .+ 0.01 .* rand(rng, 1024))
    loop(f, a) = (s = zero(T); for x in a; s += f(x); end; s)
    ns(f, a) = 1.0e9 * median(x.time for x in (@be loop($f, $a) seconds = 0.3).samples) / length(a)
    return Dict(:log => ns(log, hi), :log1p => ns(log1p, lo), :exp => ns(exp, ex))
end

counts_dict(c) = Dict(string(f) => getfield(c, f) for f in fieldnames(NLCLimit.Counts))
rates_dict(r) = Dict("fma" => r.fma, "mul" => r.mul, "add" => r.add, "div" => r.divide, "sqrt" => r.sqrt)

function limit_vv10(term, order, k, T, pps)
    ir = order == 1 ? NLCLimit.pair_loop_ir(term, 8) : NLCLimit.accumulate_ir(term, k)
    c = NLCLimit.pair_counts(ir)
    rates = measured_rates(T, c.lanes)
    lim = NLCLimit.pair_time(c, rates)
    alt = NLCLimit.Rates(rates.name, rates.fma, rates.mul, rates.add, rates.divide, !rates.shared_fp, rates.sqrt)
    return Dict{String, Any}(
        "counts" => counts_dict(c), "limit_ns_per_pair" => lim.ns, "limit_unit" => string(lim.unit),
        "share" => NLCLimit.share(c, rates, pps), "share_other_sharing" => NLCLimit.share(c, alt, pps),
        "fp_units_shared" => rates.shared_fp, "rates_lane_ops_per_ns" => rates_dict(rates),
    )
end

function limit_vdw(ws, k, T, pps)
    tab = PureXC.VDW_KERNEL_TABLE
    NLCLimit.region_checks(tab, T, [(0.3, 0.2), (1.5, 2.5), (5.0, 40.0), (300.0, 2.0), (250.0, 250.0)]) == Set(NLCLimit.REGIONS) ||
        error("the region functions do not cover the four regions")
    regions = NLCLimit.vdw_region_counts(tab, T, k)
    frac = NLCLimit.region_fractions(tab, ws.x, ws.y, ws.z, ws.p[1], 400_000, 1)
    rates = measured_rates(T, 1)
    callns = math_call_ns(T)
    lim = NLCLimit.vdw_pair_limit(regions, frac, rates, callns)
    return Dict{String, Any}(
        "limit_ns_per_pair" => lim.ns, "limit_arithmetic_ns_per_pair" => lim.arithmetic_ns, "limit_math_ns_per_pair" => lim.math_ns,
        "share" => lim.ns * 1.0e-9 * pps, "fp_units_shared" => rates.shared_fp, "rates_lane_ops_per_ns" => rates_dict(rates),
        "region_fractions" => Dict(string(r) => v for (r, v) in frac), "math_call_ns" => Dict(string(f) => v for (f, v) in callns),
        "region_counts" => Dict(string(r) => merge(counts_dict(regions[r].counts), Dict("calls" => Dict(string(f) => v for (f, v) in regions[r].calls))) for r in NLCLimit.REGIONS),
    )
end

function main(args)
    length(args) in (4, 5) || error("usage: nlc_cell.jl <vv10|vdw_df1> <0|1> <Float64|Float32> <small|large> [seconds]")
    which, order, tname, size = args[1], parse(Int, args[2]), args[3], args[4]
    budget = length(args) > 4 ? parse(Float64, args[5]) : 3.0
    which in ("vv10", "vdw_df1") || error("term must be vv10 or vdw_df1")
    order in (0, 1) || error("order must be 0 or 1")
    T = tname == "Float64" ? Float64 : tname == "Float32" ? Float32 : error("precision must be Float64 or Float32")
    Threads.nthreads() == 1 || error("expected one thread, got ", Threads.nthreads())
    k = Val(order)
    grid = NLCGrid.molecular_grid(; getproperty(NLCGrid.SIZES, Symbol(size))...)
    term = which == "vdw_df1" ? vdw_df1(T) : vv10(T; b = 6.0, C = 0.01, density_threshold = 1.0e-13)
    N = length(grid)
    r, w, n, sg = T.(grid.r), T.(grid.w), T.(grid.n), T.(grid.sigma)
    ws = nlc_workspace(term, N)
    out = iszero(order) ? (; e = zeros(T, N)) : (; e = zeros(T, N), vrho = zeros(T, N), vsigma = zeros(T, N))
    E = nlc_evaluate!(out, ws, term, k, r, w, n, sg)
    kept = ws.nkept
    cal0, mhz0 = calibrate(), clock_mhz()
    samples = [s.time for s in (@be nlc_evaluate!($out, $ws, $term, $k, $r, $w, $n, $sg) seconds = budget).samples]
    cal1, mhz1 = calibrate(), clock_mhz()
    t = median(samples)
    half = which == "vv10" && order == 1
    pairs = half ? NLCLimit.pairs(kept) : kept * (kept - 1)
    pps = pairs / t
    limit = which == "vv10" ? limit_vv10(term, order, k, T, pps) : limit_vdw(ws, k, T, pps)
    rec = Dict(
        "term" => which, "order" => order, "precision" => tname, "size" => size, "npoints" => N, "kept" => kept, "pairs" => pairs,
        "pairs_are" => half ? "unordered" : "ordered", "energy" => Float64(E),
        "median_seconds" => t, "samples" => samples, "ns_per_pair" => 1.0e9 * t / pairs, "pairs_per_second" => pps,
        "calibration_before" => cal0, "calibration_after" => cal1, "clock_mhz_before" => (isnan(mhz0) ? nothing : mhz0), "clock_mhz_after" => (isnan(mhz1) ? nothing : mhz1),
        "limit" => limit, "julia" => string(VERSION), "check_bounds" => Base.JLOptions().check_bounds,
    )
    println("RESULT\t", JSON.json(rec))
    return nothing
end

main(ARGS)
