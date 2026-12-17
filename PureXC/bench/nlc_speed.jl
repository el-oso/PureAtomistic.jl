# Whole-grid VV10 potential (`nlc_evaluate!` at order 1, one thread) on a molecular-like grid: median
# time per call, nanoseconds per pair and pairs per second, and the achieved share of this machine's
# per-core limit (`nlc_limit.jl`). The unit rates of this machine are measured by `nlc_micro.jl`
# (NCHAINS independent chains of one vector operation, median of Chairmarks samples), so the limit is
# labeled as measured.
#
#     julia -t 1 --project=PureXC/bench PureXC/bench/nlc_speed.jl [small|large|<grid file>] [seconds] [vv10|vdw_df1]
#
# `small` and `large` generate the two grids of `nlc_grid.jl` (about 5 000 and 20 000 points above
# the threshold); a path reads a grid file in the same format. The term is VV10 with b = 6,
# C = 0.01 and the density threshold 1e-13 (ωB97M-V). The grid is also written to the file named by
# NLC_GRID_OUT when it is set, for the ERKALE harness.
# With `vdw_df1` the term is vdW-DF1 (density threshold 1e-15) on the same grid; its row sums visit every
# ordered pair (no half sum, no loop to count), so the report gives the time per ordered pair and per
# unordered pair, the latter comparable with the VV10 figure, and no hardware limit.
using Chairmarks, PureXC, Printf, Statistics
include(joinpath(@__DIR__, "nlc_grid.jl"))
include(joinpath(@__DIR__, "nlc_limit.jl"))
include(joinpath(@__DIR__, "nlc_micro.jl"))

# Seconds per vector operation of `op` with `N` lanes, from the median of the samples.
# A 1.0 the compiler cannot see, so that the kernels' constants are not folded.
runtime_one() = parse(Float64, get(ENV, "NLC_ONE", "1"))

function seconds_per_op(op, ::Val{N}, budget) where {N}
    one = runtime_one()
    iters = 20_000
    NLCMicro.run_op(op, Val(N), 16, one)
    s = median(x.time for x in (@be NLCMicro.run_op(op, Val(N), iters, one) seconds = budget).samples)
    return s / (iters * NLCMicro.NCHAINS)
end

# This machine's rates in lane-operations per nanosecond, from the vector width of the compiled loop; add
# shares the floating-point units with fma and mul on Apple silicon and has its own on x86-64, as in
# `nlc_cell.jl`.
function measured_rates(lanes, budget)
    n = Val(lanes)
    tfma = seconds_per_op(NLCMicro.FMA(), n, budget)
    tmul = seconds_per_op(NLCMicro.Mul(), n, budget)
    tadd = seconds_per_op(NLCMicro.Add(), n, budget)
    tdiv = seconds_per_op(NLCMicro.Div(), n, budget)
    @printf("unit throughput, %d lanes: fma %.4f ns, mul %.4f ns, add %.4f ns, div %.4f ns per vector operation\n", lanes, 1.0e9 * tfma, 1.0e9 * tmul, 1.0e9 * tadd, 1.0e9 * tdiv)
    rate(t) = lanes / (1.0e9 * t)
    return NLCLimit.Rates("measured", rate(tfma), rate(tmul), rate(tadd), rate(tdiv), Sys.isapple())
end

function main(args)
    which = isempty(args) ? "small" : args[1]
    budget = length(args) > 1 ? parse(Float64, args[2]) : 3.0
    grid = which in ("small", "large") ? NLCGrid.molecular_grid(; getproperty(NLCGrid.SIZES, Symbol(which))...) : NLCGrid.read_grid(which)
    haskey(ENV, "NLC_GRID_OUT") && NLCGrid.write_grid(ENV["NLC_GRID_OUT"], grid)
    which_term = length(args) > 2 ? args[3] : "vv10"
    which_term in ("vv10", "vdw_df1") || throw(ArgumentError("term must be vv10 or vdw_df1, got $which_term"))
    term = which_term == "vdw_df1" ? vdw_df1() : vv10(Float64; b = 6.0, C = 0.01, density_threshold = 1.0e-13)
    kept = count(>=(term.density), grid.n)
    N = length(grid)
    ws = nlc_workspace(term, N)
    out = (; e = zeros(N), vrho = zeros(N), vsigma = zeros(N))
    nlc_evaluate!(out, ws, term, Val(1), grid.r, grid.w, grid.n, grid.sigma)
    t = median(x.time for x in (@be nlc_evaluate!($out, $ws, $term, Val(1), $(grid.r), $(grid.w), $(grid.n), $(grid.sigma)) seconds = budget).samples)
    np = NLCLimit.pairs(kept)
    if which_term == "vdw_df1"
        @printf("grid: %d points, %d kept, %.1f decades of density\n", N, kept, NLCGrid.density_decades(grid))
        @printf("vdW-DF1 order-1 potential: %.4f ms, %.4f ns per ordered pair, %.4f ns per unordered pair\n", 1.0e3 * t, 1.0e9 * t / (kept * (kept - 1)), 1.0e9 * t / np)
        return nothing
    end
    pps = np / t
    @printf("grid: %d points, %d kept (density >= 1e-13), %.1f decades of density\n", N, kept, NLCGrid.density_decades(grid))
    @printf("order-1 potential: %.4f ms, %d pairs, %.4f ns per pair, %.4g pairs per second\n", 1.0e3 * t, np, 1.0e9 * t / np, pps)
    counts = NLCLimit.pair_counts(NLCLimit.pair_loop_ir(term, 8))
    NLCLimit.report(stdout, counts)
    rates = measured_rates(counts.lanes, budget)
    lim = NLCLimit.pair_time(counts, rates)
    @printf("per-core limit (%s): %.4f ns per pair (%s), %.4g pairs per second; achieved share %.3f\n", rates.name, lim.ns, lim.unit, 1.0e9 / lim.ns, NLCLimit.share(counts, rates, pps))
    z = NLCLimit.zen5_rates()
    zl = NLCLimit.pair_time(counts, z)
    @printf("per-core limit (%s at 2000 MHz): %.4f ns per pair (%s)\n", z.name, zl.ns, zl.unit)
    return nothing
end

main(ARGS)
