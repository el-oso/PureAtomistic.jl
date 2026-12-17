# The hardware-limit share of the vdW-DF1 cells of a cells record (`nlc_g4.jl cells`), recomputed with
# the region fractions of the kept points (`NLCLimit.kept_region_fractions`), without timing anything.
#
#     julia --project=PureXC/bench PureXC/bench/nlc_reshare.jl <cells.json>
#
# For each round and vdW-DF1 cell the limit is rebuilt from what the round recorded (region operation
# counts, unit rates, math-library call times) and the fractions of the cell's grid, drawn as
# `nlc_cell.jl` draws them (400 000 pairs, seed 1); the share is the limit time per pair times the
# recorded pairs per second. The measured times are not changed. The recorded limit is first rebuilt from
# the recorded fractions and must agree with the recorded value, which checks the rebuild. The record
# is rewritten in place (through a temporary file) and each cell's old and new median share is printed.
using JSON, PureXC, Printf, Statistics
include(joinpath(@__DIR__, "nlc_grid.jl"))
include(joinpath(@__DIR__, "nlc_limit.jl"))

const FRACTION_SAMPLES = 400_000
const FRACTION_SEED = 1

function region_fractions_of(size, ::Type{T}) where {T}
    grid = NLCGrid.molecular_grid(; getproperty(NLCGrid.SIZES, Symbol(size))...)
    term = vdw_df1(T)
    ws = nlc_workspace(term, length(grid))
    kept = nlc_prepare!(ws, term, Val(0), T.(grid.r), T.(grid.w), T.(grid.n), T.(grid.sigma))
    return kept, NLCLimit.kept_region_fractions(PureXC.VDW_KERNEL_TABLE, ws, FRACTION_SAMPLES, FRACTION_SEED)
end

function counts_of(d)
    return NLCLimit.Counts(
        d["fma"], d["mul"], d["add"], d["neg"], d["div"], d["sqrt"], d["load"], d["store"], d["gather"],
        d["pairs_per_iteration"], d["lanes"],
    )
end

function limit_of(lim, fractions)
    regions = Dict(Symbol(r) => (; counts = counts_of(d), calls = Dict(Symbol(f) => n for (f, n) in d["calls"])) for (r, d) in lim["region_counts"])
    q = lim["rates_lane_ops_per_ns"]
    rates = NLCLimit.Rates("measured", q["fma"], q["mul"], q["add"], q["div"], lim["fp_units_shared"], q["sqrt"])
    callns = Dict(Symbol(f) => v for (f, v) in lim["math_call_ns"])
    return NLCLimit.vdw_pair_limit(regions, fractions, rates, callns)
end

function main(args)
    length(args) == 1 || error("usage: nlc_reshare.jl <cells.json>")
    path = args[1]
    doc = JSON.parsefile(path)
    doc["kind"] == "nlc cells" || error("not a cells record: ", path)
    fracs = Dict{Tuple{String, String}, Any}()
    old = Dict{String, Vector{Float64}}()
    new = Dict{String, Vector{Float64}}()
    for round in doc["rounds"], (key, cell) in round["cells"]
        cell["term"] == "vdw_df1" || continue
        size, prec = cell["size"], cell["precision"]
        T = prec == "Float64" ? Float64 : Float32
        kept, frac = get!(() -> region_fractions_of(size, T), fracs, (size, prec))
        kept == cell["kept"] || error(key, ": the grid keeps ", kept, " points, the record ", cell["kept"])
        lim = cell["limit"]
        recorded = Dict(Symbol(r) => v for (r, v) in lim["region_fractions"])
        isapprox(limit_of(lim, recorded).ns, lim["limit_ns_per_pair"]; rtol = 1.0e-12) ||
            error(key, ": the rebuilt limit does not reproduce the recorded one")
        l = limit_of(lim, frac)
        push!(get!(old, key, Float64[]), lim["share"])
        lim["limit_ns_per_pair"] = l.ns
        lim["limit_arithmetic_ns_per_pair"] = l.arithmetic_ns
        lim["limit_math_ns_per_pair"] = l.math_ns
        lim["region_fractions"] = Dict(string(r) => v for (r, v) in frac)
        lim["share"] = l.ns * 1.0e-9 * cell["pairs_per_second"]
        push!(get!(new, key, Float64[]), lim["share"])
    end
    isempty(new) && error("no vdW-DF1 cell in ", path)
    tmp = path * ".tmp"
    open(io -> JSON.print(io, doc, 1), tmp, "w")
    mv(tmp, path; force = true)
    @printf("%-26s %10s %10s\n", "cell", "old share", "new share")
    for key in sort!(collect(keys(new)))
        @printf("%-26s %10.4f %10.4f\n", key, median(old[key]), median(new[key]))
    end
    for (size, prec) in sort!(collect(keys(fracs)))
        frac = fracs[(size, prec)][2]
        println(size, " ", prec, " fractions: ", join(("$r $(round(frac[r]; digits = 4))" for r in NLCLimit.REGIONS), ", "))
    end
    return nothing
end

main(ARGS)
