# Interleaved timing of the nonlocal cells (VV10 and vdW-DF1) and of the re-timed cells against a base
# tree, in rounds of fresh one-thread child processes.
#
#   julia --project=PureXC/bench PureXC/bench/nlc_g4.jl cells  <out.json> [rounds] [seconds]
#   julia --project=PureXC/bench PureXC/bench/nlc_g4.jl retime <base tree> <out.json> [rounds]
#   julia --project=PureXC/bench PureXC/bench/nlc_g4.jl report <out.json>
#
# `cells`: every round times each cell of CELLS in a child (`nlc_cell.jl`) and, for each size, ERKALE's
# VV10 kernel (the driver of the nlc-erkale harness, `ERKALE_REF` the build directory, `NLC_ERKALE_HARNESS`
# the path of its `erkale_compare.jl`) next to the VV10 order-1 Float64 cell; the order of the two flips
# every round. The two codes first agree on E_nl on the same grid.
#
# `retime`: every round starts one PureXC child of this tree and one of the base tree (each the PureXC
# arm of `libxc_speed.jl`, its points and 0.1 s Chairmarks budget) and times each RETIME cell in both,
# the order within a cell alternating from cell to cell and round to round. The record holds each
# round's median per cell and tree.
#
# Speed-up is reference time over PureXC time (above 1 means PureXC is faster). On Linux the children run
# on CPU NLC_CPU (default 6) and a record carries the load and clock readings taken around every child.
# The record names no host and no path.
using JSON, Printf, Statistics

const BENCH = @__DIR__
const CELLS = [(t, k, p, s) for s in ("small", "large") for t in ("vv10", "vdw_df1") for k in (0, 1) for p in ("Float64", "Float32")]
const RETIME = [
    ("tpss", :restricted, 1, "Float32"), ("tpss", :restricted, 2, "Float32"), ("tpss", :polarized, 1, "Float32"), ("tpss", :polarized, 2, "Float32"),
    ("tpss_c", :restricted, 1, "Float32"), ("tpss_c", :restricted, 2, "Float32"), ("tpss_c", :polarized, 1, "Float32"), ("tpss_c", :polarized, 2, "Float32"),
    ("b2plyp", :polarized, 1, "Float32"), ("b2plyp", :polarized, 1, "Float64"), ("b2plyp", :polarized, 2, "Float32"), ("b2plyp", :polarized, 2, "Float64"),
    ("lyp_c", :polarized, 1, "Float64"),
    ("b88_vdw", :restricted, 1, "Float32"), ("b88_vdw", :polarized, 1, "Float32"),
]
const ERKALE_PARAMS = (6.0, 0.01, 1.0e-13)
include(joinpath(BENCH, "children.jl"))
include(joinpath(BENCH, "nlc_grid.jl"))
haskey(ENV, "NLC_ERKALE_HARNESS") && include(ENV["NLC_ERKALE_HARNESS"])

pin(cmd) = Sys.islinux() ? `taskset -c $(get(ENV, "NLC_CPU", "6")) $cmd` : cmd
# One OpenMP thread for the child processes that `f` starts.
one_thread(f) = withenv(f, "OMP_NUM_THREADS" => "1")

function hardware()
    Sys.isapple() && return strip(read(`sysctl -n machdep.cpu.brand_string`, String))
    return strip(match(r"^model name\s*:\s*(.*)$"m, read("/proc/cpuinfo", String))[1])
end

# Load average and, on Linux, the highest CPU clock (MHz) and temperature (degrees C) of the machine now.
function machine_state()
    Sys.islinux() || return Dict{String, Any}()
    d = Dict{String, Any}("load1" => parse(Float64, split(read("/proc/loadavg", String))[1]))
    mhz = [parse(Float64, m[1]) for m in eachmatch(r"^cpu MHz\s*:\s*([0-9.]+)"m, read("/proc/cpuinfo", String))]
    isempty(mhz) || (d["max_cpu_mhz"] = maximum(mhz))
    for dir in (isdir("/sys/class/hwmon") ? readdir("/sys/class/hwmon"; join = true) : String[])
        isfile(joinpath(dir, "name")) && strip(read(joinpath(dir, "name"), String)) == "k10temp" || continue
        d["temp_c"] = parse(Int, strip(read(joinpath(dir, "temp1_input"), String))) / 1000
        break
    end
    return d
end

function run_cell(args, budget)
    cmd = pin(`$(Base.julia_cmd()) --startup-file=no -t 1 --project=$BENCH $(joinpath(BENCH, "nlc_cell.jl")) $args $budget`)
    before = machine_state()
    out = one_thread(() -> read(cmd, String))
    after = machine_state()
    line = first(filter(l -> startswith(l, "RESULT\t"), split(out, '\n')))
    rec = JSON.parse(line[(length("RESULT\t") + 1):end])
    rec["machine_before"] = before
    rec["machine_after"] = after
    return rec
end

function erkale_run(grid_file, reps)
    ref = ENV["ERKALE_REF"]
    b, C, thr = ERKALE_PARAMS
    args = String[joinpath(ref, "vv10_driver"), grid_file, string(b), string(C), string(thr), string(reps)]
    before = machine_state()
    r = ErkaleCompare.parse_driver_output(one_thread(() -> read(pin(Cmd(args)), String)))
    return Dict{String, Any}("npoints" => r.npoints, "energy" => r.E_nl, "median_seconds" => r.median_seconds, "min_seconds" => r.min_seconds, "machine_before" => before, "machine_after" => machine_state())
end

function git_label(dir)
    return strip(read(`git -C $dir rev-parse --short HEAD`, String))
end

function write_doc(path, doc)
    tmp = path * ".tmp"
    open(io -> JSON.print(io, doc, 1), tmp, "w")
    return mv(tmp, path; force = true)
end

function cells_main(out, rounds, budget)
    dir = mktempdir()
    files = Dict(s => joinpath(dir, "grid_$s.txt") for s in ("small", "large"))
    for s in keys(files)
        NLCGrid.write_grid(files[s], NLCGrid.molecular_grid(; getproperty(NLCGrid.SIZES, Symbol(s))...))
    end
    doc = Dict{String, Any}(
        "kind" => "nlc cells", "hardware" => hardware(), "julia" => string(VERSION), "commit" => git_label(joinpath(BENCH, "..")),
        "erkale_commit" => "b389f5c44b5f960cda3a1d37bc93f6dfe454d790", "erkale_parameters" => collect(ERKALE_PARAMS),
        "rounds_requested" => rounds, "budget_seconds" => budget, "rounds" => Any[], "complete" => false,
    )
    for round in 1:rounds
        rec = Dict{String, Any}("cells" => Dict{String, Any}(), "erkale" => Dict{String, Any}())
        for (t, k, p, s) in CELLS
            key = "$t $k $p $s"
            if t == "vv10" && k == 1 && p == "Float64"
                erk_first = isodd(round)
                erk_first && (rec["erkale"][s] = erkale_run(files[s], 5))
                rec["cells"][key] = run_cell([t, string(k), p, s], budget)
                erk_first || (rec["erkale"][s] = erkale_run(files[s], 5))
            else
                rec["cells"][key] = run_cell([t, string(k), p, s], budget)
            end
            @printf("round %d  %-26s %9.4f ms  share %.3f\n", round, key, 1.0e3 * rec["cells"][key]["median_seconds"], rec["cells"][key]["limit"]["share"])
            flush(stdout)
        end
        for s in ("small", "large")
            e, x = rec["erkale"][s]["energy"], rec["cells"]["vv10 1 Float64 $s"]["energy"]
            abs(e - x) <= 1.0e-10 * abs(e) || error("E_nl differs on the $s grid: ERKALE $e, PureXC $x")
        end
        push!(doc["rounds"], rec)
        doc["complete"] = round == rounds
        write_doc(out, doc)
    end
    return nothing
end

# One PureXC child (the PureXC arm of the tree's `libxc_speed.jl`) of `tree`.
function start_child(tree)
    bench = joinpath(tree, "PureXC", "bench")
    cmd = pin(`$(Base.julia_cmd()) --startup-file=no -t 1 --project=$bench $(joinpath(bench, "libxc_speed.jl")) --child purexc 1000000`)
    p = one_thread(() -> open(cmd, "r+"))
    ready = false
    try
        while !ready && !eof(p)
            ready = readline(p) == "READY"
        end
        ready || error("a child of ", tree, " ended before it was ready")
    catch
        reap_children((p,))
        rethrow()
    end
    return p
end

function time_in(p, cell)
    println(p, join(cell, '\t'))
    flush(p)
    while !eof(p)
        f = split(readline(p), '\t')
        f[1] == "RESULT" && return (; median = parse(Float64, f[3]), cal0 = parse(Float64, f[4]), cal1 = parse(Float64, f[5]), samples = parse(Int, f[6]))
    end
    error("a child ended before the result of ", cell)
end

# NLC_RETIME_ONLY, a comma-separated list of "name spin k prec" labels, restricts the re-time to those cells.
function retime_cells()
    only = get(ENV, "NLC_RETIME_ONLY", "")
    isempty(only) && return RETIME
    want = Set(strip.(split(only, ',')))
    cells = filter(c -> "$(c[1]) $(c[2]) k=$(c[3]) $(c[4])" in want, RETIME)
    length(cells) == length(want) || error("NLC_RETIME_ONLY names a cell that is not in the re-time list: ", only)
    return cells
end

function retime_main(base, out, rounds)
    head = joinpath(BENCH, "..", "..")
    doc = Dict{String, Any}(
        "kind" => "retime", "hardware" => hardware(), "julia" => string(VERSION), "head" => git_label(head), "base" => git_label(base),
        "rounds_requested" => rounds, "rounds" => Any[], "complete" => false,
    )
    for round in 1:rounds
        procs = Dict{String, Base.Process}()
        rec = Dict{String, Any}()
        try
            procs["head"] = start_child(head)
            procs["base"] = start_child(base)
            for (i, (name, spin, k, prec)) in enumerate(retime_cells())
                order = isodd(round + i) ? ("head", "base") : ("base", "head")
                r = Dict{String, Any}()
                for arm in order
                    before = machine_state()
                    t = time_in(procs[arm], (name, spin, k, prec))
                    r[arm] = Dict("median_seconds" => t.median, "calibration_before" => t.cal0, "calibration_after" => t.cal1, "samples" => t.samples, "machine_before" => before, "machine_after" => machine_state())
                end
                r["order"] = collect(order)
                rec["$name $spin k=$k $prec"] = r
                @printf("round %d  %-30s head %.6g s  base %.6g s  speed-up %.4f\n", round, "$name $spin k=$k $prec", r["head"]["median_seconds"], r["base"]["median_seconds"], r["base"]["median_seconds"] / r["head"]["median_seconds"])
                flush(stdout)
            end
            for p in values(procs)
                println(p, "END")
                flush(p)
            end
            for (arm, p) in procs
                wait(p)
                success(p) || error("the $arm child failed")
            end
        finally
            reap_children(procs)
        end
        push!(doc["rounds"], rec)
        doc["complete"] = round == rounds
        write_doc(out, doc)
    end
    return nothing
end

function report_main(path)
    doc = JSON.parsefile(path)
    println(doc["kind"], " on ", doc["hardware"], ", Julia ", doc["julia"], ", ", length(doc["rounds"]), " rounds", doc["complete"] ? "" : " (incomplete)")
    if doc["kind"] == "nlc cells"
        @printf("%-26s %12s %10s %9s %8s  %s\n", "cell", "median ms", "ns/pair", "share", "min/max", "limit unit")
        for key in keys(doc["rounds"][1]["cells"])
            rs = [r["cells"][key] for r in doc["rounds"]]
            sh = [r["limit"]["share"] for r in rs]
            @printf("%-26s %12.4f %10.4f %9.3f %4.2f/%4.2f  %s\n", key, 1.0e3 * median(r["median_seconds"] for r in rs), median(r["ns_per_pair"] for r in rs), median(sh), minimum(sh), maximum(sh), get(rs[1]["limit"], "limit_unit", "regions"))
        end
        for s in ("small", "large")
            ers = [r["erkale"][s] for r in doc["rounds"]]
            xs = [r["erkale"][s]["median_seconds"] / r["cells"]["vv10 1 Float64 $s"]["median_seconds"] for r in doc["rounds"]]
            xs32 = [r["erkale"][s]["median_seconds"] / r["cells"]["vv10 1 Float32 $s"]["median_seconds"] for r in doc["rounds"]]
            @printf("ERKALE %-6s %.4f ms; speed-up vs PureXC VV10 order 1 Float64: median %.3f min %.3f (Float32: median %.3f min %.3f)\n", s, 1.0e3 * median(e["median_seconds"] for e in ers), median(xs), minimum(xs), median(xs32), minimum(xs32))
        end
    else
        @printf("%-34s %12s %12s %9s %7s\n", "cell", "base s", "head s", "speed-up", "min")
        for key in keys(doc["rounds"][1])
            rs = [r[key] for r in doc["rounds"]]
            xs = [r["base"]["median_seconds"] / r["head"]["median_seconds"] for r in rs]
            @printf("%-34s %12.6g %12.6g %9.4f %7.4f\n", key, median(r["base"]["median_seconds"] for r in rs), median(r["head"]["median_seconds"] for r in rs), median(xs), minimum(xs))
        end
    end
    return nothing
end

function main(args)
    mode = isempty(args) ? "" : args[1]
    if mode == "cells" && length(args) in (2, 3, 4)
        cells_main(args[2], length(args) > 2 ? parse(Int, args[3]) : 7, length(args) > 3 ? parse(Float64, args[4]) : 3.0)
    elseif mode == "retime" && length(args) in (3, 4)
        retime_main(args[2], args[3], length(args) > 3 ? parse(Int, args[4]) : 7)
    elseif mode == "report" && length(args) == 2
        report_main(args[2])
    else
        error("usage: nlc_g4.jl cells <out> [rounds] [seconds] | retime <base tree> <out> [rounds] | report <out>")
    end
    return nothing
end

main(ARGS)
