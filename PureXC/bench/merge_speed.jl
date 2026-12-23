# Merges the cells of speed records into a committed speed record.
#
#   julia --project=PureXC/bench PureXC/bench/merge_speed.jl <record.json> [<part.json>...]
#
# Each part is a complete record of libxc_speed.jl, typically of a run limited with
# PUREXC_SPEED_ONLY. Its cells replace the record's cells with the same key (see `cell_key`) and
# its other cells are appended; every other cell of the record stays as recorded. Each cell keeps
# its own per-round data and carries `purexc_commit`, the commit it was timed at, and `clock`,
# the processor clock of its run (MHz before and after, `null` where the run did not record it);
# a cell without them takes its record's top-level `purexc_commit` and `clock`, and the record's
# top-level fields stay those of its own run. A part's populations replace the record's for the
# same functional and spin case. The script refuses a part that is not `complete`, holds fewer
# rounds than `rounds_requested`, has a nonzero `bench_exit_status`, or differs from the record in
# hardware, points, seed, population, Julia version, Libxc identity, rustxc commit or gate run. The
# `pass` and `meets_goal` of every cell are formed again from the recorded `median`, `target` and `goal`, and each cell
# whose `pass` changes by it is printed. With no part, only that is done.
using JSON

cell_key(c) = "$(c["functional"]) $(c["spin"]) k=$(c["order"]) $(c["precision"])"

const PINNED = ("hardware", "points", "seed", "population", "julia_version", "libxc_version", "libxc_build", "rustxc_commit", "gate_run")

function merge_speed!(rec, part, partpath)
    get(part, "complete", false) === true && length(part["rounds"]) == part["rounds_requested"] && iszero(get(part, "bench_exit_status", 0)) ||
        error(basename(partpath), " is not a complete record of every requested round with bench exit status 0")
    for k in PINNED
        rec[k] == part[k] || error(basename(partpath), ": $k is $(repr(part[k])), the record's is $(repr(rec[k]))")
    end
    index = Dict(cell_key(c) => i for (i, c) in enumerate(rec["cells"]))
    replaced = added = 0
    for c in part["cells"]
        c["purexc_commit"] = get(c, "purexc_commit", part["purexc_commit"])
        c["clock"] = get(c, "clock", get(part, "clock", nothing))
        i = get(index, cell_key(c), nothing)
        if isnothing(i)
            push!(rec["cells"], c)
            added += 1
        else
            rec["cells"][i] = c
            replaced += 1
        end
    end
    for (k, v) in part["populations"]
        rec["populations"][k] = v
    end
    println(basename(partpath), " (", part["purexc_commit"], "): replaced ", replaced, " and added ", added, " cells")
    return rec
end

# The verdicts of a cell from the medians it records.
function judge!(c)
    for (arm, r) in c["references"]
        r["status"] == "available" || continue
        pass = r["median"] >= r["target"]
        pass == r["pass"] || println("verdict changed: ", cell_key(c), " against ", arm, ": median ", r["median"], ", minimum ", r["min"], ", pass ", r["pass"], " -> ", pass)
        r["pass"] = pass
        haskey(r, "goal") && (r["meets_goal"] = r["median"] >= r["goal"])
    end
    c["pass"] = all(r -> r["pass"] !== false, values(c["references"]))
    return c
end

function merge_speed(recpath, partpaths)
    rec = JSON.parsefile(recpath)
    for c in rec["cells"]
        c["purexc_commit"] = get(c, "purexc_commit", rec["purexc_commit"])
        c["clock"] = get(c, "clock", get(rec, "clock", nothing))
    end
    for p in partpaths
        merge_speed!(rec, JSON.parsefile(p), p)
    end
    foreach(judge!, rec["cells"])
    open(io -> (JSON.json(io, rec; pretty = true); println(io)), recpath, "w")
    below = count(c -> any(r -> r["pass"] === false, values(c["references"])), rec["cells"])
    println(basename(recpath), ": ", length(rec["cells"]), " cells, ", below, " below a target")
    return recpath
end

if abspath(PROGRAM_FILE) == @__FILE__
    isempty(ARGS) && error("usage: merge_speed.jl <record.json> [<part.json>...]")
    merge_speed(ARGS[1], ARGS[2:end])
end
