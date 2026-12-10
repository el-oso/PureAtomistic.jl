# Joins two speed records of one run into one: `earlier` holds rounds 1..m of a run stopped early,
# `later` the rounds after them (PUREXC_SPEED_FIRST_ROUND = m + 1). Both must measure the same
# PureXC source on the same points, hardware and references. The joined record holds the rounds of
# both, in order, with each cell's per-round values concatenated and its median, minimum, maximum
# and pass recomputed over all of them.
#
#     julia --project=PureXC/bench PureXC/bench/merge_rounds.jl earlier.json later.json out.json
using JSON, Statistics

const SAME = ("points", "seed", "population", "hardware", "libxc_jll_version", "rustxc_commit", "rounds_requested")

function merge_records(a, b)
    kept_a = length(a["rounds"])
    get(b, "first_round", 1) == kept_a + 1 ||
        error("the later record starts at round ", get(b, "first_round", 1), ", not ", kept_a + 1)
    for k in SAME
        k == "rounds_requested" && continue
        a[k] == b[k] || error(k, " differs: ", a[k], " and ", b[k])
    end
    b["complete"] === true || error("the later record is not complete")
    total = kept_a + length(b["rounds"])
    total == a["rounds_requested"] || error("the two records hold ", total, " rounds, not ", a["rounds_requested"])
    cb = Dict((c["functional"], c["spin"], c["order"], c["precision"]) => c for c in b["cells"])
    length(cb) == length(a["cells"]) || error("the records hold different cells")
    cells = map(a["cells"]) do c
        d = cb[(c["functional"], c["spin"], c["order"], c["precision"])]
        m = copy(c)
        m["purexc_s"] = vcat(c["purexc_s"], d["purexc_s"])
        m["purexc_samples"] = vcat(get(c, "purexc_samples", fill(3, kept_a)), d["purexc_samples"])
        refs = Dict{String, Any}()
        for (arm, r) in c["references"]
            s = d["references"][arm]
            r["status"] == s["status"] || error(arm, " is ", r["status"], " in one record and ", s["status"], " in the other")
            q = copy(r)
            q["forms"] = vcat(r["forms"], s["forms"])
            q["later_rounds"] = Dict(k => s[k] for k in ("reused", "source") if haskey(s, k))
            if r["status"] == "available"
                q["speedups"] = vcat(r["speedups"], s["speedups"])
                q["seconds"] = vcat(r["seconds"], s["seconds"])
                q["median"], q["min"], q["max"] = median(q["speedups"]), minimum(q["speedups"]), maximum(q["speedups"])
                q["pass"] = q["min"] >= q["target"]
                haskey(q, "goal") && (q["meets_goal"] = q["min"] >= q["goal"])
            end
            refs[arm] = q
        end
        m["references"] = refs
        m["pass"] = all(r["pass"] !== false for r in values(refs))
        m
    end
    out = copy(b)
    out["cells"] = cells
    out["rounds"] = vcat(a["rounds"], b["rounds"])
    out["discarded_rounds"] = vcat(get(a, "discarded_rounds", []), get(b, "discarded_rounds", []))
    out["first_round"] = 1
    out["rounds_kept"] = total
    out["joined_from"] = [
        Dict("rounds" => "1-$kept_a", "purexc_commit" => a["purexc_commit"], "clock" => get(a, "clock", nothing), "valid" => get(a, "valid", nothing)),
        Dict("rounds" => "$(kept_a + 1)-$total", "purexc_commit" => b["purexc_commit"], "clock" => get(b, "clock", nothing), "valid" => get(b, "valid", nothing)),
    ]
    out["valid"] = get(b, "valid", false) === true
    return out
end

if abspath(PROGRAM_FILE) == @__FILE__
    length(ARGS) == 3 || error("usage: merge_rounds.jl earlier.json later.json out.json")
    m = merge_records(JSON.parsefile(ARGS[1]), JSON.parsefile(ARGS[2]))
    open(io -> (JSON.json(io, m; pretty = true); println(io)), ARGS[3], "w")
    println("joined ", m["rounds_kept"], " rounds of ", length(m["cells"]), " cells; ", count(c -> c["pass"], m["cells"]), " pass")
end
