using JSON, Printf
# Usage: julia --project=PureXC/bench PureXC/bench/figures/speed_table.jl <speed json> <title> > table.md
# One table per reference: rows are functionals, columns spin × precision × derivative order;
# each cell is the median speed-up over the kept rounds (reference time / PureXC time).
d = JSON.parsefile(ARGS[1])
title = ARGS[2]
fns = unique(c["functional"] for c in d["cells"])
cols = [(s, p, k) for s in ("restricted", "polarized") for p in ("Float64", "Float32") for k in 0:2]
cell(f, s, p, k) = only(c for c in d["cells"] if c["functional"] == f && c["spin"] == s && c["precision"] == p && c["order"] == k)
refval(c, ref) = haskey(c, "references") ? (haskey(c["references"], ref) ? c["references"][ref]["median"] : nothing) : (ref == "libxc" ? c["median"] : nothing)
fmt_or_dash(v) = isnothing(v) ? "–" : fmt(v)
fmt(v) = v < 10 ? @sprintf("%.2f", v) : @sprintf("%.1f", v)
refs = [r for r in ("libxc", "rustxc") if !isnothing(refval(cell(fns[1], cols[1]...), r))]
name = Dict("libxc" => haskey(d, "libxc_version") ? "Libxc $(d["libxc_version"]) ($(d["libxc_build"]))" : "Libxc $(replace(d["libxc_jll_version"], r"\+.*" => ""))", "rustxc" => "rustxc")
println("### ", title, "\n")
short(x) = x isa AbstractString ? first(x, 7) : "unknown"
rc = isnothing(get(d, "rustxc_commit", nothing)) ? "" : ", rustxc `$(short(d["rustxc_commit"]))`"
println("$(d["hardware"]), $(get(d, "os", "macOS")), one thread, $(d["points"]) points per cell, $(length(d["rounds"])) rounds with the order of the codes rotated; PureXC `$(short(get(d, "purexc_commit", nothing)))`, Julia $(d["julia_version"])$(rc). Each entry is the median speed-up over the rounds: the reference's time divided by PureXC's, so above 1 means PureXC is faster. Float32 entries compare PureXC in Float32 with the reference's Float64 time on the same points.\n")
for r in refs
    vals = [refval(cell(f, c...), r) for f in fns for c in cols]
    lo = argmin(i -> vals[i], eachindex(vals))
    f_lo, c_lo = fns[(lo - 1) ÷ length(cols) + 1], cols[(lo - 1) % length(cols) + 1]
    println("Against $(name[r]): lowest $(fmt(vals[lo])) ($(f_lo), $(c_lo[1]), $(c_lo[2]), order $(c_lo[3])).\n")
    println("| functional | ", join(["$(s == "restricted" ? "res" : "pol") $(p == "Float64" ? "F64" : "F32") k=$k" for (s, p, k) in cols], " | "), " |")
    println("|---|", repeat("---|", length(cols)))
    for f in fns
        println("| `", f, "` | ", join([fmt_or_dash(refval(cell(f, c...), r)) for c in cols], " | "), " |")
    end
    println()
end
