using JSON, Printf
# Usage (repository root):
#   julia --project=PureXC/bench PureXC/bench/figures/speed_plot.jl <x86 json> <apple json> > plot.html
# Inline SVG, one panel per reference, then a panel of PureXC's Float64 time per point: for each functional, one column per machine with a dot per
# cell (spin × precision × order), a bar from the lowest to the highest cell and a tick at the
# median. Log y axis; the dashed line is 1× (same speed). Hover a dot for its cell.
machines = [(JSON.parsefile(ARGS[1]), "x86", "m1", "circle"), (JSON.parsefile(ARGS[2]), "Apple silicon", "m2", "diamond")]
fns = unique(c["functional"] for c in machines[1][1]["cells"])
refs = [("libxc", "Libxc 7.0.0"), ("rustxc", "rustxc")]
W, H = 980, 390
L, R, T, B = 56, 16, 36, 100
ymin, ymax = 0.8, 256.0
ylog(v) = T + (H - T - B) * (log2(ymax) - log2(v)) / (log2(ymax) - log2(ymin))
gw = (W - L - R) / length(fns)
esc(s) = replace(s, "&" => "&amp;", "<" => "&lt;", ">" => "&gt;")
# A cell's median speed-up against ref: the v2 schema keeps one table per reference, the v1 schema
# only Libxc's.
refval(c, ref) = haskey(c, "references") ? (haskey(c["references"], ref) ? c["references"][ref]["median"] : nothing) : (ref == "libxc" ? c["median"] : nothing)
osname(d) = get(d, "os", Sys.iswindows() ? "Windows" : "macOS")
short(h) = replace(h, r" w/ .*" => "")
# A merged record (merge_speed.jl) has a commit per cell; its top-level commit is that of one run.
commits(d) = any(c -> haskey(c, "purexc_commit"), d["cells"]) ? "commit per cell" : first(d["purexc_commit"], 7)
fmt(v) = v < 10 ? @sprintf("%.2f", v) : @sprintf("%.1f", v)
io = stdout
println(
    io, """<div class="xcplot">
    <style>
    .xcplot{--surface:#fcfcfb;--ink:#0b0b0b;--ink2:#52514e;--muted:#898781;--grid:#e1e0d9;--axis:#c3c2b7;--m1:#2a78d6;--m2:#eb6834}
    .dark .xcplot{--surface:#1a1a19;--ink:#f0efec;--ink2:#c3c2b7;--muted:#898781;--grid:#2c2c2a;--axis:#383835;--m1:#3987e5;--m2:#d95926}
    .xcplot svg{width:100%;height:auto;background:var(--surface);border-radius:6px;margin:8px 0 20px}
    .xcplot text{font:12px system-ui,sans-serif;fill:var(--ink2)}
    .xcplot .t{font-size:14px;font-weight:600;fill:var(--ink)}
    .xcplot .fn{font:11px ui-monospace,monospace;fill:var(--ink2)}
    .xcplot .m1{fill:var(--m1);stroke:var(--surface);stroke-width:1.5}
    .xcplot .m2{fill:var(--m2);stroke:var(--surface);stroke-width:1.5}
    .xcplot .b1{stroke:var(--m1);stroke-width:2}
    .xcplot .b2{stroke:var(--m2);stroke-width:2}
    .xcplot .med{stroke:var(--ink);stroke-width:2}
    .xcplot .g{stroke:var(--grid);stroke-width:1}
    .xcplot .one{stroke:var(--ink2);stroke-width:1.5;stroke-dasharray:5 4}
    .xcplot circle:hover,.xcplot path.m1:hover,.xcplot path.m2:hover{stroke:var(--ink);stroke-width:2}
    </style>"""
)
for (ref, rname) in refs
    println(io, """<svg viewBox="0 0 $W $H" role="img" aria-label="PureXC speed-up against $rname on x86 and Apple silicon, per functional">""")
    println(io, """<text class="t" x="$L" y="20">Speed-up against $rname (higher is faster; log scale)$(any(m -> !any(c -> !isnothing(refval(c, ref)), m[1]["cells"]), machines) ? " — " * join([m[2] for m in machines if !any(c -> !isnothing(refval(c, ref)), m[1]["cells"])], ", ") * " not measured against " * rname : "")</text>""")
    for v in (1, 2, 4, 8, 16, 32, 64, 128, 256)
        y = ylog(v)
        println(io, """<line class="$(v == 1 ? "one" : "g")" x1="$L" x2="$(W - R)" y1="$y" y2="$y"/><text x="$(L - 8)" y="$(y + 4)" text-anchor="end">$(v)×</text>""")
    end
    println(io, """<text x="$(L + 6)" y="$(ylog(1) - 6)">1× = same speed</text>""")
    for (i, f) in enumerate(fns)
        x0 = L + (i - 1) * gw
        println(io, """<text class="fn" x="$(x0 + gw / 2 + 4)" y="$(H - B + 14)" text-anchor="end" transform="rotate(-40 $(x0 + gw / 2 + 4) $(H - B + 14))">$(esc(f))</text>""")
        for (j, (d, mname, cls, shape)) in enumerate(machines)
            cs = [c for c in d["cells"] if c["functional"] == f]
            vs = [v for v in (refval(c, ref) for c in cs) if !isnothing(v)]
            x = x0 + gw * (j == 1 ? 0.36 : 0.64)
            if isempty(vs)
                any(c -> !isnothing(refval(c, ref)), d["cells"]) || continue
                yl = ylog(1.15)
                println(io, """<text x="$(x + 4)" y="$yl" text-anchor="start" transform="rotate(-90 $(x + 4) $yl)">not measured</text>""")
                continue
            end
            lo, hi = minimum(vs), maximum(vs)
            med = sort(vs)[(length(vs) + 1) ÷ 2]
            println(io, """<line class="b$j" x1="$x" x2="$x" y1="$(ylog(hi))" y2="$(ylog(lo))"/>""")
            for (c, v) in zip([c for c in cs if !isnothing(refval(c, ref))], vs)
                y = ylog(v)
                tip = "$(mname): $(f), $(c["spin"]), $(c["precision"]), order $(c["order"]): $(fmt(v))×"
                if shape == "circle"
                    println(io, """<circle class="$cls" cx="$x" cy="$y" r="4.5"><title>$(esc(tip))</title></circle>""")
                else
                    println(io, """<path class="$cls" d="M$x $(y - 5.5)L$(x + 5.5) $y L$x $(y + 5.5)L$(x - 5.5) $y Z"><title>$(esc(tip))</title></path>""")
                end
            end
            println(io, """<line class="med" x1="$(x - 8)" x2="$(x + 8)" y1="$(ylog(med))" y2="$(ylog(med))"><title>$(esc("$mname: $f, median of the 12 cells $(fmt(med))×"))</title></line>""")
        end
    end
    # Legend: shape and color both name the machine.
    ly = H - 22
    println(io, """<circle class="m1" cx="$(L + 6)" cy="$(ly - 4)" r="4.5"/><text x="$(L + 16)" y="$ly">x86: $(esc(short(machines[1][1]["hardware"]))), $(osname(machines[1][1])), PureXC $(commits(machines[1][1]))</text>""")
    lx = L + 330
    println(io, """<path class="m2" d="M$lx $(ly - 9.5)L$(lx + 5.5) $(ly - 4) L$lx $(ly + 1.5)L$(lx - 5.5) $(ly - 4) Z"/><text x="$(lx + 10)" y="$ly">Apple silicon: $(esc(short(machines[2][1]["hardware"]))), $(osname(machines[2][1])), PureXC $(commits(machines[2][1]))</text>""")
    println(io, """<line class="med" x1="$(L + 706)" x2="$(L + 722)" y1="$(ly - 4)" y2="$(ly - 4)"/><text x="$(L + 728)" y="$ly">median of the 12 cells</text>""")
    println(io, "</svg>")
end
# Third panel: PureXC's own time per point in Float64 on each machine (lower is faster). A speed-up
# is against the reference on the same machine, so it does not compare the machines; this does.
tmin, tmax = 1.0, 256.0
ytime(v) = T + (H - T - B) * (log2(tmax) - log2(v)) / (log2(tmax) - log2(tmin))
println(io, """<svg viewBox="0 0 $W $H" role="img" aria-label="PureXC time per point on x86 and Apple silicon, per functional">""")
println(io, """<text class="t" x="$L" y="20">PureXC time per point, Float64 (ns; lower is faster; log scale)</text>""")
for v in (1, 2, 4, 8, 16, 32, 64, 128, 256)
    y = ytime(v)
    println(io, """<line class="g" x1="$L" x2="$(W - R)" y1="$y" y2="$y"/><text x="$(L - 8)" y="$(y + 4)" text-anchor="end">$(v)</text>""")
end
for (i, f) in enumerate(fns)
    x0 = L + (i - 1) * gw
    println(io, """<text class="fn" x="$(x0 + gw / 2 + 4)" y="$(H - B + 14)" text-anchor="end" transform="rotate(-40 $(x0 + gw / 2 + 4) $(H - B + 14))">$(esc(f))</text>""")
    for (j, (d, mname, cls, shape)) in enumerate(machines)
        cs = [c for c in d["cells"] if c["functional"] == f && c["precision"] == "Float64"]
        x = x0 + gw * (j == 1 ? 0.36 : 0.64)
        if isempty(cs)
            yl = ytime(1.15)
            println(io, """<text x="$(x + 4)" y="$yl" text-anchor="start" transform="rotate(-90 $(x + 4) $yl)">not measured</text>""")
            continue
        end
        vs = [sort(Float64.(c["purexc_s"]))[(length(c["purexc_s"]) + 1) ÷ 2] * 1.0e9 / d["points"] for c in cs]
        lo, hi = minimum(vs), maximum(vs)
        println(io, """<line class="b$j" x1="$x" x2="$x" y1="$(ytime(hi))" y2="$(ytime(lo))"/>""")
        for (c, v) in zip(cs, vs)
            y = ytime(v)
            tip = "$(mname): $(f), $(c["spin"]), order $(c["order"]): $(fmt(v)) ns per point"
            if shape == "circle"
                println(io, """<circle class="$cls" cx="$x" cy="$y" r="4.5"><title>$(esc(tip))</title></circle>""")
            else
                println(io, """<path class="$cls" d="M$x $(y - 5.5)L$(x + 5.5) $y L$x $(y + 5.5)L$(x - 5.5) $y Z"><title>$(esc(tip))</title></path>""")
            end
        end
    end
end
ly = H - 22
println(io, """<circle class="m1" cx="$(L + 6)" cy="$(ly - 4)" r="4.5"/><text x="$(L + 16)" y="$ly">x86: $(esc(short(machines[1][1]["hardware"]))), $(osname(machines[1][1])), PureXC $(commits(machines[1][1]))</text>""")
lx = L + 330
println(io, """<path class="m2" d="M$lx $(ly - 9.5)L$(lx + 5.5) $(ly - 4) L$lx $(ly + 1.5)L$(lx - 5.5) $(ly - 4) Z"/><text x="$(lx + 10)" y="$ly">Apple silicon: $(esc(short(machines[2][1]["hardware"]))), $(osname(machines[2][1])), PureXC $(commits(machines[2][1]))</text>""")
println(io, """<text x="$(L + 706)" y="$ly">6 Float64 cells each</text>""")
println(io, "</svg>")
println(io, "</div>")
