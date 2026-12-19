# Markdown tables of the XC times in the JSON lines of grid_xc_time.jl: per thread count, one table of the
# non-meta functionals and one of tpss; each cell is the median time in ms and, in brackets, the speed-up
# over level 1 (time of level 1 divided by the time of the grid, above 1 is faster).
#
#   julia --project=QuantumEngine/bench QuantumEngine/bench/grid_xc_table.jl IN.jsonl...

include(joinpath(@__DIR__, "common.jl"))
using Printf

const GRIDS = ("mk_level1", "nwchem_default", "sg2_like", "sg3_like")
const MOLS = ("water", "o2", "benzene")
const METHODS = ("lda", "pbe", "blyp", "b3lyp", "pbe0", "b2plyp", "dsd_pbep86", "tpss")

function main(ins)
    cells = Dict{Tuple{Int, String, String, String}, Dict{String, Any}}()
    for f in ins, l in eachline(f)
        d = to_julia(parse_json_value(l))
        cells[(Int(d["threads"]), d["mol"], d["method"], d["grid"])] = d
    end
    for t in sort(unique(k[1] for k in keys(cells))), meta in (false, true)
        println("\n### ", meta ? "tpss" : "Non-meta functionals", ", $t thread", t == 1 ? "" : "s", " (ms, speed-up over level 1)\n")
        println("| molecule | method | ", join(GRIDS, " | "), " |\n|---|---|", "---|"^length(GRIDS))
        for mol in MOLS, method in METHODS
            ((method == "tpss") == meta && haskey(cells, (t, mol, method, "mk_level1"))) || continue
            t1 = cells[(t, mol, method, "mk_level1")]["median_s"]
            cell(g) = (c = cells[(t, mol, method, g)]; @sprintf("%.3f (%.2f)", 1.0e3 * c["median_s"], t1 / c["median_s"]))
            println("| ", mol, " | ", method, " | ", join(cell.(GRIDS), " | "), " |")
        end
    end
    println("\nPoints per grid:\n")
    t = minimum(k[1] for k in keys(cells))
    for mol in MOLS
        println("- ", mol, ": ", join((@sprintf("%s %d", g, cells[(t, mol, "pbe", g)]["points"]) for g in GRIDS), ", "))
    end
    return nothing
end

main(ARGS)
