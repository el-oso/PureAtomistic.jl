# Energy errors of the pruned atomic grids from the JSON lines of pruned_grid_energy.jl, against
#   (a) QuantumEngine's own unpruned limit grid, AtomicGridSpec(150, 770), and
#   (b) NWChem 7.3.1 (test/reference/dft/energies.toml): its converged limit and its energy at the same grid
#       settings: the matched level-1 grid for `level1` and the matched grid with NWChem's pruning
#       (`[matched_pruned]`, pruned.sh) for `nwchem_default`.
# Writes one JSON line per cell to OUT.jsonl and the markdown tables to stdout.
#
#   julia --project=QuantumEngine/bench QuantumEngine/bench/pruned_grid_table.jl OUT.jsonl IN.jsonl... [--grids G1,G2,...]
#
# `--grids` names the grid columns (default: the grids of pruned_grid_energy.jl); the limit cells must be among the inputs.

include(joinpath(@__DIR__, "common.jl"))
using TOML, Printf

const NWCHEM = TOML.parsefile(joinpath(pkgdir(QuantumEngine), "test", "reference", "dft", "energies.toml"))
const GRIDS = Tuple(split(getopt(ARGS, "grids", "level1,mk_75_434,nwchem_default,sg2_like,sg3_like"), ','))
const META = ("tpss",)

nw_key(mol, method) = mol == "water" ? method : "$(mol)_$method"
nw_energy(table, mol, method) = haskey(NWCHEM[table], nw_key(mol, method)) ? NWCHEM[table][nw_key(mol, method)]["energy"] : nothing

function nw_same(mol, method, grid)
    grid == "level1" && return nw_energy("matched", mol, method)
    grid == "nwchem_default" && return nw_energy("matched_pruned", mol, method)
    return nothing
end

fmt(x) = isnothing(x) ? "n/a" : @sprintf("%+.2f", 1.0e6 * x)
sub(a, b) = (isnothing(a) || isnothing(b)) ? nothing : a - b
json_or_null(x) = isnothing(x) ? "null" : @sprintf("%.4e", x)

function main(out, ins)
    cells = Dict{Tuple{String, String, String}, Dict{String, Any}}()
    diag = Tuple{String, Dict{String, Any}}[]
    for f in ins, l in eachline(f)
        d = to_julia(parse_json_value(l))
        # Files of `pruned_grid_energy.jl diag` are named diag_<molecule>.jsonl.
        startswith(basename(f), "diag_") ? push!(diag, (chopsuffix(chopprefix(basename(f), "diag_"), ".jsonl"), d)) : (cells[(d["mol"], d["method"], d["grid"])] = d)
    end
    mols = sort(unique(k[1] for k in keys(cells)); by = m -> findfirst(==(m), ("water", "o2", "benzene")))
    methods = ["lda", "pbe", "blyp", "b3lyp", "pbe0", "b2plyp", "dsd_pbep86", "tpss"]
    worst = Dict{Tuple{String, Bool, Symbol}, Float64}()      # (grid, meta, reference) -> max |error|
    missing_cells = String[]
    rows = Dict{Tuple{String, String}, Any}()
    open(out, "w") do io
        for mol in mols, method in methods
            lim = get(cells, (mol, method, "limit"), nothing)
            if isnothing(lim) || !haskey(lim, "energy")
                any(g -> haskey(cells, (mol, method, g)), GRIDS) && push!(missing_cells, "$mol $method: no QE limit energy")
                continue
            end
            El = lim["energy"]
            nwl = nw_energy("limit", mol, method)
            rec = Dict{String, Any}()
            for g in GRIDS
                c = get(cells, (mol, method, g), nothing)
                if isnothing(c) || !haskey(c, "energy")
                    push!(missing_cells, "$mol $method $g: " * (isnothing(c) ? "not run" : c["error"]))
                    continue
                end
                e = c["energy"]
                eq, en, es = e - El, sub(e, nwl), sub(e, nw_same(mol, method, g))
                rec[g] = (eq, en, es)
                for (ref, v) in ((:qe_limit, eq), (:nwchem_limit, en), (:nwchem_same, es))
                    isnothing(v) && continue
                    k = (g, method in META, ref)
                    worst[k] = max(get(worst, k, 0.0), abs(v))
                end
                @printf(
                    io, "{\"kind\":\"cell\",\"mol\":\"%s\",\"method\":\"%s\",\"grid\":\"%s\",\"points\":%d,\"energy\":%.12f,\"error_vs_qe_limit\":%.4e,\"error_vs_nwchem_limit\":%s,\"error_vs_nwchem_same_grid\":%s}\n",
                    mol, method, g, c["points"], e, eq, json_or_null(en), json_or_null(es)
                )
            end
            rec["limit_vs_nwchem"] = sub(El, nwl)
            rows[(mol, method)] = rec
        end
        for (mol, d) in diag
            @printf(io, "{\"kind\":\"diag\",\"mol\":\"%s\",\"grid\":\"%s\",\"points\":%d,\"pbe_energy\":%.12f,\"pbe_error_vs_limit\":%.4e,\"electron_error\":%.4e}\n", mol, d["grid"], d["points"], d["pbe_energy"], d["pbe_error_vs_limit"], d["electron_error"])
        end
    end
    println("\n### Radial rule against pruning (PBE error against the limit grid in 1e-6 Eh | electron-count error in 1e-6)\n")
    for (mol, d) in diag
        @printf("- %s, %s: %d points, %+.2f | %+.2f\n", mol, d["grid"], d["points"], 1.0e6 * d["pbe_error_vs_limit"], 1.0e6 * d["electron_error"])
    end
    for meta in (false, true)
        println("\n### ", meta ? "Meta-GGA (tpss)" : "Non-meta functionals", " (error in 1e-6 Eh; each grid: QE limit | NWChem limit | NWChem same grid)\n")
        println("| molecule | method | QE limit - NWChem limit | ", join(GRIDS, " | "), " |\n|---|---|---|", "---|"^length(GRIDS))
        for mol in mols, method in methods
            ((method in META) == meta && haskey(rows, (mol, method))) || continue
            r = rows[(mol, method)]
            cell(g) = haskey(r, g) ? join(fmt.(r[g]), " / ") : "missing"
            println("| ", mol, " | ", method, " | ", fmt(r["limit_vs_nwchem"]), " | ", join(cell.(GRIDS), " | "), " |")
        end
        println("\nWorst |error| (1e-6 Eh) per grid, QE limit / NWChem limit / NWChem same grid:\n")
        for g in GRIDS
            w(ref) = haskey(worst, (g, meta, ref)) ? @sprintf("%.2f", 1.0e6 * worst[(g, meta, ref)]) : "n/a"
            println("- ", g, ": ", w(:qe_limit), " / ", w(:nwchem_limit), " / ", w(:nwchem_same))
        end
    end
    if !isempty(missing_cells)
        println("\nMissing cells:")
        foreach(m -> println("- ", m), missing_cells)
        error("pruned_grid_table: $(length(missing_cells)) cells have no energy")
    end
    return nothing
end

let i = findfirst(==("--grids"), ARGS)
    main(ARGS[1], isnothing(i) ? ARGS[2:end] : ARGS[2:(i - 1)])
end
