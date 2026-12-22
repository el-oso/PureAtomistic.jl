# Capture the oracle's nuclear gradients for the parity tests:
#
#     QUANTUM_ENGINE_ORACLE_HARNESS=<qe_oracle_harness binary> QUANTUM_ENGINE_BASIS_DIR=<basis_sets dir> \
#     QUANTUM_ENGINE_ORACLE_COMMIT=<full hash> \
#     julia --project=QuantumEngine/test QuantumEngine/test/oracle/capture_gradients.jl <case>...
#
# The CLI prints no gradient vector, so the gradients come from the `g_total` kernel of the timing
# harness (`bench/oracle_harness`, built on the commit named): one `compute_gradient_result` on the
# oracle's own SCF of the case, converged untimed. Each <case> names a [gradient] table of
# references.toml, whose settings are written by hand: `geometry` (one `symbol x y z` line per atom,
# Å), `source`, `basis`, `method` (`hf`, or a functional of the harness's `--method`), `charge`,
# `multiplicity`, `grid_level` (with a functional), `ri` (`rij` or `rijk`) and `aux` (with `ri`), `solvation` (`pcm`: the oracle's default C-PCM),
# `scf_convergence`, `threads` and `runs`, and `defect` when the oracle's gradient of the case is
# known to be wrong (what is wrong, with file and line). The script runs the harness `runs` times on
# the case (`--reps 1`: one call, no timing loop) and stores from the first run the SCF `energy`, the
# `gradient` and its components (`nuclear`, `one_electron`, `two_electron`, `pulay`, `xc`, and `solvation` with a solvation model), each
# atom by atom as `[x₁, y₁, z₁, x₂, …]` in Ha/bohr, and `component_residual` (the largest
# |Σ components − gradient|); with `runs = 2` also `spread`, the largest difference of a gradient
# entry between the two runs. The harness's commit must be the stored `meta.oracle_commit`.
#
# A case named `md.<case>` names an [md] table, whose settings are written by hand: `xyz` (a geometry of
# `bench/oracle_cases`), `basis`, `thermostat`, `steps`, `temperature` (K), `tau` and `dt` (fs), `scf_convergence` and
# `source`. Its frames are read from the 1-thread release `md_total` entry with these settings in
# `bench/results/oracle_cache` (`oracle_gate.jl drive --groups dynamics --oracle-only`), and the oracle is not run: of the
# environment variables only QUANTUM_ENGINE_ORACLE_COMMIT is then needed.
#
# A case named `oniom.<case>` names an [oniom] table, whose settings are written by hand: `xyz` (a geometry of
# `bench/oracle_cases`), `basis`, `high` and `low` (the layer methods), `model` (the 0-based model atoms, `i,j,...`),
# `grid_level`, `scf_convergence` and `source`. Its `energy` and `gradient` (Ha/bohr, atom by atom as `[x₁, y₁, z₁, x₂, …]`)
# are read from the 1-thread release `oniom_total` entry with these settings in `bench/results/oracle_cache`
# (`oracle_gate.jl drive --groups embedding --oracle-only`), and the oracle is not run.

using TOML

# Load the @testmodule of harness.jl as a plain module.
const OracleHarness = let
    ex = Meta.parseall(read(joinpath(@__DIR__, "harness.jl"), String))
    i = findfirst(a -> Meta.isexpr(a, :macrocall) && a.args[1] == Symbol("@testmodule"), ex.args)
    isnothing(i) && error("capture_gradients: harness.jl holds no @testmodule")
    m = ex.args[i]
    Core.eval(Main, Expr(:module, true, m.args[3], m.args[4]))
end

using QuantumEngine: QuantumEngine
using QuantumEngine.IO: parse_json_value, JSONValue, JSONArray, JSONObject, JSONFloat, JSONInt, JSONBigInt, JSONString

const COMPONENTS = ("nuclear", "one_electron", "two_electron", "pulay", "xc")

function needenv(name)
    v = get(ENV, name, "")
    isempty(v) && error("capture_gradients: $name is not set")
    return v
end

# The JSON object `v`'s member `key`.
function member(v::JSONValue, key::AbstractString)
    v.kind == JSONObject || error("capture_gradients: not a JSON object")
    i = findfirst(==(key), v.keys)
    isnothing(i) && error("capture_gradients: no `$key` in the harness line")
    return v.items[i]
end

number(v::JSONValue) = v.kind in (JSONFloat, JSONBigInt) ? v.num : v.kind == JSONInt ? Float64(v.int) :
    error("capture_gradients: not a JSON number")

# A gradient `[[x, y, z], …]` as `[x₁, y₁, z₁, x₂, …]`.
function flat_gradient(v::JSONValue)
    v.kind == JSONArray || error("capture_gradients: the gradient is not a JSON array")
    out = Float64[]
    for row in v.items
        (row.kind == JSONArray && length(row.items) == 3) || error("capture_gradients: a gradient row is not [x, y, z]")
        append!(out, number.(row.items))
    end
    return out
end

# The harness arguments of the [gradient] table `t`, with the geometry written to `xyz`.
function harness_args(t, xyz)
    lines = filter(!isempty, strip.(split(t["geometry"], '\n')))
    write(xyz, string(length(lines), "\n", basename(xyz), "\n", join(lines, '\n'), "\n"))
    z = sum(l -> QuantumEngine.element(first(split(l))).Z, lines)
    nelec = z - t["charge"]
    a = [
        "--xyz", xyz, "--basis", t["basis"], "--kernels", "g_total", "--threads", string(t["threads"]),
        "--nocc", string(max(1, nelec ÷ 2)), "--reps", "1", "--build", "release",
        "--scf-convergence", string(t["scf_convergence"]), "--multiplicity", string(t["multiplicity"]),
        "--charge", string(t["charge"]),
    ]
    if t["method"] != "hf"
        append!(a, ["--method", t["method"], "--grid-level", string(t["grid_level"])])
    end
    haskey(t, "ri") && append!(a, ["--ri", t["ri"], "--aux", t["aux"]])
    haskey(t, "solvation") && append!(a, ["--solvation", t["solvation"]])
    return a
end

# One harness run of the table `t`: its `g_total` line, parsed.
function run_harness(binary, t, case)
    dir = mktempdir()
    cmd = Cmd(`$binary $(harness_args(t, joinpath(dir, case * ".xyz")))`; dir)
    out = read(cmd, String)
    lines = [parse_json_value(l) for l in split(out, '\n') if startswith(l, '{')]
    i = findfirst(l -> l.kind == JSONObject && "kernel" in l.keys, lines)
    isnothing(i) && error("capture_gradients: the harness printed no kernel line for $case")
    return lines[i]
end

function capture!(refs, binary, case)
    t = refs["gradient"][case]
    runs = [run_harness(binary, t, case) for _ in 1:t["runs"]]
    first_run = first(runs)
    t["energy"] = number(member(first_run, "energy"))
    t["gradient"] = flat_gradient(member(first_run, "gradient"))
    parts = member(first_run, "components")
    for name in (COMPONENTS..., (haskey(t, "solvation") ? ("solvation_gradient",) : ())...)
        t[name] = flat_gradient(member(parts, name == "solvation_gradient" ? "solvation" : name))
    end
    t["component_residual"] = number(member(first_run, "component_residual"))
    if length(runs) > 1
        t["spread"] = maximum(maximum(abs.(flat_gradient(member(r, "gradient")) .- t["gradient"])) for r in runs[2:end])
    end
    println("captured ", case)
    return nothing
end

const ORACLE_CACHE = joinpath(pkgdir(QuantumEngine), "bench", "results", "oracle_cache")
const MD_FRAMES = ("energies", "temperatures", "positions", "velocities", "masses")

# Whether the cache entry `e` is the 1-thread release `md_total` run of the [md] table `t` at `commit`.
function md_entry(e::JSONValue, t, commit)
    key = member(e, "key")
    text(k) = (v = member(key, k); v.kind == JSONString ? v.str : "")
    text(k, x) = text(k) == x
    (text("kernel", "md_total") && text("build", "release") && text("oracle_commit", commit) && text("case", t["xyz"])) || return false
    text("md_thermostat", t["thermostat"]) && text("basis", t["basis"]) || return false
    settings = ("threads" => 1, "md_steps" => t["steps"], "md_temperature" => t["temperature"], "md_tau" => t["tau"], "md_dt" => t["dt"], "scf_convergence" => t["scf_convergence"])
    return all(number(member(key, k)) == x for (k, x) in settings)
end

function capture_md!(refs, case, commit; cache = ORACLE_CACHE)
    t = refs["md"][case]
    found = JSONValue[]
    for f in readdir(cache; join = true)
        text = read(f, String)
        occursin("\"md_total\"", text) || continue
        e = parse_json_value(text)
        md_entry(e, t, commit) && push!(found, e)
    end
    length(found) == 1 || error("capture_gradients: $(length(found)) cache entries of md_total match md.$case, expected 1")
    line = only(l for l in member(only(found), "lines").items if "kernel" in l.keys)
    n = t["steps"]
    for name in MD_FRAMES
        t[name] = number.(member(line, name).items)
    end
    natoms = length(t["masses"])
    (length(t["energies"]) == length(t["temperatures"]) == n && length(t["positions"]) == length(t["velocities"]) == 3natoms * n) ||
        error("capture_gradients: md.$case does not hold $n frames of $natoms atoms")
    println("captured md.", case)
    return nothing
end

# Whether the cache entry `e` is the 1-thread release `oniom_total` run of the [oniom] table `t` at `commit`.
function oniom_entry(e::JSONValue, t, commit)
    key = member(e, "key")
    text(k) = (v = member(key, k); v.kind == JSONString ? v.str : "")
    text(k, x) = text(k) == x
    (text("kernel", "oniom_total") && text("build", "release") && text("oracle_commit", commit) && text("case", t["xyz"])) || return false
    text("oniom_high", t["high"]) && text("oniom_low", t["low"]) && text("oniom_model", t["model"]) && text("basis", t["basis"]) || return false
    settings = ("threads" => 1, "grid_level" => t["grid_level"], "scf_convergence" => t["scf_convergence"])
    return all(number(member(key, k)) == x for (k, x) in settings)
end

function capture_oniom!(refs, case, commit; cache = ORACLE_CACHE)
    t = refs["oniom"][case]
    found = JSONValue[]
    for f in readdir(cache; join = true)
        text = read(f, String)
        occursin("\"oniom_total\"", text) || continue
        e = parse_json_value(text)
        oniom_entry(e, t, commit) && push!(found, e)
    end
    length(found) == 1 || error("capture_gradients: $(length(found)) cache entries of oniom_total match oniom.$case, expected 1")
    line = only(l for l in member(only(found), "lines").items if "kernel" in l.keys)
    t["energy"] = number(member(line, "check"))
    t["gradient"] = flat_gradient(member(line, "gradient"))
    println("captured oniom.", case)
    return nothing
end

function main(args)
    isempty(args) && error("capture_gradients: name at least one case")
    md = [chopprefix(a, "md.") for a in args if startswith(a, "md.")]
    oniom = [chopprefix(a, "oniom.") for a in args if startswith(a, "oniom.")]
    cases = [a for a in args if !startswith(a, "md.") && !startswith(a, "oniom.")]
    binary = isempty(cases) ? "" : needenv("QUANTUM_ENGINE_ORACLE_HARNESS")
    isempty(cases) || needenv("QUANTUM_ENGINE_BASIS_DIR")
    commit = needenv("QUANTUM_ENGINE_ORACLE_COMMIT")
    refs = OracleHarness.references()
    stored = get(refs["meta"], "oracle_commit", "")
    commit == stored || error("capture_gradients: references.toml holds commit $stored, the harness is named as $commit")
    known = keys(get(refs, "gradient", Dict{String, Any}()))
    unknown = [setdiff(cases, known); "md." .* setdiff(md, keys(get(refs, "md", Dict{String, Any}()))); "oniom." .* setdiff(oniom, keys(get(refs, "oniom", Dict{String, Any}())))]
    isempty(unknown) || error("capture_gradients: no [gradient], [md] or [oniom] case $(join(unknown, ", ")) in references.toml")
    for case in unique(cases)
        capture!(refs, binary, case)
    end
    for case in unique(md)
        capture_md!(refs, case, commit)
    end
    for case in unique(oniom)
        capture_oniom!(refs, case, commit)
    end
    open(io -> OracleHarness.write_references(io, refs), OracleHarness.REFERENCES, "w")
    return nothing
end

abspath(PROGRAM_FILE) == (@__FILE__) && main(ARGS)
