# Merges the reference-arm times of a complete speed record into the reference-time cache of the
# record's hardware class.
#
#   julia --project=PureXC/bench PureXC/bench/update_reference_cache.jl <speed.json>...
#
# The cache is PureXC/bench/results/reference_times_<hw>.json, where <hw> is the record's
# "hardware" in lowercase with every run of other characters replaced by one underscore. It holds,
# per reference arm and per cell key (see `cell_key`), the kept per-round seconds, the forms timed
# the median calibration time around the cell, the record and PureXC commit the cell came from and the digest of its points
# (`points_digest`; absent in older records); and for the whole file the points, seed and
# population of the run, the Libxc identity (the loaded library's version string and its build
# label) and the rustxc commit. The script refuses a record
# that is not `complete`, that holds fewer kept rounds than `rounds_requested`, or whose
# `bench_exit_status` (present only in a record written by remote_speed.sh) is not 0, and a record
# whose points, seed, population, Libxc identity or rustxc commit differ from the cache's. Only the reference cells a record
# marks `cache_update` are written (a record without the mark, as in older records, updates every
# available or unavailable reference cell). A record of a run with PUREXC_SPEED_RETIME is merged
# the same way: its cells overwrite the cached ones and the cells it does not hold stay, unless the
# cache's pinned values differ from the record's, in which case the cache starts again from the
# record.
using JSON, Statistics

const CACHE_SCHEMA = "purexc-reference-times-v1"

cell_key(name, spin, k, prec) = "$name $spin k=$k $prec"

first_given(a, b) = isnothing(a) ? b : a

hardware_key(hw) = strip(replace(lowercase(hw), r"[^a-z0-9]+" => "_"), '_')

reference_cache_path(hw) = joinpath(@__DIR__, "results", "reference_times_$(hardware_key(hw)).json")

# A message naming both values when the run differs from the cache in a quantity the cached times
# depend on, else nothing. `rustxc` is nothing when the run has no rustxc arm.
# `libxc` is the (version, build) of the run. A cache without `libxc_version` holds the times of a
# Libxc_jll run, whose build is not recorded.
function cache_mismatch(cache, path; points, seed, population, libxc, rustxc)
    cached = haskey(cache, "libxc_version") ? (cache["libxc_version"], cache["libxc_build"]) : (cache["libxc_jll_version"], "no build recorded")
    fields = (
        "points" => (cache["points"], points), "seed" => (cache["seed"], seed),
        "population" => (cache["population"], population),
        "Libxc" => ("$(cached[1]) ($(cached[2]))", "$(libxc[1]) ($(libxc[2]))"),
    )
    for (what, (cached, now)) in fields
        cached == now || return string(basename(path), " holds times with ", what, " ", cached, ", this run has ", now)
    end
    c = cache["rustxc_commit"]
    (isnothing(c) || isnothing(rustxc) || c == rustxc) ||
        return string(basename(path), " holds times with rustxc commit ", c, ", this run has ", rustxc)
    return nothing
end

function check_cache_run(cache, path; kw...)
    m = cache_mismatch(cache, path; kw...)
    isnothing(m) || error(m)
    return nothing
end

# Dictionaries with sorted keys, so that a rewritten cache differs from the old one only where
# cells changed.
ordered(x::AbstractDict) = JSON.Object{String, Any}(String(k) => ordered(x[k]) for k in sort!(collect(keys(x))))
ordered(x) = x

function update_reference_cache(recpath)
    rec = JSON.parsefile(recpath)
    get(rec, "complete", false) === true && length(rec["rounds"]) == rec["rounds_requested"] && get(rec, "bench_exit_status", 0) == 0 ||
        error(basename(recpath), " is not a complete record of every requested round with bench exit status 0; only such a record updates the cache")
    path = reference_cache_path(rec["hardware"])
    cache, written = merged_cache(isfile(path) ? JSON.parsefile(path) : nothing, rec; path, recpath)
    open(io -> (JSON.json(io, ordered(cache); pretty = true); println(io)), path, "w")
    println(basename(path), ": wrote ", written["libxc"], " Libxc and ", written["rustxc"], " rustxc cells from ", basename(recpath))
    return path
end

# The cache `old` (or nothing) with the reference cells of the record `rec`, and the number of cells written per arm.
function merged_cache(old, rec; path = "the cache", recpath = "the run")
    override = get(get(rec, "reference_cache", Dict()), "retime_override", false) === true
    cur = (;
        points = rec["points"], seed = rec["seed"], population = rec["population"],
        libxc = (rec["libxc_version"], rec["libxc_build"]), rustxc = rec["rustxc_commit"],
    )
    # A re-timed record may replace a cache whose pinned values it differs from; any other must match.
    override && !isnothing(old) && !isnothing(cache_mismatch(old, path; cur...)) && (old = nothing)
    cache = Dict{String, Any}()
    if isnothing(old)
        cache["cells"] = Dict{String, Any}("libxc" => Dict{String, Any}(), "rustxc" => Dict{String, Any}())
    else
        check_cache_run(old, path; cur...)
        cache = Dict{String, Any}(String(k) => v for (k, v) in old)
        cache["cells"] = Dict{String, Any}(String(a) => Dict{String, Any}(String(k) => v for (k, v) in m) for (a, m) in old["cells"])
    end
    cache["schema"] = CACHE_SCHEMA
    cache["hardware"] = rec["hardware"]
    cache["points"], cache["seed"], cache["population"] = cur.points, cur.seed, cur.population
    delete!(cache, "libxc_jll_version")
    cache["libxc_version"], cache["libxc_build"] = cur.libxc
    cache["rustxc_commit"] = first_given(cur.rustxc, get(cache, "rustxc_commit", nothing))
    source = Dict("record" => basename(recpath), "purexc_commit" => rec["purexc_commit"])
    written = Dict("libxc" => 0, "rustxc" => 0)
    for c in rec["cells"], (arm, ref) in c["references"]
        get(ref, "cache_update", !get(ref, "reused", false)) === true || continue
        key = cell_key(c["functional"], c["spin"], c["order"], c["precision"])
        available = ref["status"] == "available"
        cal = Float64[v for r in rec["rounds"] for v in get(get(r["calibration_s"], arm, Dict()), key, [])]
        cache["cells"][arm][key] = Dict(
            "status" => ref["status"], "seconds" => available ? ref["seconds"] : [],
            "forms" => ref["forms"], "calibration_s" => median(cal), "source" => source,
        )
        isnothing(get(ref, "shared_with", nothing)) || (cache["cells"][arm][key]["shared_with"] = ref["shared_with"])
        haskey(ref, "points_digest") && (cache["cells"][arm][key]["points_digest"] = ref["points_digest"])
        written[arm] += 1
    end
    return cache, written
end

if abspath(PROGRAM_FILE) == @__FILE__
    isempty(ARGS) && error("usage: update_reference_cache.jl <speed.json>...")
    foreach(update_reference_cache, ARGS)
end
