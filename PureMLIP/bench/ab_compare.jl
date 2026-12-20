# Interleaved A/B timing of two PureMLIP versions on `mace_energy_forces!` and `mace_energy!`.
#
#   PUREMLIP_AB_BASE=<git ref> PUREMLIP_BENCH_CASES="5:64,5:32" \
#       julia --project=PureMLIP/bench PureMLIP/bench/ab_compare.jl
#
# macOS only: it reads `sysctl` (swap usage, CPU brand). Two PureMLIP versions cannot load into
# one process (same UUID), so each side runs in its own child process, alternating
# the order within consecutive pairs (base, head, then head, base, ...) so that a steady drift of the
# machine does not favor one side. The head side is the working tree of this checkout; the base side
# is a `git worktree` of PUREMLIP_AB_BASE in a temporary directory outside the repository, removed
# at exit. Each side gets its own temporary environment whose `[sources]` point PureMLIP at that
# side's tree; both pin the same Chairmarks version (the one in the bench Manifest). A child
# warms up, then reports the median of three one-evaluation Chairmarks samples per case and entry
# point. The ratio of a pair is head/base, so a value below 1 means the head is faster.
#
#   PUREMLIP_AB_BASE         git ref of the base side (required)
#   PUREMLIP_CHECKPOINT_DIR  directory with mace-mpa-0-medium.model
#   PUREMLIP_BENCH_CASES     cases as "N:precision,..." (default "5:64,5:32")
#   PUREMLIP_AB_PAIRS        kept pairs to collect (default 5)
#   PUREMLIP_AB_OUT          JSON output path (default: a new file under the system temp directory,
#                            whose path is printed; pass PureMLIP/bench/results/... to keep a record)
#   PUREMLIP_AB_LOAD         "PureBLAS": the head side runs `using PureBLAS; PureBLAS.activate()`
#                            before warm-up; the base side stays on OpenBLAS
#   PUREMLIP_AB_LOAD_BASE    "1": the base side loads and activates the same PureBLAS too, so the
#                            ratio compares the two PureMLIP versions on PureBLAS
#   PUREMLIP_AB_PUREBLAS     PureBLAS checkout (a directory or a URL), required with
#                            PUREMLIP_AB_LOAD=PureBLAS
#   PUREMLIP_AB_PUREBLAS_REV branch, tag or full commit hash of a URL source (default HEAD, the
#                            default branch); the commit it resolves to is pinned and recorded
#   PUREMLIP_AB_ENERGY_WORKSPACE  "1": `mace_energy!` runs on a `MACEEnergyWorkspace` on each side
#                            that defines one, and on the `MACEWorkspace` on a side that does not
#   PUREMLIP_AB_CAL_TOLERANCE  calibration tolerances "<within>,<pair>" (default "0.03,0.01"; see below)
#   PUREMLIP_AB_EDGE_CHUNK, PUREMLIP_AB_EDGE_CHUNK_BASE  the `edge_chunk` of the head's and the base's
#                            MACEWorkspace (default: each workspace's default); the record
#                            states the value each side used per case
#   PUREMLIP_AB_THREADS      Julia threads of the head side (default 1). Above 1 the head child runs
#                            under `-t <n>,0 --gcthreads=1,0`, its MACEWorkspace has
#                            PUREMLIP_AB_NCHUNKS receiver chunks (default: the thread count), and both
#                            entry points get a `ThreadedChunks`; the base side keeps one thread
#                            and its default workspace. BLAS keeps one thread on both sides, and
#                            a PureBLAS side asserts that its own thread pool is off
#                            (`PureBLAS.get_num_threads() == 1`).
#
# A pair is discarded, and measured again, when swap usage grew while it ran, or when a fixed
# scalar calibration loop (independent of PureMLIP) shows the children ran at different speeds,
# as when another process shares the core or the scheduler moves a child between core types. One thread
# (`-t 1`) unless PUREMLIP_AB_THREADS gives the head more; one BLAS thread everywhere
# (`BLAS.set_num_threads(1)`). The calibration loop runs on one thread in every child.
using Chairmarks, JSON, LinearAlgebra, Pkg, Printf, Statistics

const SAMPLES = 3
const WARMUP_EVALS = 5
const MAX_DISCARDS = 20
const CAL_REPEATS = 30
# A pair is discarded when the calibration medians of its two children differ by more than
# CAL_PAIR_TOLERANCE, or when one child's calibration varies by more than CAL_WITHIN_TOLERANCE.
# PUREMLIP_AB_CAL_TOLERANCE="<within>,<pair>" replaces both (fractions); the record states them. On a
# host whose core types differ in speed by more than the defaults (two speed levels about 3.5 %
# apart have been seen), the defaults discard nearly every pair, and only an effect well above
# the chosen tolerances can be read.
const CAL_WITHIN_TOLERANCE, CAL_PAIR_TOLERANCE = parse.(Float64, split(get(ENV, "PUREMLIP_AB_CAL_TOLERANCE", "0.03,0.01"), ','))
const ENTRIES = ("mace_energy_forces!", "mace_energy!")

swap_used_mb() = parse(Float64, match(r"used = ([0-9.]+)M", read(`sysctl -n vm.swapusage`, String))[1])

# ---------------------------------------------------------------------------------------------
# Child: measures every case on the PureMLIP of the active environment and prints one line per
# result: `RESULT <case> <entry> <seconds>` and `BLAS <library file names>`.
# ---------------------------------------------------------------------------------------------
function child_main(structures, cases, load, threads, nchunks, edge_chunk)
    PM = Base.require(Main, :PureMLIP)
    include(structures)
    BLAS.set_num_threads(1)
    Threads.nthreads() == threads || error("expected ", threads, " threads, got ", Threads.nthreads())
    if load == "PureBLAS"
        pb = Base.require(Main, :PureBLAS)
        Base.invokelatest(pb.activate)
        Base.invokelatest(pb.is_active) || error("PureBLAS did not become active")
        BLAS.set_num_threads(1)
        Base.invokelatest(pb.get_num_threads) == 1 || error("the PureBLAS thread pool is on")
    elseif load != ""
        error("unknown PUREMLIP_AB_LOAD: ", load)
    end
    Base.invokelatest(measure, PM, cases, threads, nchunks, edge_chunk)
    println("PKG\t", join(("$(v.name)=$(v.version)" for (_, v) in Pkg.dependencies() if v.version !== nothing), ","))
    println("ENERGY_WORKSPACE\t", get(ENV, "PUREMLIP_AB_ENERGY_WORKSPACE", "") == "1" && isdefined(PM, :MACEEnergyWorkspace) ? "MACEEnergyWorkspace" : "MACEWorkspace")
    println("BLAS\t", join((basename(l.libname) for l in BLAS.get_config().loaded_libs), ","))
    return
end

# Time of a fixed scalar loop (minimum over repeats). It does not touch PureMLIP, so it moves
# only with the speed of the core the process is on, not with the code under test.
function calibrate()
    best = Inf
    for _ in 1:CAL_REPEATS
        t = time_ns()
        x = 1.0
        for i in 1:1_000_000
            x = muladd(x, 0.9999999, 1.0e-9 * i)
        end
        best = min(best, (time_ns() - t) / 1.0e9 + 0 * x)
    end
    return best
end

# The workspace of `mace_energy!`: a MACEEnergyWorkspace when PUREMLIP_AB_ENERGY_WORKSPACE=1 and
# this side defines one, otherwise the MACEWorkspace `ws` of `mace_energy_forces!`.
function energy_workspace(PM, ::Type{T}, model, n_atoms, n_edges, ws) where {T}
    get(ENV, "PUREMLIP_AB_ENERGY_WORKSPACE", "") == "1" && isdefined(PM, :MACEEnergyWorkspace) || return ws
    return PM.MACEEnergyWorkspace{T}(model, n_atoms, n_edges)
end

# The MACEWorkspace of `mace_energy_forces!`, given the elements of the structure on a side whose
# workspace builds per-element contraction matrices (it then requires them), with `nchunks`
# receiver chunks when that is above 1 and `edge_chunk` edges per edge chunk when that is above 0
# (0: the workspace default).
function workspace(PM, ::Type{T}, model, n_atoms, n_edges, z, nchunks, edge_chunk) where {T}
    kw = edge_chunk > 0 ? (; edge_chunk) : (;)
    nchunks == 1 || return PM.MACEWorkspace{T}(model, n_atoms, n_edges; elements = z, nchunks, kw...)
    isdefined(PM.Tensors, :ContractionMatrices) || return PM.MACEWorkspace{T}(model, n_atoms, n_edges; kw...)
    return PM.MACEWorkspace{T}(model, n_atoms, n_edges; elements = z, kw...)
end

function measure(PM, cases, threads, nchunks, edge_chunk)
    # A `ThreadedChunks` of the workspace as the last argument on a threaded side, no extra argument
    # otherwise; it is closed after its case, so that the next case finds the threads free.
    ck = PM.load_mace_checkpoint(joinpath(ENV["PUREMLIP_CHECKPOINT_DIR"], "mace-mpa-0-medium.model"))
    for (N, T) in cases
        cu = Main.cu_bench(N)
        model = PM.MACEModel{T}(ck)
        positions = Matrix{T}(cu.positions')
        cell = Matrix{T}(cu.cell')
        z = cu.atomic_numbers
        nl = PM.neighbor_list(positions, cell, model.r_max; extra_capacity = 64)
        ws = workspace(PM, T, model, length(z), nl.n_edges, z, nchunks, edge_chunk)
        extra = threads > 1 ? (PM.ThreadedChunks(ws),) : ()
        println("EDGE_CHUNK\t", N, ":", T === Float64 ? 64 : 32, "\t", ws.edge_chunk)
        ews = energy_workspace(PM, T, model, length(z), nl.n_edges, ws)
        res = PM.MACEResult{T}(length(z))
        evals = (
            "mace_energy_forces!" => () -> PM.mace_energy_forces!(res, ws, model, positions, cell, z, nl, extra...),
            "mace_energy!" => () -> PM.mace_energy!(res, ews, model, positions, cell, z, nl, extra...),
        )
        for (name, f) in evals
            for _ in 1:WARMUP_EVALS
                f()
            end
            cal0 = calibrate()
            t = median([s.time for s in (@be f() evals = 1 samples = SAMPLES seconds = 600).samples])
            cal1 = calibrate()
            println("RESULT\t", N, ":", T === Float64 ? 64 : 32, "\t", name, "\t", t, "\t", cal0, "\t", cal1)
        end
        foreach(close, extra)
    end
    return
end

# ---------------------------------------------------------------------------------------------
# Driver
# ---------------------------------------------------------------------------------------------
git(dir, args...) = readchomp(`git -C $dir $args`)

function commit_label(tree)
    sha = git(tree, "rev-parse", "--short=12", "HEAD")
    return isempty(git(tree, "status", "--porcelain", "--untracked-files=no")) ? sha : sha * "-dirty"
end

function chairmarks_version()
    manifest = Base.parsed_toml(joinpath(@__DIR__, "Manifest.toml"))
    return only(manifest["deps"]["Chairmarks"])["version"]
end

# Writes and instantiates an environment whose PureMLIP is the one in `tree`. `extra` maps
# further package names to `(uuid, source)` where source is a `[sources]` entry.
function make_env(dir, tree, extra)
    mkpath(dir)
    uuids = Dict(
        "Chairmarks" => "0ca39b1e-fe0b-4e98-acfc-b1656634c4de",
        "LinearAlgebra" => "37e2e46d-f89d-539d-b4ee-838fcccc9c8e",
        "JSON" => "682c06a0-de6a-54ab-a142-c8b1cf79cde6",
        "Printf" => "de0858da-6303-5e67-8744-51eddeeeb8d7",
        "Statistics" => "10745b16-79ce-11e8-11f9-7d13ad32a3b2",
        "PureMLIP" => "e31974d8-f9c1-4d27-8220-1506e2a12d0a",
    )
    open(joinpath(dir, "Project.toml"), "w") do io
        println(io, "[deps]")
        for (name, uuid) in uuids
            println(io, name, " = \"", uuid, "\"")
        end
        for (name, (uuid, _)) in extra
            println(io, name, " = \"", uuid, "\"")
        end
        println(io, "\n[sources]")
        println(io, "PureMLIP = {path = \"", joinpath(tree, "PureMLIP"), "\"}")
        for (name, (_, source)) in extra
            println(io, name, " = ", source)
        end
        println(io, "\n[compat]\nChairmarks = \"=", chairmarks_version(), "\"\nJSON = \"1.6\"")
    end
    code = "using Pkg; Pkg.instantiate(); Pkg.precompile()"
    run(`$(Base.julia_cmd()) --project=$dir -e $code`)
    return dir
end

function run_child(env, structures, cases, load, threads = 1, nchunks = 1, edge_chunk = 0)
    spec = join(("$N:$(T === Float64 ? 64 : 32)" for (N, T) in cases), ",")
    tflags = threads == 1 ? `-t 1` : `-t $threads,0 --gcthreads=1,0`
    cmd = setenv(
        `$(Base.julia_cmd()) $tflags --project=$env $(@__FILE__) --child $structures $spec $load $threads $nchunks $edge_chunk`,
        merge(ENV, Dict("OPENBLAS_NUM_THREADS" => "1")),
    )
    out = read(cmd, String)
    results = Dict{Tuple{String, String}, NTuple{3, Float64}}()
    blas = String[]
    energy_ws = ""
    edge_chunks = Dict{String, Int}()
    pkgs = Dict{String, String}()
    for line in split(out, '\n')
        f = split(line, '\t')
        if f[1] == "RESULT"
            results[(f[2], f[3])] = (parse(Float64, f[4]), parse(Float64, f[5]), parse(Float64, f[6]))
        elseif f[1] == "BLAS"
            blas = split(f[2], ',')
        elseif f[1] == "ENERGY_WORKSPACE"
            energy_ws = String(f[2])
        elseif f[1] == "EDGE_CHUNK"
            edge_chunks[f[2]] = parse(Int, f[3])
        elseif f[1] == "PKG"
            for kv in split(f[2], ',')
                name, ver = split(kv, '=')
                pkgs[name] = ver
            end
        end
    end
    return (; results, blas, pkgs, energy_ws, edge_chunks)
end

first_times(r) = Dict(string(k[1], " ", k[2]) => v[1] for (k, v) in r)
calibrations(r) = Dict(string(k[1], " ", k[2]) => [v[2], v[3]] for (k, v) in r)

function pair_discard_reason(rb, rh, sw0, sw1)
    sw1 > sw0 + 1 && return "swap usage grew during the pair"
    cals(r) = [c for v in values(r) for c in v[2:3]]
    cb, ch = cals(rb), cals(rh)
    for (name, c) in (("base", cb), ("head", ch))
        spread = maximum(c) / minimum(c) - 1
        spread > CAL_WITHIN_TOLERANCE && return @sprintf("calibration varied by %.1f%% within the %s child", 100 * spread, name)
    end
    d = median(ch) / median(cb) - 1
    abs(d) > CAL_PAIR_TOLERANCE && return @sprintf("calibration medians differ by %.1f%% between the children", 100 * d)
    return nothing
end

# The PureBLAS source of the sides that load it (the head, and the base with
# PUREMLIP_AB_LOAD_BASE=1), as a `[sources]` entry, and the commit it pins. A checkout
# is used as it is and labeled like the PureMLIP trees. A URL is pinned to one commit: `rev` is a
# full commit hash or a branch or tag that `git ls-remote` resolves to exactly one commit, so the
# record names the PureBLAS revision that ran.
function pureblas_source(spec, rev)
    isdir(spec) && return "{path = \"$(abspath(spec))\"}", commit_label(spec)
    sha = if occursin(r"^[0-9a-f]{40}$", rev)
        rev
    else
        lines = filter(!isempty, split(readchomp(`git ls-remote $spec $rev`), '\n'))
        length(lines) == 1 || error("PUREMLIP_AB_PUREBLAS_REV=$rev matches $(length(lines)) refs of $spec; give one branch, tag or full commit hash")
        String(first(split(only(lines))))
    end
    return "{url = \"$spec\", rev = \"$sha\"}", sha[1:12]
end

function summarize(cases, kept)
    entries = []
    isempty(kept) && return entries
    for (N, T) in cases
        key = "$N:$(T === Float64 ? 64 : 32)"
        per_entry = map(ENTRIES) do e
            ratios = [p.head_s[(key, e)][1] / p.base_s[(key, e)][1] for p in kept]
            (;
                entry_point = e, pair_ratios = ratios, median = median(ratios), min = minimum(ratios), max = maximum(ratios),
                base_s = [p.base_s[(key, e)][1] for p in kept], head_s = [p.head_s[(key, e)][1] for p in kept],
            )
        end
        push!(entries, (; system = "cu_bench($N)", precision = string(T), entries = per_entry))
    end
    return entries
end

function driver_main()
    root = git(@__DIR__, "rev-parse", "--show-toplevel")
    base_ref = get(ENV, "PUREMLIP_AB_BASE", "")
    isempty(base_ref) && error("set PUREMLIP_AB_BASE to a git ref")
    cases = [
        (parse(Int, a), b == "64" ? Float64 : Float32) for (a, b) in
            split.(split(get(ENV, "PUREMLIP_BENCH_CASES", "5:64,5:32"), ','), ':')
    ]
    npairs = parse(Int, get(ENV, "PUREMLIP_AB_PAIRS", "5"))
    out = get(ENV, "PUREMLIP_AB_OUT", tempname() * "_ab_compare.json")
    load = get(ENV, "PUREMLIP_AB_LOAD", "")
    load in ("", "PureBLAS") || error("PUREMLIP_AB_LOAD must be empty or PureBLAS")
    base_load = get(ENV, "PUREMLIP_AB_LOAD_BASE", "") == "1" ? load : ""
    get(ENV, "PUREMLIP_AB_LOAD_BASE", "") == "1" && isempty(load) && error("PUREMLIP_AB_LOAD_BASE=1 needs PUREMLIP_AB_LOAD")
    threads = parse(Int, get(ENV, "PUREMLIP_AB_THREADS", "1"))
    nchunks = parse(Int, get(ENV, "PUREMLIP_AB_NCHUNKS", string(threads)))
    edge_chunk = parse(Int, get(ENV, "PUREMLIP_AB_EDGE_CHUNK", "0"))
    base_edge_chunk = parse(Int, get(ENV, "PUREMLIP_AB_EDGE_CHUNK_BASE", "0"))
    threads >= 1 && nchunks >= 1 || error("PUREMLIP_AB_THREADS and PUREMLIP_AB_NCHUNKS must be positive")
    threads > 1 && get(ENV, "PUREMLIP_AB_ENERGY_WORKSPACE", "") == "1" &&
        error("PUREMLIP_AB_THREADS above 1 needs the MACEWorkspace: a MACEEnergyWorkspace has one set of buffers")
    head_extra = Dict{String, Tuple{String, String}}()
    pureblas_commit = nothing
    if load == "PureBLAS"
        spec = get(ENV, "PUREMLIP_AB_PUREBLAS", "")
        isempty(spec) && error("PUREMLIP_AB_LOAD=PureBLAS needs PUREMLIP_AB_PUREBLAS (a checkout path or URL)")
        source, pureblas_commit = pureblas_source(spec, get(ENV, "PUREMLIP_AB_PUREBLAS_REV", "HEAD"))
        head_extra["PureBLAS"] = ("cc9e14db-574f-4602-bf53-1167cc4b26d2", source)
    end
    structures = joinpath(root, "PureMLIP", "test", "reference", "structures.jl")

    scratch = mktempdir()
    base_tree = joinpath(scratch, "base")
    git(root, "worktree", "add", "--detach", base_tree, base_ref)
    try
        base_sha, head_sha = commit_label(base_tree), commit_label(root)
        println("base ", base_sha, "  head ", head_sha)
        base_env = make_env(joinpath(scratch, "env_base"), base_tree, isempty(base_load) ? Dict{String, Tuple{String, String}}() : head_extra)
        head_env = make_env(joinpath(scratch, "env_head"), root, head_extra)

        # Untimed pair first: it pays the compilation of both sides' environments once.
        run_child(base_env, structures, cases, base_load, 1, 1, base_edge_chunk)
        run_child(head_env, structures, cases, load, threads, nchunks, edge_chunk)

        kept = Any[]
        discarded = Any[]
        last = Dict{String, Any}()
        sw_first = swap_used_mb()
        write_doc = function (sw_last)
            doc = (;
                schema = "puremlip-ab-compare-v4",
                machine = Sys.isapple() ? strip(read(`sysctl -n machdep.cpu.brand_string`, String)) : string(Sys.CPU_NAME),
                julia_version = string(VERSION), chairmarks_version = chairmarks_version(),
                base_ref, base_commit = base_sha, head_commit = head_sha,
                pureblas_commit, load = isempty(load) ? "none" : load, base_load = isempty(base_load) ? "none" : base_load,
                threads = (; base = 1, head = threads), head_nchunks = nchunks,
                head_threads_flags = threads == 1 ? "-t 1" : "-t $threads,0 --gcthreads=1,0", blas_threads = 1,
                pureblas_threads = isempty(load) ? nothing : 1,
                blas_libraries = Dict(k => v.blas for (k, v) in last),
                energy_workspace = Dict(k => v.energy_ws for (k, v) in last),
                edge_chunk = Dict(k => v.edge_chunks for (k, v) in last),
                package_versions = Dict(k => v.pkgs for (k, v) in last),
                samples_per_evaluation_point = SAMPLES, warmup_evaluations = WARMUP_EVALS,
                ratio = "head/base per pair; below 1 means the head is faster",
                order = "odd pairs run base then head, even pairs head then base",
                calibration = "seconds of a fixed scalar loop before and after each measurement; pairs are discarded when base and head medians differ by more than $(100 * CAL_PAIR_TOLERANCE)% or one child varies by more than $(100 * CAL_WITHIN_TOLERANCE)%",
                swap_first_start_mb = sw_first, swap_last_end_mb = sw_last,
                pairs = [
                    (; p.pair, p.order, p.swap_before_mb, p.swap_after_mb, base_calibration_s = calibrations(p.base_s), head_calibration_s = calibrations(p.head_s))
                        for p in kept
                ],
                discarded_pairs = discarded, cases = summarize(cases, kept),
            )
            open(io -> (JSON.json(io, doc; pretty = true); println(io)), out, "w")
            return doc
        end
        attempt = 0
        while length(kept) < npairs
            attempt += 1
            base_first = isodd(attempt)
            sw0 = swap_used_mb()
            sides = base_first ? (:base, :head) : (:head, :base)
            r = Dict{Symbol, Any}()
            for side in sides
                r[side] = side === :base ? run_child(base_env, structures, cases, base_load, 1, 1, base_edge_chunk) : run_child(head_env, structures, cases, load, threads, nchunks, edge_chunk)
            end
            last["base"], last["head"] = r[:base], r[:head]
            rb, rh = r[:base].results, r[:head].results
            sw1 = swap_used_mb()
            order = base_first ? "base,head" : "head,base"
            pair = (; pair = attempt, order, swap_before_mb = sw0, swap_after_mb = sw1, base_s = rb, head_s = rh)
            reason = pair_discard_reason(rb, rh, sw0, sw1)
            if reason !== nothing
                println("pair discarded: ", reason)
                push!(
                    discarded, (;
                        pair.pair, pair.order, reason, pair.swap_before_mb, pair.swap_after_mb,
                        base_s = first_times(rb), head_s = first_times(rh), base_calibration_s = calibrations(rb), head_calibration_s = calibrations(rh),
                    )
                )
                if length(discarded) >= MAX_DISCARDS
                    write_doc(swap_used_mb())
                    println("results written to ", out)
                    error(length(discarded), " discards (swap growth or calibration): the machine is too busy")
                end
                continue
            end
            push!(kept, pair)
            @printf(
                "pair %d (%s)  %s\n", length(kept), order,
                join((@sprintf("%s %s %.3f", k[1], k[2], rh[k][1] / rb[k][1]) for k in sort(collect(keys(rb)))), "  ")
            )
        end
        sw_last = swap_used_mb()
        doc = write_doc(sw_last)
        for e in doc.cases, x in e.entries
            @printf("%s %-7s %-20s median %.4f  min %.4f  max %.4f\n", e.system, e.precision, x.entry_point, x.median, x.min, x.max)
        end
        @printf("%d pairs kept, %d discarded\n", length(kept), length(discarded))
        @printf("swap at start %.2f MB, at end %.2f MB\n", sw_first, sw_last)
        println("results written to ", out)
    finally
        try
            git(root, "worktree", "remove", "--force", base_tree)
        catch err
            @warn "could not remove the base worktree" err
        end
        rm(scratch; recursive = true, force = true)
    end
    return
end

if !isempty(ARGS) && ARGS[1] == "--child"
    structures, spec, load = ARGS[2], ARGS[3], ARGS[4]
    threads, nchunks, edge_chunk = parse(Int, ARGS[5]), parse(Int, ARGS[6]), parse(Int, ARGS[7])
    cases = [(parse(Int, a), b == "64" ? Float64 : Float32) for (a, b) in split.(split(spec, ','), ':')]
    child_main(structures, cases, load, threads, nchunks, edge_chunk)
else
    driver_main()
end
