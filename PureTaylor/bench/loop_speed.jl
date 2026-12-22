# Interleaved timing of PureTaylor's series operations against a reference PureTaylor and, above
# the unroll limit, against TaylorSeries.jl; or, in the PureXC mode, of PureXC's `xc_derivatives`
# against PureXC on the reference PureTaylor.
#
#   PURETAYLOR_LOOP_REF=<project> PURETAYLOR_LOOP_TS=<project> \
#       julia --project=PureTaylor/bench PureTaylor/bench/loop_speed.jl
#   PURETAYLOR_LOOP_MODE=xc PURETAYLOR_LOOP_XC_NEW=<project> PURETAYLOR_LOOP_XC_REF=<project> \
#       julia --project=PureTaylor/bench PureTaylor/bench/loop_speed.jl
#
# Arms. "new": PureTaylor of this tree (the bench project). "ref": the PureTaylor of the project
# PURETAYLOR_LOOP_REF, a copy of the reference commit (PURETAYLOR_LOOP_REF_COMMIT names it in the
# record). "ts": TaylorSeries in the project PURETAYLOR_LOOP_TS, which also holds Chairmarks and
# JSON; TaylorSeries is not a dependency of PureTaylor or of its bench project. In the PureXC mode
# the arms "new" and "ref" are projects holding PureXC on this tree's PureTaylor and on the
# reference, with Chairmarks and JSON.
#
# Cells. Operands in N variables to order K, Float64: s = Σᵢ xᵢ with xᵢ = 1 + i/10 + uᵢ (a linear
# series, all N variables) and d = exp(s/10)·s (dense). Operations: mul d·s, mul_dense d·d, exp(d),
# log(d), inv(d), div d/(d + 1), add d + s. Above the unroll limit (L > 126 coefficients: N = 3,
# K = 8 to 10; N = 5, K = 5 to 10) all three arms run; at or below it (N = 2, K = 10; N = 3, K = 6, 7;
# N = 5, K = 2 to 4), "new" and "ref". PureXC mode: `xc_derivatives` of polarized pbe, pbe_c and
# lyp_c at ρ = (0.31, 0.17), σ = (0.052, 0.018, 0.031), orders 0 to 10.
#
# Method, as in ab_speed.jl: each arm runs in its own child process with one thread; a round runs
# one child per arm, the arm order rotating by one from round to round. A child times its first call
# of each cell (compilation and one evaluation), warms up, estimates the time of one evaluation,
# and takes SAMPLES Chairmarks samples of a fixed number of evaluations each, chosen so that a
# sample lasts about SAMPLE_SECONDS; the time of a cell in a round is the median of the samples
# (seconds per evaluation). A speed-up is reference time / arm time per round (above 1: the arm is faster), and
# the reported speed-up is the median over the rounds, with its minimum and maximum. Rounds are not
# discarded; each child records a fixed scalar calibration loop before and after its cells, and
# each round the 1-minute load average, so that a busy machine shows in the record. The values of
# each cell (coefficients in `multi_indices` order, or the outputs of `xc_derivatives`) are
# recorded once per arm; the record gives the largest relative difference of "new" from "ref" and
# from "ts" over the entries.
#
#   PURETAYLOR_LOOP_ROUNDS  rounds (default 5)
#   PURETAYLOR_LOOP_SAMPLES samples per cell (default 101)
#   PURETAYLOR_LOOP_SIZES   "all" (default), "high" or "low": the sizes above or at or below the
#                           unroll limit only
#   PURETAYLOR_LOOP_OUT     JSON output path (default: a new file under the system temp directory,
#                           whose path is printed; pass PureTaylor/bench/results/... to keep a record)
using Chairmarks, JSON, Printf, Statistics

const MODE = get(ENV, "PURETAYLOR_LOOP_MODE", "taylor")
const SAMPLES = parse(Int, get(ENV, "PURETAYLOR_LOOP_SAMPLES", "101"))
const SAMPLE_SECONDS = 1.0e-3
const SIZES = get(ENV, "PURETAYLOR_LOOP_SIZES", "all")
const HIGH = SIZES == "low" ? () : ((3, 8), (3, 9), (3, 10), (5, 5), (5, 6), (5, 7), (5, 8), (5, 9), (5, 10))
const LOW = SIZES == "high" ? () : ((2, 10), (3, 6), (3, 7), (5, 2), (5, 3), (5, 4))
const OPS = ("mul", "mul_dense", "exp", "log", "inv", "div", "add")
const XC_ORDERS = 0:10
const CAL_REPEATS = 30

# ---------------------------------------------------------------------------------------------
# Child
# ---------------------------------------------------------------------------------------------

# Time of a fixed scalar loop (minimum over repeats); it moves only with the speed of the core.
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

const PT_CODE = raw"""
    module Arm
    using PureTaylor
    const P = PureTaylor
    function operands(::Val{N}, ::Val{K}) where {N, K}
        s = sum(ntuple(i -> P.variable(Val(N), Val(K), Val(i), 1.0 + i / 10), Val(N)))
        return exp(s / 10) * s, s
    end
    const FUNS = (;
        mul = t -> t[1] * t[2], mul_dense = t -> t[1] * t[1], exp = t -> exp(t[1]), log = t -> log(t[1]),
        inv = t -> inv(t[1]), div = t -> t[1] / (t[1] + 1), add = t -> t[1] + t[2],
    )
    cell(N, K, op) = (operands(Val(N), Val(K)), FUNS[Symbol(op)])
    function coeffs(r::P.Taylor{N, K}) where {N, K}
        return [Float64(P.coefficient(r, α)) for α in P.multi_indices(Val(N), Val(K))]
    end
    end
"""

const TS_CODE = raw"""
    module Arm
    using TaylorSeries
    import PureTaylor
    const P = PureTaylor
    function operands(N, K)
        xs = variables(Float64, JetSpace(K, ["x$i" for i in 1:N]))
        s = sum(1.0 + i / 10 + xs[i] for i in 1:N)
        return exp(s / 10) * s, s
    end
    const FUNS = (;
        mul = t -> t[1] * t[2], mul_dense = t -> t[1] * t[1], exp = t -> exp(t[1]), log = t -> log(t[1]),
        inv = t -> inv(t[1]), div = t -> t[1] / (t[1] + 1), add = t -> t[1] + t[2],
    )
    cell(N, K, op) = (operands(N, K), FUNS[Symbol(op)])
    coeffs(r, N, K) = [Float64(getcoeff(r, collect(α))) for α in P.multi_indices(Val(N), Val(K))]
    end
"""

const XC_CODE = raw"""
    module Arm
    using PureXC
    const FUNS = (; pbe = pbe(), pbe_c = pbe_c(), lyp_c = lyp_c())
    const ρ, σ = (0.31, 0.17), (0.052, 0.018, 0.031)
    cell(f, K) = ((FUNS[Symbol(f)], Val(K)), t -> xc_derivatives(t[1], t[2], ρ, σ))
    function coeffs(r::NamedTuple)
        v = Float64[]
        for x in r
            x isa Tuple ? append!(v, Float64.(x)) : push!(v, Float64(x))
        end
        return v
    end
    end
"""

function time_cell(args, f::F) where {F}
    t0 = time_ns()
    r = f(args)
    first_call_s = (time_ns() - t0) / 1.0e9
    estimate = median([s.time for s in (@be args f seconds = 0.05).samples])
    evals = clamp(round(Int, SAMPLE_SECONDS / estimate), 1, 1_000_000)
    b = @be args f evals = evals samples = SAMPLES seconds = 1000
    samples_s = [s.time for s in b.samples]
    return r, (; median_s = median(samples_s), first_call_s, evals = Int(first(b.samples).evals), samples_s)
end

function child_main(arm, values_wanted)
    Threads.nthreads() == 1 || error("expected 1 thread")
    include_string(Main, MODE == "xc" ? XC_CODE : arm == "ts" ? TS_CODE : PT_CODE)
    A = Base.invokelatest(getfield, Main, :Arm)
    # The functions of `Arm` are newer than this method: each is read and called in the latest world.
    call(name, args...) = Base.invokelatest(Base.invokelatest(getfield, A, name), args...)
    cal0 = calibrate()
    cells = Dict{String, Any}()
    vals = Dict{String, Vector{Float64}}()
    if MODE == "xc"
        for K in XC_ORDERS, f in ("pbe", "pbe_c", "lyp_c")
            args, fun = call(:cell, f, K)
            r, t = Base.invokelatest(time_cell, args, fun)
            name = "$(f)_K$K"
            cells[name] = t
            values_wanted && (vals[name] = call(:coeffs, r))
        end
    else
        sizes = arm == "ts" ? HIGH : (HIGH..., LOW...)
        for (N, K) in sizes, op in OPS
            args, fun = call(:cell, N, K, op)
            r, t = Base.invokelatest(time_cell, args, fun)
            name = "$(op)_N$(N)_K$K"
            cells[name] = t
            values_wanted && (vals[name] = arm == "ts" ? call(:coeffs, r, N, K) : call(:coeffs, r))
        end
    end
    cal1 = calibrate()
    # The version of the package under test in this arm's project.
    pkg = MODE == "xc" ? :PureXC : arm == "ts" ? :TaylorSeries : :PureTaylor
    version = string(Base.invokelatest(pkgversion, Base.invokelatest(getfield, A, pkg)))
    println("RESULT\t", JSON.json((; arm, version, calibration_s = [cal0, cal1], cells, values = vals)))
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

function projects()
    MODE == "xc" && return Dict("new" => ENV["PURETAYLOR_LOOP_XC_NEW"], "ref" => ENV["PURETAYLOR_LOOP_XC_REF"])
    p = Dict("new" => Base.active_project(), "ref" => ENV["PURETAYLOR_LOOP_REF"])
    # TaylorSeries runs only the sizes above the unroll limit.
    SIZES == "low" || (p["ts"] = ENV["PURETAYLOR_LOOP_TS"])
    return p
end

function run_child(arm, project, values_wanted)
    cmd = `$(Base.julia_cmd()) -t 1 --startup-file=no --project=$project $(@__FILE__) --child $arm $(values_wanted ? "values" : "")`
    env = ("PURETAYLOR_LOOP_MODE" => MODE, "PURETAYLOR_LOOP_SAMPLES" => string(SAMPLES), "PURETAYLOR_LOOP_SIZES" => SIZES)
    for line in split(withenv(() -> read(cmd, String), env...), '\n')
        startswith(line, "RESULT\t") || continue
        r = JSON.parse(line[8:end])
        r["arm"] == arm || error("the child for ", arm, " reported ", r["arm"])
        return r
    end
    error("the child for ", arm, " reported no result")
end

load_average() = Sys.isapple() ? strip(read(`sysctl -n vm.loadavg`, String)) : strip(read("/proc/loadavg", String))

function maxreldiff(a, b)
    length(a) == length(b) || return NaN
    s = maximum(abs, b; init = 0.0)
    return maximum((abs(x - y) / max(abs(y), eps() * s) for (x, y) in zip(a, b) if isfinite(x) || isfinite(y)); init = 0.0)
end

function driver_main()
    root = git(@__DIR__, "rev-parse", "--show-toplevel")
    nrounds = parse(Int, get(ENV, "PURETAYLOR_LOOP_ROUNDS", "5"))
    out = get(ENV, "PURETAYLOR_LOOP_OUT", tempname() * "_loop_speed.json")
    proj = projects()
    arms = sort(collect(keys(proj)); by = a -> findfirst(==(a), ("new", "ref", "ts")))
    commit = commit_label(root)
    println("commit ", commit, "  mode ", MODE)
    rounds = Any[]
    values = Dict{String, Any}()
    for r in 1:nrounds
        order = [arms[mod1(i + r - 1, length(arms))] for i in eachindex(arms)]
        load = load_average()
        res = Dict{String, Any}()
        for arm in order
            res[arm] = run_child(arm, proj[arm], r == 1)
            r == 1 && (values[arm] = res[arm]["values"])
            delete!(res[arm], "values")
        end
        push!(rounds, (; round = r, order, load_average = load, arms = res))
        @printf("round %d (%s) load %s\n", r, join(order, ','), load)
        flush(stdout)
    end
    names = sort(collect(keys(rounds[1].arms["new"]["cells"])))
    med(arm, name) = [rd.arms[arm]["cells"][name]["median_s"] for rd in rounds]
    summary = map(names) do name
        t_new = med("new", name)
        row = Dict{String, Any}(
            "cell" => name, "new_s" => median(t_new), "spread_new" => maximum(t_new) / minimum(t_new) - 1,
            "first_call_new_s" => median([rd.arms["new"]["cells"][name]["first_call_s"] for rd in rounds])
        )
        for ref in filter(!=("new"), arms)
            haskey(rounds[1].arms[ref]["cells"], name) || continue
            t = med(ref, name)
            s = t ./ t_new
            row["$(ref)_s"] = median(t)
            row["spread_$ref"] = maximum(t) / minimum(t) - 1
            row["speedup_vs_$ref"] = (; median = median(s), min = minimum(s), max = maximum(s), per_round = s)
            row["first_call_$(ref)_s"] = median([rd.arms[ref]["cells"][name]["first_call_s"] for rd in rounds])
            row["maxreldiff_vs_$ref"] = maxreldiff(values["new"][name], values[ref][name])
        end
        row
    end
    doc = (;
        schema = "puretaylor-loop-speed-v1", mode = MODE,
        machine = strip(first(Sys.cpu_info()).model), os = string(Sys.KERNEL), arch = string(Sys.ARCH),
        julia_version = string(VERSION), chairmarks_version = string(pkgversion(Chairmarks)),
        commit, reference_commit = get(ENV, "PURETAYLOR_LOOP_REF_COMMIT", "unrecorded"),
        versions = Dict(arm => rounds[1].arms[arm]["version"] for arm in arms),
        threads = 1, samples_per_cell = SAMPLES, sample_seconds = SAMPLE_SECONDS,
        speedup = "reference time / new time per round, each the median of the child's samples; above 1 means new is faster",
        order = "one child process per arm; the arm order rotates by one from round to round",
        maxreldiff = "largest |new - ref| / max(|ref|, eps·max|ref|) over the entries of the cell's values, recorded in round 1",
        summary, rounds,
    )
    # Written compactly: the raw samples make a record of megabytes.
    open(io -> (JSON.json(io, doc); println(io)), out, "w")
    for row in summary
        line = @sprintf("%-22s new %10.3f µs", row["cell"], 1.0e6 * row["new_s"])
        for ref in filter(!=("new"), arms)
            haskey(row, "speedup_vs_$ref") || continue
            s = row["speedup_vs_$ref"]
            line *= @sprintf("  %s %10.3f µs ×%.3f [%.3f–%.3f] Δ%.1e", ref, 1.0e6 * row["$(ref)_s"], s.median, s.min, s.max, row["maxreldiff_vs_$ref"])
        end
        println(line)
    end
    println("results written to ", out)
    return
end

if !isempty(ARGS) && ARGS[1] == "--child"
    child_main(ARGS[2], length(ARGS) >= 3 && ARGS[3] == "values")
else
    driver_main()
end
