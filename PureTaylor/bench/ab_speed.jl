# Interleaved A/B timing of two properties of PureTaylor, each against a reference arm that computes
# the same result without the property.
#
#   julia --project=PureTaylor/bench PureTaylor/bench/ab_speed.jl
#
# Comparisons (speed-up = reference time / PureTaylor time, above 1 means the first arm is faster):
#
#   masked product   `x * y` of two seeds in 5 variables at order 2. Arm "masked": the seeds as
#                    `variable` returns them (3 coefficients each, 6 in the product). Reference
#                    "full": the same two values converted to the type that stores all 21
#                    coefficients. Both are read from a `Ref` and multiplied once per evaluation.
#   point loop       the second derivative of k(x) = exp(x²)·log(x)/(1 + x) at 1000 points of
#                    [0.5, 2], by a loop that evaluates k on an order-2 Taylor number at each point.
#                    Arm "fast": k written with `fast_exp` and `fast_log`. Reference "base": k
#                    written with Base's `exp` and `log`.
#
# The method is that of PureAtomistic/bench/ab_analysis.jl. Each arm runs in its own child process
# with one thread; a round runs the four arms one after the other, and the arm order rotates by one
# from attempt to attempt, so that a steady drift of the machine does not favor one arm. A child
# warms up, then takes SAMPLES Chairmarks samples of a fixed number of evaluations each and reports
# all of them (seconds per evaluation); the time of an arm in a round is their median. The speed-up
# of a round is the reference's median over the arm's median, and the reported speed-up is the median
# over the kept rounds.
#
# A round is discarded, and measured again, when swap usage grew while it ran (macOS, where
# `sysctl` reports it), or when a fixed scalar calibration loop (independent of PureTaylor) shows
# the children ran at different speeds: by more than 1 % between two children's medians, or by more
# than 3 % within one child.
#
#   PURETAYLOR_AB_ROUNDS  kept rounds to collect (default 7)
#   PURETAYLOR_AB_OUT     JSON output path (default: a new file under the system temp directory,
#                         whose path is printed; pass PureTaylor/bench/results/... to keep a record)
using Chairmarks, JSON, Printf, PureTaylor, Statistics

const SAMPLES = 100
const WARMUP_EVALS = 1000
# Evaluations per sample: the same for both arms of a comparison, and enough that a sample lasts
# tens of microseconds or more.
const PRODUCT_EVALS, LOOP_EVALS = 100_000, 100
const MAX_DISCARDS = 20
const CAL_REPEATS = 30
const CAL_WITHIN_TOLERANCE, CAL_ROUND_TOLERANCE = 0.03, 0.01
const NPOINTS = 1000
# (comparison, arm, reference arm)
const COMPARISONS = (("masked product", "masked", "full"), ("point loop", "fast", "base"))
const ARMS = ("masked", "full", "fast", "base")

swap_used_mb() = Sys.isapple() ?
    parse(Float64, match(r"used = ([0-9.]+)M", read(`sysctl -n vm.swapusage`, String))[1]) : 0.0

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

mul(a, b) = a[] * b[]

kern_fast(x) = fast_exp(x * x) * fast_log(x) / (1 + x)
kern_base(x) = exp(x * x) * log(x) / (1 + x)

# The second derivative of `k` at each point of `xs`.
function second_derivatives!(out, xs, k::F) where {F}
    for i in eachindex(out, xs)
        t = @inline k(variable(Val(1), Val(2), Val(1), xs[i]))
        out[i] = 2 * t.c[3]
    end
    return out
end

# The seeds of the masked product, and the same values in the full-mask type.
function product_operands(arm)
    x = variable(Val(5), Val(2), Val(1), 1.3)
    y = variable(Val(5), Val(2), Val(2), 0.7)
    arm == "masked" && return Ref(x), Ref(y)
    Full = Taylor{5, 2, 31, Float64, 21}
    return Ref(convert(Full, x)), Ref(convert(Full, y))
end

function measure(f::F, evals) where {F}
    for _ in 1:WARMUP_EVALS
        f()
    end
    cal0 = calibrate()
    b = @be f() evals = evals samples = SAMPLES seconds = 600
    cal1 = calibrate()
    return [s.time for s in b.samples], Int(first(b.samples).evals), cal0, cal1
end

function child_main(arm)
    Threads.nthreads() == 1 || error("expected 1 thread")
    if arm in ("masked", "full")
        a, b = product_operands(arm)
        times, evals, cal0, cal1 = measure(() -> mul(a, b), PRODUCT_EVALS)
    else
        xs = collect(range(0.5, 2.0; length = NPOINTS))
        out = similar(xs)
        k = arm == "fast" ? kern_fast : kern_base
        times, evals, cal0, cal1 = measure(() -> second_derivatives!(out, xs, k), LOOP_EVALS)
    end
    println("RESULT\t", arm, "\t", evals, "\t", cal0, "\t", cal1, "\t", join(times, ','))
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

function run_child(arm)
    cmd = `$(Base.julia_cmd()) -t 1 --startup-file=no --project=$(Base.active_project()) $(@__FILE__) --child $arm`
    for line in split(read(cmd, String), '\n')
        f = split(line, '\t')
        f[1] == "RESULT" || continue
        f[2] == arm || error("the child for ", arm, " reported ", f[2])
        samples_s = parse.(Float64, split(f[6], ','))
        return (;
            evals = parse(Int, f[3]), calibration_s = [parse(Float64, f[4]), parse(Float64, f[5])],
            median_s = median(samples_s), samples_s,
        )
    end
    error("the child for ", arm, " reported no result")
end

function discard_reason(r, sw0, sw1)
    sw1 > sw0 + 1 && return "swap usage grew during the round"
    for arm in ARMS
        c = r[arm].calibration_s
        spread = maximum(c) / minimum(c) - 1
        spread > CAL_WITHIN_TOLERANCE && return @sprintf("calibration varied by %.1f%% within the %s child", 100 * spread, arm)
    end
    m = [median(r[arm].calibration_s) for arm in ARMS]
    d = maximum(m) / minimum(m) - 1
    d > CAL_ROUND_TOLERANCE && return @sprintf("calibration medians differ by %.1f%% between two children", 100 * d)
    return nothing
end

speedups(round) = Dict(c => round.arms[ref].median_s / round.arms[arm].median_s for (c, arm, ref) in COMPARISONS)

function driver_main()
    root = git(@__DIR__, "rev-parse", "--show-toplevel")
    nrounds = parse(Int, get(ENV, "PURETAYLOR_AB_ROUNDS", "7"))
    out = get(ENV, "PURETAYLOR_AB_OUT", tempname() * "_ab_speed.json")
    commit = commit_label(root)
    println("commit ", commit)
    # Untimed round first: it pays the compilation of every arm once.
    foreach(run_child, ARMS)
    kept, discarded = Any[], Any[]
    sw_first = swap_used_mb()
    attempt = 0
    while length(kept) < nrounds
        attempt += 1
        order = [ARMS[mod1(i + attempt - 1, length(ARMS))] for i in eachindex(ARMS)]
        sw0 = swap_used_mb()
        arms = Dict(arm => run_child(arm) for arm in order)
        sw1 = swap_used_mb()
        round = (; attempt, order, swap_before_mb = sw0, swap_after_mb = sw1, arms)
        reason = discard_reason(arms, sw0, sw1)
        if reason !== nothing
            println("round discarded: ", reason)
            push!(discarded, merge(round, (; reason)))
            length(discarded) >= MAX_DISCARDS && error(length(discarded), " discards: the machine is too busy")
            continue
        end
        push!(kept, round)
        s = speedups(round)
        @printf("round %d (%s)  %s\n", length(kept), join(order, ','), join((@sprintf("%s %.3f", c, s[c]) for (c, _, _) in COMPARISONS), "  "))
    end
    comparisons = map(COMPARISONS) do (c, arm, ref)
        s = [speedups(r)[c] for r in kept]
        (;
            comparison = c, arm, reference = ref, speedup_per_round = s,
            median = median(s), min = minimum(s), max = maximum(s),
            arm_s = [r.arms[arm].median_s for r in kept], reference_s = [r.arms[ref].median_s for r in kept],
        )
    end
    doc = (;
        schema = "puretaylor-ab-speed-v1",
        machine = strip(first(Sys.cpu_info()).model), os = string(Sys.KERNEL), arch = string(Sys.ARCH),
        julia_version = string(VERSION),
        chairmarks_version = string(pkgversion(Chairmarks)),
        puretaylor_version = string(pkgversion(PureTaylor)), commit,
        workloads = (;
            var"masked product" = "x * y of two seeds in 5 variables at order 2, Float64, read from Refs: 3-coefficient seeds (masked) against the same values in Taylor{5,2,31,Float64,21} (full)",
            var"point loop" = "second derivative of exp(x^2)*log(x)/(1 + x) at $NPOINTS points of [0.5, 2] through an order-2 Taylor number per point, Float64: fast_exp and fast_log (fast) against Base's exp and log (base)",
        ),
        threads = 1, samples = SAMPLES, warmup_evaluations = WARMUP_EVALS,
        speedup = "reference time / arm time per round, each the median of the child's samples; above 1 means the arm is faster than its reference",
        order = "one child process per arm; the arm order rotates by one from attempt to attempt",
        calibration = "seconds of a fixed scalar loop before and after each measurement; rounds are discarded when two children's medians differ by more than $(100 * CAL_ROUND_TOLERANCE)% or one child varies by more than $(100 * CAL_WITHIN_TOLERANCE)%",
        swap_first_start_mb = sw_first, swap_last_end_mb = swap_used_mb(),
        comparisons, rounds = kept, discarded_rounds = discarded,
    )
    open(io -> (JSON.json(io, doc; pretty = true); println(io)), out, "w")
    for c in comparisons
        @printf("%-16s %s against %s: speed-up median %.3f  min %.3f  max %.3f\n", c.comparison, c.arm, c.reference, c.median, c.min, c.max)
    end
    @printf("%d rounds kept, %d discarded\n", length(kept), length(discarded))
    println("results written to ", out)
    return
end

if !isempty(ARGS) && ARGS[1] == "--child"
    child_main(ARGS[2])
else
    driver_main()
end
