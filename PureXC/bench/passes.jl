# Probes of PureXC's array layer, run by `libxc_speed.jl` in a child process of their own, outside
# the interleaved rounds, so that they add no work to the timed arms.
#
# Per-pass split: on the points of a cell, each pass of `xc_evaluate!` is timed alone, in ns per
# point and as a share of the full call (timed in the same child). The passes are PASSES: the
# validation pass, the raise test (where the functional has one) and the point loop. A pass whose
# function PureXC does not define is reported "absent"; the point loop is required, and the probe
# throws when PureXC does not define it or a function the raise test is reached through. The point
# loop includes the raise test where that runs as a loop of its own before it ("own pass"); where the
# test runs inside the point loop, `xc_evaluate!` calls the raise-test pass only after a point raised
# ("in the loop") or not at all ("flagged in the loop"), and its time is that of a loop the call does
# not make on points where no seed is raised. The sum of the validation pass and the point loop is compared with the full call;
# the rest is the checks of axes, outputs and overlap.
#
# Vector width: the optimized LLVM IR of the point loop (`_evaluate_points!` on the cell's argument
# types) is read, and the widest floating-point vector type of its vectorized loop bodies (blocks
# labeled "vector.body", with a number where there are several) is recorded, together with the
# widest vector type that a floating-point arithmetic instruction produces there (the lanes the loop
# computes in). A loop with no vectorized body is "scalar". The host is described by Julia's CPU
# name, the highest instruction set level of its family that the CPU supports, and the
# `--cpu-target` Julia runs with (`Base.JLOptions().cpu_target`, "native" when none is given).
using InteractiveUtils

const PASSES = (
    (; pass = "validation", name = :_validate, required = false),
    (; pass = "raise test", name = :_any_raised, required = false),
    (; pass = "point loop", name = :_evaluate_points!, required = true),
)
# The functions through which the probe forms the raise test's arguments as `_evaluate_points!` does.
const RAISE_HELPERS = (:_loop_functional, :_tested_functionals, :_any_flagged, :_any_test_in_loop)

function internal_function(PX, name)
    isdefined(PX, name) || error("the per-pass probe needs ", PX, ".", name, ", which is not defined")
    return getfield(PX, name)
end

# Which of PASSES PureXC defines; a required one it does not define throws.
function pass_functions(PX)
    return map(PASSES) do p
        p.required && return p.pass => internal_function(PX, p.name)
        return p.pass => (isdefined(PX, p.name) ? getfield(PX, p.name) : nothing)
    end
end

# The functionals tested for a raised seed and where `_evaluate_points!` tests them.
function raise_test(PX, f, k, x)
    R, fe = internal_function(PX, :_loop_functional)(f, k, x...)
    fs = internal_function(PX, :_tested_functionals)(fe, k, x...)
    fs isa Tuple{} && return fs, "none"
    internal_function(PX, :_any_flagged)(fs) && return fs, "flagged in the loop"
    internal_function(PX, :_any_test_in_loop)(fs, k) && return fs, "in the loop"
    return fs, "own pass"
end

# Seconds per call of each of `runs` (label => function), timed in PASS_ROUNDS interleaved rounds:
# after WARMUP_EVALS warm-up calls of each, every round times one call of each in turn (one
# one-evaluation Chairmarks sample), and the order rotates by one from round to round, so that a
# change of the core's speed during the probe reaches every run alike. Returns label => the
# seconds of each round.
function interleaved_times(runs::Vector{<:Pair})
    for (_, run) in runs, _ in 1:WARMUP_EVALS
        run()
    end
    t = Dict(label => Float64[] for (label, _) in runs)
    for r in 1:PASS_ROUNDS, (label, run) in circshift(runs, r)
        push!(t[label], (@b run() evals = 1 samples = 1 seconds = 600).time)
    end
    return t
end

# The passes of `xc_evaluate!(out, f, k, x...)` timed alone by `timer` (`interleaved_times`), with
# the full call: the median seconds per call of each, "absent" for a pass PureXC does not define and
# "none" for a raise test the functional does not have, the raise test's mode (`raise_test`), and the
# median over the rounds of the ratio of the validation pass and the point loop to the full call.
function pass_times(PX, timer, out, f, k, x)
    fns = Dict(pass_functions(PX))
    runs = Pair{String, Any}["full" => () -> PX.xc_evaluate!(out, f, k, x...)]
    t = Dict{String, Any}()
    v = fns["validation"]
    v === nothing ? (t["validation"] = "absent") : push!(runs, "validation" => () -> v(f, k, x...))
    r = fns["raise test"]
    if r === nothing
        t["raise test"], t["raise test mode"] = "absent", "absent"
    else
        foreach(n -> internal_function(PX, n), RAISE_HELPERS)
        fs, mode = raise_test(PX, f, k, x)
        t["raise test mode"] = mode
        mode == "none" ? (t["raise test"] = "none") : push!(runs, "raise test" => () -> r(fs, k, x...))
    end
    p = fns["point loop"]
    push!(runs, "point loop" => () -> p(out, f, k, x...))
    s = timer(runs)
    for (label, ts) in s
        t[label] = median(ts)
    end
    parts = s["point loop"] .+ (haskey(s, "validation") ? s["validation"] : 0.0)
    t["validation plus loop over full"] = median(parts ./ s["full"])
    return t
end

# The widest floating-point vector type in the vectorized loop bodies of the optimized LLVM IR
# `ir`, and the widest one an arithmetic instruction there produces; "scalar" for both when no
# loop body is vectorized.
function vector_width(ir::AbstractString)
    body = String[]
    inside = false
    for line in split(ir, '\n')
        m = match(r"^([A-Za-z0-9_.$-]+):", line)
        m === nothing || (inside = occursin(r"^vector\.body\d*$", m[1]))
        inside && push!(body, line)
    end
    isempty(body) && return (; widest = "scalar", arithmetic = "scalar")
    bits(t) = parse(Int, t[1]) * Dict("double" => 64, "float" => 32, "half" => 16, "bfloat" => 16)[t[2]]
    widest(ts) = isempty(ts) ? "none" : (t = ts[argmax(map(bits, ts))]; "<$(t[1]) x $(t[2])>")
    vec = r"<(\d+) x (double|float|half|bfloat)>"
    all_types = [m.captures for l in body for m in eachmatch(vec, l)]
    arith = r"= (?:fadd|fsub|fmul|fdiv|fneg|frem)(?: [a-z]+)* (<\d+ x (?:double|float|half|bfloat)>)|= (?:tail )?call(?: [a-z]+)* (<\d+ x (?:double|float|half|bfloat)>) @llvm\.(?:fma|fmuladd|sqrt)\."
    arith_types = Vector{Any}[]
    for l in body, m in eachmatch(arith, l)
        s = something(m[1], m[2])
        push!(arith_types, match(vec, s).captures)
    end
    return (; widest = widest(all_types), arithmetic = widest(arith_types))
end

function optimized_ir(f, types)
    io = IOBuffer()
    code_llvm(io, f, types; optimize = true, debuginfo = :none)
    return String(take!(io))
end

# The vector width of `_evaluate_points!` on the argument types of `xc_evaluate!(out, f, k, x...)`.
point_loop_width(PX, out, f, k, x) = vector_width(optimized_ir(internal_function(PX, :_evaluate_points!), Base.typesof(out, f, k, x...)))

function host_target()
    isa = Base.BinaryPlatforms.CPUID.cpu_isa()
    family = get(Base.BinaryPlatforms.CPUID.ISAs_by_family, string(Sys.ARCH), Pair{String, Any}[])
    levels = [name for (name, level) in family if level <= isa]
    target = Base.JLOptions().cpu_target
    return (;
        cpu_name = Sys.CPU_NAME, isa_level = isempty(levels) ? "unknown" : last(levels),
        cpu_target = target == C_NULL ? "native" : unsafe_string(target),
    )
end
