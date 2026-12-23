# The helpers of the benchmark scripts that load no package of this repository: timing (Chairmarks), the run metadata, child
# processes, and JSON out. `common.jl` includes this file; a script that measures how the package loads includes it alone.

using LinearAlgebra: BLAS
using Chairmarks: @be

const BENCH_DIR = @__DIR__
const RESULTS_DIR = joinpath(BENCH_DIR, "results")
const PROJECT_DIR = dirname(BENCH_DIR)

"""
    sorted_median(v) -> eltype(v)

The median of the sorted vector `v` (the mean of the two middle values for an even length).
"""
function sorted_median(v::AbstractVector{<:Integer})
    n = length(v)
    n >= 1 || throw(ArgumentError("bench: median of an empty vector"))
    h = firstindex(v) + n ÷ 2
    return isodd(n) ? v[h] : (v[h - 1] + v[h]) ÷ 2
end

"""
    pooled_median(lines) -> Int

The median of the per-call times (`samples_ns`) of every JSON line in `lines`, pooled.
"""
pooled_median(lines) = sorted_median(sort!(reduce(vcat, (Int.(l["samples_ns"]) for l in lines))))

# The per-call times of the last `time_calls`, in call order.
const LAST_SAMPLES = Int[]

# A kernel whose call takes longer than this (ns) after its compiling first call has one sample.
const SLOW_NS = 2_000_000_000

"""
    time_calls(f, reps) -> (min_ns, median_ns)

A first call of `f()`, which in a cold process includes compilation. If it took more than `SLOW_NS`, a
second call is timed; if that also took more than `SLOW_NS` it is the kernel's only sample, otherwise the
kernel is not slow and the first call was compilation. Then Chairmarks' `@be` with one evaluation per
sample: a warm-up call, then `reps` calls each timed alone. The per-call times, in call order, are left in
`LAST_SAMPLES`.
"""
function time_calls(f, reps::Int)
    reps >= 1 || throw(ArgumentError("bench: reps must be ≥ 1, got $reps"))
    t = time_ns()
    f()
    if time_ns() - t > SLOW_NS
        t = time_ns()
        f()
        time_ns() - t > SLOW_NS && return single_sample(Int(time_ns() - t))
    end
    b = @be f() evals = 1 samples = reps seconds = Inf
    return chairmarks_samples(b, reps)
end

"""
    time_calls(setup, f, reps) -> (min_ns, median_ns)

As `time_calls(f, reps)`, with `setup()` run untimed before each call and its result passed to
`f`, for a call that changes the state it starts from (Criterion's `iter_batched`).
"""
function time_calls(setup, f, reps::Int)
    reps >= 1 || throw(ArgumentError("bench: reps must be ≥ 1, got $reps"))
    x = setup()
    t = time_ns()
    f(x)
    if time_ns() - t > SLOW_NS
        x = setup()
        t = time_ns()
        f(x)
        time_ns() - t > SLOW_NS && return single_sample(Int(time_ns() - t))
    end
    b = @be setup() f evals = 1 samples = reps seconds = Inf
    return chairmarks_samples(b, reps)
end

function single_sample(ns::Int)
    push!(empty!(LAST_SAMPLES), ns)
    return ns, ns
end

function chairmarks_samples(b, reps::Int)
    length(b.samples) == reps || error("bench: Chairmarks took $(length(b.samples)) samples, not $reps")
    ns = [round(Int, s.time * 1.0e9) for s in b.samples]
    copy!(LAST_SAMPLES, ns)
    sort!(ns)
    return first(ns), sorted_median(ns)
end

"""
    qe_commit() -> String

The QuantumEngine commit the run measures: `QUANTUMENGINE_COMMIT` when set (a mirror without
`.git`), else `git rev-parse HEAD` of the repository. Throws when neither is available.
"""
function qe_commit()
    c = get(ENV, "QUANTUMENGINE_COMMIT", "")
    isempty(c) || return c
    try
        return readchomp(`git -C $PROJECT_DIR rev-parse HEAD`)
    catch
        error("bench: set QUANTUMENGINE_COMMIT; $PROJECT_DIR is not in a git checkout")
    end
end

"""
    blas_backend() -> String

The libraries `LinearAlgebra.BLAS.get_config()` has loaded, by file name.
"""
blas_backend() = join((basename(l.libname) for l in BLAS.get_config().loaded_libs), ",")

"""
    run_meta() -> NamedTuple

Julia version, CPU model string, thread counts, BLAS backend and commit of this process. No host
name is recorded.
"""
run_meta() = (
    julia = string(VERSION), cpu = Sys.cpu_info()[1].model, julia_threads = Threads.nthreads(),
    blas_threads = BLAS.get_num_threads(), blas = blas_backend(),
    check_bounds = check_bounds_label(), commit = qe_commit(),
)

"""
    check_bounds_label() -> String

`"yes"`, `"no"` or `"default"`: this process's `--check-bounds` setting.
"""
function check_bounds_label()
    cb = Base.JLOptions().check_bounds
    return cb == 1 ? "yes" : cb == 2 ? "no" : "default"
end

"""
    today() -> String

The date, `yyyy-mm-dd`, for result file names.
"""
today() = Libc.strftime("%Y-%m-%d", time())

"""
    julia_cmd(project, threads; check_bounds = "default") -> Cmd

The command that starts a child Julia on `project` with `-t threads,0 --gcthreads=1,0`, no
startup file, and `--check-bounds=<check_bounds>` unless it is `"default"`.
"""
function julia_cmd(project::AbstractString, threads::Int; check_bounds::AbstractString = "default")
    exe = joinpath(Sys.BINDIR, Base.julia_exename())
    cb = check_bounds == "default" ? String[] :
        check_bounds in ("yes", "no") ? ["--check-bounds=$check_bounds"] :
        throw(ArgumentError("bench: check_bounds is default, yes or no, got $check_bounds"))
    return `$exe --startup-file=no --project=$project -t $threads,0 --gcthreads=1,0 $cb`
end

"""
    write_json(io, x)

`x` as JSON: a `NamedTuple` or `AbstractDict` as an object (a `NamedTuple` keeps its order), an
`AbstractVector` or `Tuple` as an array, strings, finite numbers, booleans and `nothing`.
"""
function write_json(io::Base.IO, x::NamedTuple)
    print(io, '{')
    for (i, k) in enumerate(keys(x))
        i > 1 && print(io, ", ")
        write_json(io, string(k))
        print(io, ": ")
        write_json(io, x[k])
    end
    return print(io, '}')
end
function write_json(io::Base.IO, x::AbstractDict)
    print(io, '{')
    for (i, k) in enumerate(sort!(collect(keys(x))))
        i > 1 && print(io, ", ")
        write_json(io, string(k))
        print(io, ": ")
        write_json(io, x[k])
    end
    return print(io, '}')
end
function write_json(io::Base.IO, x::Union{AbstractVector, Tuple})
    print(io, '[')
    for (i, v) in enumerate(x)
        i > 1 && print(io, ", ")
        write_json(io, v)
    end
    return print(io, ']')
end
function write_json(io::Base.IO, s::AbstractString)
    print(io, '"')
    for c in s
        if c == '"' || c == '\\'
            print(io, '\\', c)
        elseif c < ' '
            print(io, "\\u", string(UInt16(c); base = 16, pad = 4))
        else
            print(io, c)
        end
    end
    return print(io, '"')
end
write_json(io::Base.IO, x::Symbol) = write_json(io, string(x))
write_json(io::Base.IO, x::Bool) = print(io, x ? "true" : "false")
write_json(io::Base.IO, ::Nothing) = print(io, "null")
write_json(io::Base.IO, x::Integer) = print(io, x)
function write_json(io::Base.IO, x::AbstractFloat)
    isfinite(x) || throw(ArgumentError("bench: JSON has no $x"))
    return print(io, repr(Float64(x)))
end

"""
    json_line(x) -> String

`x` as one line of JSON.
"""
json_line(x) = sprint(write_json, x)

"""
    write_results(name, x) -> String

Write `x` as JSON to `bench/results/<name>_<date>.json` and return the path.
"""
function write_results(name::AbstractString, x)
    mkpath(RESULTS_DIR)
    path = joinpath(RESULTS_DIR, "$(name)_$(today()).json")
    open(io -> (write_json(io, x); println(io)), path, "w")
    return path
end

"""
    getopt(args, key, default) -> String

The value after `--key` in `args`, or `default` (`nothing` makes the option required).
"""
function getopt(args::AbstractVector{<:AbstractString}, key::AbstractString, default)
    i = findfirst(==("--" * key), args)
    if i === nothing
        default === nothing && throw(ArgumentError("bench: --$key is required"))
        return default
    end
    i < lastindex(args) || throw(ArgumentError("bench: --$key needs a value"))
    return String(args[i + 1])
end
