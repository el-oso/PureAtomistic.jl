# Helpers shared by the benchmark scripts of this directory: the cases, the core-Hamiltonian
# guess, timing (Chairmarks), the run metadata, child processes, and JSON lines out and in. Each
# script is run with `--project=QuantumEngine/bench` (`libcint_gate.jl`'s libcint arm with
# `--project=QuantumEngine/bench/libcint`); both environments hold QuantumEngine and Chairmarks.

using QuantumEngine
using QuantumEngine.IO: read_xyz, parse_json_value, JSONValue, JSONNull, JSONBool, JSONInt, JSONBigInt,
    JSONFloat, JSONString, JSONArray, JSONObject
using QuantumEngine.Integrals: OneElectronWorkspace, overlap!, kinetic!, nuclear_attraction!, schwarz_bounds, eri_shell_quartet!
using QuantumEngine.Basis: ncart
using LinearAlgebra: BLAS, Symmetric, eigen
using Chairmarks: @be

const BENCH_DIR = @__DIR__
const CASES_DIR = joinpath(BENCH_DIR, "oracle_cases")
const RESULTS_DIR = joinpath(BENCH_DIR, "results")
const PROJECT_DIR = dirname(BENCH_DIR)

# The guess gap below which the occupied count is ambiguous (two arms could pick different P).
const GAP_MIN = 1.0e-6

"""
    case_path(case) -> String

The geometry file `bench/oracle_cases/<case>.xyz` (Å), the one geometry source of every arm.
"""
case_path(case::AbstractString) = joinpath(CASES_DIR, case * ".xyz")

"""
    case_molecule(case) -> Molecule

The molecule of `case_path(case)`, read with `read_xyz` (Å converted to bohr).
"""
function case_molecule(case::AbstractString)
    path = case_path(case)
    return Molecule(only(open(io -> read_xyz(io; source = path), path)).atoms)
end

"""
    core_guess(bs, mol, nocc) -> (; P, Cocc, S, H, gap)

The core-Hamiltonian guess of `bs` on `mol`: the generalized eigenvectors `C` of
`eigen(Symmetric(H), Symmetric(S))` with `H = T + V`, `Cocc` the first `nocc` columns,
`P = 2 Cocc Coccᵀ` and the gap `ε[nocc + 1] − ε[nocc]`.
"""
function core_guess(bs, mol, nocc::Int)
    ws = OneElectronWorkspace(bs)
    S = overlap!(Matrix{Float64}(undef, bs.nao, bs.nao), bs, ws)
    H = kinetic!(Matrix{Float64}(undef, bs.nao, bs.nao), bs, ws)
    V = nuclear_attraction!(Matrix{Float64}(undef, bs.nao, bs.nao), bs, mol, ws)
    H .+= V
    F = eigen(Symmetric(H), Symmetric(S))
    1 <= nocc < bs.nao || throw(ArgumentError("bench: nocc = $nocc needs 1 ≤ nocc < nao = $(bs.nao)"))
    Cocc = F.vectors[:, 1:nocc]
    P = 2 .* (Cocc * Cocc')
    return (; P, Cocc, C = F.vectors, S, H, gap = F.values[nocc + 1] - F.values[nocc])
end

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
    json_lines(cmd) -> Vector{Dict{String,Any}}

Run `cmd` (stderr passed through), and parse every stdout line that starts with `{` as a JSON
object. Throws if the process fails, with the command, its exit code and the names of the variables that `cmd` sets
differently from this process. Their values and the rest of the environment can hold secrets, and the errors of `read` and
`run` would show them.
"""
function json_lines(cmd::Cmd)
    env = Dict(split.(something(cmd.env, ["$k=$v" for (k, v) in ENV]), '='; limit = 2))
    changed = [k => get(env, k, nothing) for k in union(keys(env), keys(ENV)) if get(env, k, nothing) != get(ENV, k, nothing)]
    out = IOBuffer()
    # Without `env` in the command, an error about starting it does not show the environment either.
    process = withenv(() -> run(pipeline(ignorestatus(Cmd(cmd; env = nothing)); stdout = out)), changed...)
    success(process) ||
        error("bench: exit code $(process.exitcode), signal $(process.termsignal) from $(Cmd(cmd.exec)); variables set: $(join(first.(changed), ", "))")
    return [to_julia(parse_json_value(l)) for l in split(String(take!(out)), '\n') if startswith(l, '{')]
end

"""
    to_julia(v::JSONValue)

`v` as `Nothing`, `Bool`, `Int`, `Float64`, `String`, `Vector{Any}` or `Dict{String,Any}`.
"""
function to_julia(v::JSONValue)
    k = v.kind
    k == JSONNull && return nothing
    k == JSONBool && return v.int == 1
    k == JSONInt && return v.int
    (k == JSONFloat || k == JSONBigInt) && return v.num
    k == JSONString && return v.str
    k == JSONArray && return Any[to_julia(x) for x in v.items]
    return Dict{String, Any}(key => to_julia(x) for (key, x) in zip(v.keys, v.items))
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

"""
    eri_quartets(eng, cut) -> (quartets, bufs)

The unique shell quartets `a ≥ b`, `c ≤ a`, `d ≤ (c == a ? b : c)` of the engine's basis set with
`Q_ab Q_cd ≥ cut` (`schwarz_bounds`; `cut = -Inf` keeps every quartet), in that loop order, each
with a block buffer of its shape (one buffer per shape, shared by the quartets of that shape).
"""
function eri_quartets(eng, cut::Real)
    Q = schwarz_bounds(eng)
    shells = eng.basis.shells
    shapes = Dict{NTuple{4, Int}, Array{Float64, 4}}()
    quartets = NTuple{4, Int}[]
    bufs = Array{Float64, 4}[]
    for a in eachindex(shells), b in 1:a, c in 1:a, d in 1:(c == a ? b : c)
        Q[a, b] * Q[c, d] >= cut || continue
        dims = map(s -> ncart(shells[s].l), (a, b, c, d))
        push!(quartets, (a, b, c, d))
        push!(bufs, get!(() -> zeros(dims), shapes, dims))
    end
    return quartets, bufs
end

"""
    eri_sweep!(bufs, quartets, ws, eng) -> nothing

`eri_shell_quartet!` on every quartet of `eri_quartets`, each into its buffer.
"""
function eri_sweep!(bufs, quartets, ws, eng)
    for q in eachindex(quartets, bufs)
        a, b, c, d = quartets[q]
        eri_shell_quartet!(bufs[q], ws, eng, a, b, c, d)
    end
    return nothing
end
