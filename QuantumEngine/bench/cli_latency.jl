# The time of whole commands of the program `quantum_engine`: the start, and the first calculation of a process.
#
#     julia --project=QuantumEngine/bench QuantumEngine/bench/cli_latency.jl --program <quantum_engine> [--part times|trace|install] [--threads 1,auto]
#
# `--program` is the app that `Pkg.Apps.develop` installs from this checkout, or, with `--executable true`, a compiled program, whose rows
# are the commands alone. This process loads no package of the repository.
#
# - `times`: each command as a new process, 7 Chairmarks samples of one run each after its untimed first run, and one more run under
#   `/usr/bin/time` for the largest resident set. The rows before the commands add one part each: Julia alone, the loading of the package, and
#   `version`, which is the entry.
# - `trace`: the methods that Julia still compiles in a command of each run mode, with their times, and the loading time of each package.
# - `install`: one compilation of QuantumEngine, whose dependencies are compiled already, with its peak memory and the size of its image.
#
# Each part writes `bench/results/cli_latency_<part>_<date>.json`; times are in seconds.

include(joinpath(@__DIR__, "plain.jl"))

using TOML

const SAMPLES = 7
const H2 = "geometry angstrom\nH 0 0 0\nH 0 0 0.74\nend\n"
const H2_DIMER = "geometry angstrom\nH 0 0 0\nH 0 0 0.74\nH 0 0 3\nH 0 0 3.74\nend\n"
const WATER = "geometry angstrom\nO 0 0 0\nH 0.96 0 0\nH -0.24 0.93 0\nend\n"
input(mode, geometry = H2; method = "rhf", more = "") = "run $mode\nbasis sto-3g\nmethod $method\n$more$geometry"
captured_input(case) = TOML.parsefile(joinpath(PROJECT_DIR, "test", "oracle", "references.toml"))["case"][case]["input"]

# The timed commands: name, words and input file.
const COMMANDS = [
    ("version", ["version"], ""),
    ("energy_rhf", ["run", "h2.inp"], input("sp")),
    ("energy_pbe", ["run", "h2.inp"], input("sp"; method = "pbe")),
    ("optimization", ["run", "h2.inp"], input("opt")),
    ("frequencies", ["run", "h2.inp"], input("freq")),
    ("aimext", ["aimext", "h2.inp"], input("sp")),
]
# The other run modes, traced only.
const MODES = [
    ("optfreq", ["run", "a.inp"], input("optfreq")),
    ("aimqb", ["aimqb", "a.inp"], input("sp")),
    ("dynamics", ["md", "a.inp"], input("md"; more = "max_steps 5\n")),
    ("excited_states", ["run", "a.inp"], input("tddft"; more = "tddft_states 1\n")),
    ("spectroscopy", ["run", "a.inp"], input("spectroscopy"; more = "tddft_states 1\n")),
    ("counterpoise", ["run", "a.inp"], input("bsse", H2_DIMER; more = "fragments 0,1;2,3\n")),
    ("oniom_energy", ["run", "a.inp"], input("sp", H2_DIMER; more = "oniom\nhigh pbe\nlow rhf\nmodel_atoms 0 1\nend\n")),
    ("oniom_optimization", ["run", "a.inp"], input("opt", WATER; more = "oniom\nhigh pbe\nlow rhf\nmodel_atoms 0 1\nend\n")),
    ("transition_state", ["run", "a.inp"], captured_input("h3_ts_sto3g")),
    ("band", ["run", "a.inp"], captured_input("h3_neb_sto3g")),
    ("reaction_path", ["run", "a.inp"], captured_input("h3_irc_sto3g") * "\nirc_max_points 2\n"),
]

"""
    layers(program) -> Vector

The rows before the commands: Julia alone, and Julia with `using QuantumEngine`, as the app at `program` starts it (`shell_shim` of Pkg's
`Apps.jl`): the same Julia, flags, depots and project.
"""
function layers(program::AbstractString)
    return [("julia", app_julia(program, "")), ("using", app_julia(program, "using QuantumEngine"))]
end

# The settings `export <name>=<value>` of the app at `program`, a shell script, with its variable `\$depot` filled in.
function app_setting(program::AbstractString, name::AbstractString)
    m = match(Regex("^export $name=(.*)\$", "m"), read(program, String))
    isnothing(m) && error("bench: $program is no Julia app: it sets no $name")
    return replace(m[1], "\$depot" => dirname(dirname(realpath(program))), '"' => "", '\'' => "")
end

function app_julia(program::AbstractString, code::AbstractString; flags = String[], load_path = app_setting(program, "JULIA_LOAD_PATH"))
    exe = match(r"^ +julia_cmd=(/.*)$"m, read(program, String))[1]
    return threads -> addenv(
        `$exe --startup-file=no --threads=$threads $flags -e $code`,
        "JULIA_DEPOT_PATH" => app_setting(program, "JULIA_DEPOT_PATH"), "JULIA_LOAD_PATH" => load_path,
    )
end

# The command `words` of `program`; `flags` are options of Julia, which only the app takes.
function command(program::AbstractString, executable::Bool, words::Vector{String}, threads::AbstractString; flags = String[])
    executable && return addenv(`$program $words`, "JULIA_NUM_THREADS" => threads)
    return `$program --threads=$threads $flags -- $words`
end

quiet(cmd) = pipeline(cmd; stdout = devnull, stderr = devnull)

# The largest resident set of one run of `cmd`, in bytes, as `/usr/bin/time` reports it.
function peak_bytes(cmd::Cmd)
    err = IOBuffer()
    timed = Cmd(`/usr/bin/time $(Sys.isapple() ? "-l" : "-v") $(cmd.exec)`; env = cmd.env, dir = cmd.dir)
    run(pipeline(timed; stdout = devnull, stderr = err))
    text = String(take!(err))
    m = match(Sys.isapple() ? r"(\d+)\s+maximum resident set size" : r"Maximum resident set size \(kbytes\): (\d+)", text)
    return parse(Int, m[1]) * (Sys.isapple() ? 1 : 1024)
end

# One row: `cmd` in the directory `dir`. The energy of the log, when there is one, shows what was computed.
function time_row(name::AbstractString, cmd::Cmd, threads::AbstractString, dir::AbstractString)
    cmd = Cmd(cmd; dir)
    b = @be run(quiet($cmd)) evals = 1 samples = SAMPLES seconds = Inf
    length(b.samples) == SAMPLES || error("bench: Chairmarks took $(length(b.samples)) samples, not $SAMPLES")
    samples_s = [s.time for s in b.samples]
    log = joinpath(dir, "h2.log")
    energies = isfile(log) ? [m[1] for m in eachmatch(r"^  Total Energy:\s+(\S+) Hartree"m, read(log, String))] : SubString{String}[]
    row = (; name, threads, median_s = sort(samples_s)[(SAMPLES + 1) ÷ 2], samples_s, peak_bytes = peak_bytes(cmd), energy = isempty(energies) ? nothing : last(energies))
    println(json_line(row))
    flush(stdout)
    return row
end

function times(program, executable, threads)
    rows = []
    for t in threads
        executable || append!(rows, [time_row(name, cmd(t), t, mktempdir()) for (name, cmd) in layers(program)])
        for (name, words, text) in COMMANDS
            dir = mktempdir()
            isempty(text) || write(joinpath(dir, "h2.inp"), text)
            push!(rows, time_row(name, command(program, executable, words, t), t, dir))
        end
    end
    return rows
end

"""
    compiled(file) -> Vector

The methods in the file that `--trace-compile` with `--trace-compile-timing` wrote, one `#= <ms> ms =# precompile(...)` a line.
"""
function compiled(file::AbstractString)
    isfile(file) || return []
    lines = filter(contains("precompile("), readlines(file))
    return map(lines) do line
        m = match(r"^#=\s*([0-9.]+)\s*ms\s*=#\s*(.*)$", line)
        isnothing(m) && error("bench: no compile time in the line `$line`")
        (method = String(m[2]), ms = parse(Float64, m[1]))
    end
end

function trace(program)
    rows = map([COMMANDS; MODES]) do (name, words, text)
        dir = mktempdir()
        isempty(text) || write(joinpath(dir, last(words)), text)
        file = joinpath(dir, "trace.jl")
        run(quiet(Cmd(command(program, false, words, "1"; flags = ["--trace-compile=$file", "--trace-compile-timing"]); dir)))
        methods = compiled(file)
        row = (; name, count = length(methods), sum_ms = sum(m -> m.ms, methods; init = 0.0), methods)
        println(json_line((; row.name, row.count, row.sum_ms)))
        row
    end
    # `@time_imports` is in InteractiveUtils, which the project of the app does not name.
    code = "using InteractiveUtils: @time_imports; @time_imports using QuantumEngine"
    out = IOBuffer()
    run(pipeline(app_julia(program, code; load_path = app_setting(program, "JULIA_LOAD_PATH") * ":@stdlib")("1"); stdout = out, stderr = out))
    imports = [(package = String(m[2]), ms = parse(Float64, m[1])) for m in eachmatch(r"^\s*([0-9.]+) ms\s+(\S+)"m, String(take!(out)))]
    isempty(imports) && error("bench: @time_imports printed no package")
    return (; rows, imports)
end

function install(program)
    out = tempname()
    code = """
    pkg = Base.identify_package("QuantumEngine")
    s = @elapsed files = Base.compilecache(pkg)
    write($(repr(out)), string(s, " ", filesize(files[2])))
    """
    peak = peak_bytes(app_julia(program, code)("1"))
    s, bytes = split(read(out, String))
    return (; compile_s = parse(Float64, s), image_bytes = parse(Int, bytes), peak_bytes = peak)
end

function main(args)
    program = abspath(getopt(args, "program", nothing))
    executable = parse(Bool, getopt(args, "executable", "false"))
    part = getopt(args, "part", "times")
    executable && part != "times" && throw(ArgumentError("bench: only the times of a compiled program are measured"))
    # The record names the commit of this checkout, so the app has to run its code.
    executable || realpath(app_setting(program, "JULIA_LOAD_PATH")) == realpath(PROJECT_DIR) || error("bench: $program does not run the code of this checkout")
    threads = String.(split(getopt(args, "threads", "1,auto"), ','))
    load = collect(Sys.loadavg())
    result = part == "times" ? times(program, executable, threads) : part == "trace" ? trace(program) : part == "install" ? install(program) :
        throw(ArgumentError("bench: --part is times, trace or install, got $part"))
    meta = run_meta()
    name = executable ? "cli_latency_executable" : "cli_latency_$part"
    path = write_results(name, (; meta.julia, meta.cpu, cpu_threads = Sys.CPU_THREADS, meta.commit, samples = part == "times" ? SAMPLES : 1, load_before = load, load_after = collect(Sys.loadavg()), result))
    println(path)
    return nothing
end

abspath(PROGRAM_FILE) == (@__FILE__) && main(ARGS)
