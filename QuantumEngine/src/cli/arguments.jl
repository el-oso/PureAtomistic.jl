# The words of the command line: the table of the options, the reader and the help text made from the table.

# An option: its name without the dashes, its letter (or ""), the name of its value (or "" for a switch), the commands that
# take it, and its help line. An option with a `section` is refused: `help` then says why, and `usage` leaves it out.
struct _Option
    name::String
    letter::String
    value::String
    commands::Vector{Symbol}
    help::String
    section::String
end

const _RUNS = [:run, :md]
const _REPORTS = [:aimext, :aimint, :aimqb]
const _ALL = [_RUNS; _REPORTS]

const _OPTIONS = [
    _Option("method", "m", "NAME", _RUNS, "the method", ""),
    _Option("basis", "b", "NAME", _RUNS, "the basis set", ""),
    _Option("aux-basis", "", "NAME", _RUNS, "the auxiliary basis set; density fitting of J is switched on", ""),
    _Option("mode", "M", "MODE", [:run], "the run mode", ""),
    _Option("max-iter", "", "N", _RUNS, "the largest number of SCF iterations", ""),
    _Option("convergence", "c", "X", _RUNS, "the convergence threshold of the SCF", ""),
    _Option("dispersion", "", "", _RUNS, "add the D3 dispersion correction", ""),
    _Option("vdw-kernel", "", "NAME", _RUNS, "the van der Waals correction", ""),
    _Option("hubbard", "", "LIST", _RUNS, "Hubbard U in eV by element, as in Fe:5.0,O:2.0", ""),
    _Option("field", "", "\"X Y Z\"", _RUNS, "a uniform electric field in atomic units", ""),
    _Option("tddft-states", "", "N", _RUNS, "the number of excited states", ""),
    _Option("compute-mode", "", "MODE", _RUNS, "cpu, gpu or hybrid", ""),
    _Option("gpu", "", "", _RUNS, "the same as --compute-mode gpu", ""),
    _Option("verbosity", "v", "N", _RUNS, "0 for few lines, 1 for the usual ones, 2 or more for all", ""),
    _Option("analytical-hessian", "", "", _RUNS, "no effect: the Hessian is always analytic", ""),
    _Option("resolution", "r", "X", _REPORTS, "the spacing of the density grid in bohr (0.15)", ""),
    _Option("output", "o", "FILE", [:aimext, :aimint], "the report", ""),
    _Option("sumviz", "", "", [:aimqb], "no effect: the .sumviz file is always written", ""),
    _Option("lenient", "", "", _ALL, "the reader of the input refuses what it does not know", "17-cli-build"),
    _Option("memory-limit", "", "MB", _ALL, "the memory of the stored arrays (512)", ""),
    _Option("kgrid", "", "\"NX NY NZ\"", _RUNS, "plane waves are not built", "15-planewaves"),
    _Option("kpath", "", "LABELS", _RUNS, "plane waves are not built", "15-planewaves"),
    _Option("forward-hessian", "", "", _RUNS, "the Hessian is analytic, not a finite difference", "17-cli-build"),
    _Option("no-rcp", "", "", [:aimext], "without the ring points the Poincaré-Hopf sum of the report can be wrong", "17-cli-build"),
    _Option("no-ccp", "", "", [:aimext], "without the cage points the Poincaré-Hopf sum of the report can be wrong", "17-cli-build"),
    _Option("no-deloc", "", "", [:aimint], "the report always holds the delocalization indices", "17-cli-build"),
]

# The commands with their help lines; `gui` and `plot` of the oracle are refused by name.
const _COMMANDS = [
    (:run, "run", "run the input file by its run mode; `quantum_engine FILE` is the same"),
    (:md, "md", "molecular dynamics of the input file, whatever its run mode"),
    (:aimext, "aimext", "critical points and bond paths of the density (.ext)"),
    (:aimint, "aimint", "properties of the atomic basins (.int)"),
    (:aimqb, "aimqb", "both reports, their summary (.sum) and the .sumviz file"),
    (:version, "version", "print the version"),
]

"""
    Arguments

The words of a command line, as [`parse_arguments`](@ref) reads them: the `command` (`:run`, `:md`, `:aimext`, `:aimint`, `:aimqb`,
`:version` or `:help`), the `topic` of `:help` (a command, or `:none`), the input `file`, the names `given` of the options on the
command line, and one field for the value of each option, which holds `nothing`, `false` or an empty vector when the option is not given;
`--sumviz` and `--analytical-hessian`, which have no effect, are only in `given`.
`memory_limit` is in bytes.
"""
Base.@kwdef mutable struct Arguments
    command::Symbol = :run
    topic::Symbol = :none
    file::String = ""
    given::Vector{String} = String[]
    method::Union{Nothing, MethodSpec} = nothing
    basis::Union{Nothing, String} = nothing
    aux_basis::Union{Nothing, String} = nothing
    mode::Union{Nothing, RunMode} = nothing
    max_iter::Union{Nothing, Int} = nothing
    convergence::Union{Nothing, Float64} = nothing
    dispersion::Bool = false
    vdw_kernel::Union{Nothing, VdwKernel} = nothing
    hubbard::Vector{HubbardU} = HubbardU[]
    field::Union{Nothing, SVector{3, Float64}} = nothing
    tddft_states::Union{Nothing, Int} = nothing
    compute_mode::Union{Nothing, ComputeMode} = nothing
    verbosity::Union{Nothing, Int} = nothing
    resolution::Union{Nothing, Float64} = nothing
    output::Union{Nothing, String} = nothing
    memory_limit::Union{Nothing, Int} = nothing
end

_usage_error(msg::String) = throw(ArgumentError(msg))

# `words` with a comma between them.
function _listed(words::Vector{String})
    io = IOBuffer()
    for i in eachindex(words)
        i == firstindex(words) || write(io, ", ")
        write(io, words[i])
    end
    return String(take!(io))
end

function _count(name::String, v::String)
    n = is_decimal_int(v) ? tryparse(Int, v) : nothing
    (isnothing(n) || n < 0) && _usage_error(@msg("cli: --$(name) takes an integer of at least 0, got `$(v)`"))
    return n
end

function _number(name::String, v::AbstractString)
    x = parse_coordinate(v)
    (isnothing(x) || !isfinite(x)) && _usage_error(@msg("cli: --$(name) takes finite numbers, got `$(String(v))`"))
    return x
end

function _positive(name::String, v::String)
    x = _number(name, v)
    x > 0 || _usage_error(@msg("cli: --$(name) takes a positive number, got `$(v)`"))
    return x
end

# The value of a word table, or the error that lists the words it accepts.
function _word(name::String, v::String, x, accepted::Vector{String})
    isnothing(x) && _usage_error(@msg("cli: unknown value `$(v)` of --$(name); accepted: $(_listed(accepted))"))
    return x
end

# The run modes that only the command line of the oracle spells this way.
function _mode_word(v::String)
    w = lowercase(v)
    w == "singlepoint" && return Input.SinglePoint
    w == "transition_state" && return Input.TransitionState
    w == "uv" && return Input.TDDFT
    return Input.run_mode_word(v)
end

function _field(v::String)
    t = split(v)
    length(t) == 3 || _usage_error(@msg("cli: --field takes three numbers in one word, as in \"0 0 0.01\", got `$(v)`"))
    return SVector(_number("field", t[1]), _number("field", t[2]), _number("field", t[3]))
end

function _hubbard(v::String)
    us = HubbardU[]
    for part in split(v, ',')
        kv = split(part, ':')
        length(kv) == 2 || _usage_error(@msg("cli: --hubbard takes a list such as Fe:5.0,O:2.0, got `$(v)`"))
        sym = element(String(strip(kv[1]))).symbol
        any(u -> u.symbol == sym, us) && _usage_error(@msg("cli: --hubbard gives $(sym) twice"))
        push!(us, HubbardU(sym, _number("hubbard", strip(kv[2]))))
    end
    return us
end

# Sets the field of `a` that belongs to the option `name` from its value `v` ("" for a switch).
function _store(a::Arguments, name::String, v::String)
    if name == "method"
        a.method = _word(name, v, Input.method_word(split(v)), Input.accepted_methods())
    elseif name == "basis"
        a.basis = v
    elseif name == "aux-basis"
        a.aux_basis = v
    elseif name == "mode"
        a.mode = _word(name, v, _mode_word(v), Input.accepted_run_modes())
    elseif name == "max-iter"
        a.max_iter = _count(name, v)
    elseif name == "convergence"
        a.convergence = _positive(name, v)
    elseif name == "dispersion"
        a.dispersion = true
    elseif name == "vdw-kernel"
        a.vdw_kernel = _word(name, v, Input.vdw_kernel_word(v), Input.accepted_vdw_kernels())
    elseif name == "hubbard"
        a.hubbard = _hubbard(v)
    elseif name == "field"
        a.field = _field(v)
    elseif name == "tddft-states"
        a.tddft_states = _count(name, v)
    elseif name == "compute-mode" || name == "gpu"
        isnothing(a.compute_mode) || _usage_error("cli: --gpu and --compute-mode are both given")
        a.compute_mode = name == "gpu" ? Input.GPU : _word(name, v, Input.compute_mode_word(v), Input.accepted_compute_modes())
    elseif name == "verbosity"
        a.verbosity = _count(name, v)
    elseif name == "resolution"
        a.resolution = _positive(name, v)
    elseif name == "output"
        a.output = v
    elseif name == "memory-limit"
        mb = _count(name, v)
        1 <= mb <= typemax(Int) ÷ 10^6 || _usage_error(@msg("cli: --memory-limit takes a positive number of megabytes, got `$(v)`"))
        a.memory_limit = mb * 10^6
    end
    return nothing
end

# The option that `word` (`--name` or `-x`) names for `command`.
function _option(word::String, command::Symbol)
    other = 0
    for (k, o) in pairs(_OPTIONS)
        (word == "--" * o.name || (!isempty(o.letter) && word == "-" * o.letter)) || continue
        command in o.commands && return o
        other = k
    end
    other == 0 || _usage_error(@msg("cli: $(word) is not an option of `$(command)`, only of $(_listed(map(String, _OPTIONS[other].commands)))"))
    return _usage_error(@msg("cli: unknown option $(word); `quantum_engine $(command) --help` lists the options"))
end

"""
    parse_arguments(args::Vector{String}) -> Arguments

Read the words `args` of a command line `[COMMAND] [OPTIONS] FILE`, without the program's name. Without a command the command is `run`.
An option is `--name value`, `--name=value` or `-x value`, before or after the file; a switch takes no value. The words are read in order: `--help`
or `-h` makes the command `:help` unless a word before it is wrong, and `--version` or `-V` as the first word `:version`.

Throws an `ArgumentError` for no word at all, an unknown option or one of another command, a missing or wrong value, an option given twice, no file or more than
one, and a `NotImplemented` for the commands and options of the oracle that are not supported.
"""
function parse_arguments(args::Vector{String})
    isempty(args) && _usage_error("cli: no input file; `quantum_engine --help` shows the usage")
    words = copy(args)
    a = Arguments()
    w = first(words)
    (w == "gui" || w == "plot") && throw(NotImplemented("17-cli-build", @msg("the command `$(w)` of the oracle")))
    if w == "--version" || w == "-V"
        a.command = :version
        popfirst!(words)
    end
    for (command, name, _) in _COMMANDS
        w == name && (a.command = command; popfirst!(words); break)
    end
    while !isempty(words)
        x = popfirst!(words)
        if x == "--help" || x == "-h"
            topic = a.command === :run && w != "run" ? :none : a.command
            return Arguments(; command = :help, topic)
        elseif startswith(x, "-") && x != "-"
            eq = startswith(x, "--") ? findfirst('=', x) : nothing
            word = isnothing(eq) ? x : x[1:prevind(x, eq)]
            o = _option(word, a.command)
            isempty(o.section) || throw(NotImplemented(o.section, @msg("--$(o.name): $(o.help)")))
            o.name in a.given && _usage_error(@msg("cli: --$(o.name) is given twice"))
            push!(a.given, o.name)
            if isempty(o.value)
                isnothing(eq) || _usage_error(@msg("cli: --$(o.name) takes no value"))
                _store(a, o.name, "")
            else
                isnothing(eq) && isempty(words) && _usage_error(@msg("cli: $(word) needs a value $(o.value)"))
                _store(a, o.name, isnothing(eq) ? popfirst!(words) : x[nextind(x, eq):end])
            end
        else
            isempty(a.file) || _usage_error(@msg("cli: two input files, `$(a.file)` and `$(x)`"))
            a.file = x
        end
    end
    a.command === :version && !(isempty(a.file) && isempty(a.given)) && _usage_error("cli: `version` takes no words")
    a.command !== :version && isempty(a.file) && _usage_error(@msg("cli: no input file; `quantum_engine --help` shows the usage"))
    return a
end

# `left`, padded to one column, and `right`.
function _help_line(io::IOBuffer, left::String, right::String)
    write(io, "  ")
    write(io, left)
    for _ in textwidth(left):28
        write(io, ' ')
    end
    write(io, right)
    write(io, "\n")
    return nothing
end

"""
    usage(command::Symbol) -> String

The help text of `command`, with the options [`parse_arguments`](@ref) accepts for it, or the list of the commands for `:none`.
"""
function usage(command::Symbol)
    io = IOBuffer()
    if command === :none
        write(io, "usage: quantum_engine [COMMAND] [OPTIONS] FILE\n\ncommands:\n")
        for (_, name, help) in _COMMANDS
            _help_line(io, name, help)
        end
        write(io, "\n`quantum_engine COMMAND --help` lists the options of a command.\n")
        return String(take!(io))
    end
    for (c, name, help) in _COMMANDS
        c === command || continue
        write(io, @msg("usage: quantum_engine $(name)"))
        write(io, c === :version ? "\n" : " [OPTIONS] FILE\n")
        write(io, @msg("\n$(help)\n"))
    end
    command === :version && return String(take!(io))
    write(io, "\noptions:\n")
    for o in _OPTIONS
        (command in o.commands && isempty(o.section)) || continue
        letter = isempty(o.letter) ? "    " : @msg("-$(o.letter), ")
        _help_line(io, @msg("$(letter)--$(o.name) $(o.value)"), o.help)
    end
    _help_line(io, "-h, --help", "print this text")
    command in _RUNS && write(io, "\nOnly --analytical-hessian and --memory-limit act on a run: the others are checked and then refused, give the setting in the input file.\n")
    return String(take!(io))
end
